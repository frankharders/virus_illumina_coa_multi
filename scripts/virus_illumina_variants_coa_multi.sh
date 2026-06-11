#!/usr/bin/env bash
# =============================================================================
# virus_illumina_variants_coa_multi.sh
# Illumina PE virus minority variant calling — MULTI-SEGMENT virussen
# (BTV, EHDV, NDV, SFTS, Avian Influenza)
# =============================================================================
#
# BESCHRIJVING
#   Multi-segment variant: verwacht één FASTA met meerdere contigs (segmenten)
#   en één merged GFF3. Per segment aparte variant calling + annotatie + tabellen.
#
#   Pipeline: fastp -> bwa-mem2 mem -> samtools sort/index ->
#             VarScan2 mpileup2snp (per segment) -> bcftools csq -> TSV tabellen
#
# GEBRUIK
#   bash virus_illumina_variants_coa_multi.sh -r <ref.fa> [opties]
#
# VERPLICHT
#   -r FILE   Referentie FASTA (meerdere contigs = segmenten)
# OPTIONEEL
#   -g FILE   GFF3 (merged, alle segmenten)
#   -i DIR    Reads map (default: RAWREADS)
#   -o DIR    Output (default: results)
#   -t INT    Threads (default: 8)
#   -d INT    Min DP (default: 10)
#   -f FLOAT  Min AF (default: 0.05)
#   -m FLOAT  Min AF minorities/CoA (default: 0.05)
#   -q FLOAT  VarScan p (default: 0.001)
#   -D INT    Max depth (default: 50000)
#   -h        Help
#
# READS NAMING: <sample>_R1.fastq.gz + <sample>_R2.fastq.gz
#
# OUTPUT (per sample, per segment seg1/seg2/...):
#   <sample>.seg<N>.coa.tsv / .variants.tsv / .varscan_qc.tsv
#
# ENV: mamba activate coa_illumina
# AUTEUR: WBVR Bioinformatics (harde004) | VERSIE 1.0 (Illumina multi-segment)
# DATUM : 2026-06-11

set -Eeuo pipefail

REQUIRED_HOST="lelycompute-02"
CURRENT_HOST=$(hostname -s)
if [[ "$CURRENT_HOST" != "$REQUIRED_HOST" ]]; then
    echo "ERROR: Run op ${REQUIRED_HOST} (nu: ${CURRENT_HOST})" >&2; exit 1
fi

CONDA_ENV="coa_illumina"
if [[ -z "${CONDA_DEFAULT_ENV:-}" || "${CONDA_DEFAULT_ENV}" != "$CONDA_ENV" ]]; then
    if [[ -f "${HOME}/miniconda3/etc/profile.d/conda.sh" ]]; then
        source "${HOME}/miniconda3/etc/profile.d/conda.sh"
    elif [[ -f "/opt/conda/etc/profile.d/conda.sh" ]]; then
        source "/opt/conda/etc/profile.d/conda.sh"
    fi
    conda activate "$CONDA_ENV"
fi

usage(){ awk 'NR==1{next} /^#!/{next} /^[^#]/{exit} {sub(/^# ?/,""); print}' "$0"; exit "${1:-0}"; }

REF=""; GFF_IN=""; READS_DIR="RAWREADS"; OUT="results"; THREADS=8
MINREADS=10; MINAF=0.05; MINORITY_AF=0.05; VARSCAN_PVAL=0.001; MAXDEPTH=50000

while getopts ":r:g:i:o:t:d:f:m:q:D:h" opt; do
    case $opt in
        r) REF="$OPTARG" ;; g) GFF_IN="$OPTARG" ;; i) READS_DIR="$OPTARG" ;;
        o) OUT="$OPTARG" ;; t) THREADS="$OPTARG" ;; d) MINREADS="$OPTARG" ;;
        f) MINAF="$OPTARG" ;; m) MINORITY_AF="$OPTARG" ;; q) VARSCAN_PVAL="$OPTARG" ;;
        D) MAXDEPTH="$OPTARG" ;; h) usage 0 ;;
        :) echo "ERROR: -$OPTARG vereist argument." >&2; usage 1 ;;
        \?) echo "ERROR: Onbekende optie -$OPTARG." >&2; usage 1 ;;
    esac
done

errors=0
[[ -z "$REF" || ! -f "$REF" ]]       && { echo "ERROR: Referentie (-r) ongeldig." >&2; errors=1; }
[[ -n "$GFF_IN" && ! -f "$GFF_IN" ]] && { echo "ERROR: GFF3 niet gevonden: $GFF_IN" >&2; errors=1; }
[[ ! -d "$READS_DIR" ]]              && { echo "ERROR: Reads map niet gevonden: $READS_DIR" >&2; errors=1; }
[[ $errors -gt 0 ]] && usage 1

ts(){ date +"%F %T"; }
say(){ echo "[$(ts)] $*" >&2; }
die(){ echo "[$(ts)] ERROR: $*" >&2; exit 1; }
need(){ command -v "$1" >/dev/null 2>&1 || die "$1 niet gevonden."; }
hdr_ids(){ grep '^>' "$1" | sed 's/^>//; s/ .*//'; }
elapsed(){ echo $(( $(date +%s) - $1 )); }

for t in fastp bwa-mem2 samtools bcftools varscan tabix bgzip python3; do need "$t"; done

PIPELINE_START=$(date +%s)
mkdir -p "$OUT"/{alignments,variants,tables,logs,temp,trimmed}

RUN_LOG="$OUT/pipeline_run_$(date +%Y%m%d_%H%M%S).log"
say "================================================================"
say " virus_illumina_variants_coa_multi.sh v1.0 — MULTI-SEGMENT"
say "================================================================"
say "  Referentie : $REF"
say "  Reads dir  : $READS_DIR"
say "  Output     : $OUT  |  Threads: $THREADS"
say "  Min AF     : $MINAF  |  Minority AF: $MINORITY_AF  |  Min DP: $MINREADS"

# Segmenten uit FASTA
SEQIDS=( $(hdr_ids "$REF") )
N_SEGS=${#SEQIDS[@]}
say ""
say "Gevonden: $N_SEGS segmenten"
for i in "${!SEQIDS[@]}"; do say "  Segment $((i+1)): ${SEQIDS[$i]}"; done

# GFF verwerking (multi-segment)
CSQ_GFF=""; CSQ_OK=0
if [[ -n "$GFF_IN" ]]; then
    say ""
    say "STEP 1: GFF3 verwerking (multi-segment)"
    CSQ_GFF="$OUT/temp/input.csqready.gff3"

    if grep -Eq $'\t(mRNA|transcript)\t' "$GFF_IN"; then
        say " - GFF heeft mRNA features: gebruik as-is"
        cp "$GFF_IN" "$CSQ_GFF"
    else
        say " - Synthetiseren gene/mRNA/exon uit CDS (per segment)"
        awk -v OFS="\t" '
            BEGIN{ print "##gff-version 3" }
            /^#/ { next }
            {
                c=$1; f=$3; L=$4; R=$5; st=$7; at=$9;
                if (f=="CDS") {
                    g=at; sub(/.*gene=/,"",g); sub(/;.*/,"",g);
                    if(g==at || g==""){ g2=at; sub(/.*ID=/,"",g2); sub(/;.*/,"",g2); g=g2 }
                    if(g==""){ g=c"_gene"++gcount }
                    key=c"|"g;
                    if(!(key in seen)){ seen[key]=1; order[++n]=key; chrom[key]=c; strand[key]=st; gname[key]=g; minL[key]=L; maxR[key]=R }
                    if(L<minL[key]) minL[key]=L; if(R>maxR[key]) maxR[key]=R;
                    cidx[key]++; cdsL[key,cidx[key]]=L; cdsR[key,cidx[key]]=R;
                }
            }
            END{
                for(i=1;i<=n;i++){
                    key=order[i]; c=chrom[key]; g=gname[key]; st=strand[key];
                    print c,"synthetic","gene",minL[key],maxR[key],".",st,".","ID="g";Name="g";gene="g
                    mr=g".t1";
                    print c,"synthetic","mRNA",minL[key],maxR[key],".",st,".","ID="mr";Parent="g";Name="mr";biotype=protein_coding"
                    for(j=1;j<=cidx[key];j++){
                        print c,"synthetic","exon",cdsL[key,j],cdsR[key,j],".",st,".","ID="mr".exon"j";Parent="mr
                        print c,"synthetic","CDS",cdsL[key,j],cdsR[key,j],".",st,"0","Parent="mr";gene="g
                    }
                }
            }
        ' "$GFF_IN" > "$CSQ_GFF"
    fi
    CSQ_OK=1
    say " - CSQ-ready GFF: $CSQ_GFF"
fi

# Index
[[ -f "${REF}.fai" ]] || samtools faidx "$REF"
if [[ ! -f "${REF}.bwt.2bit.64" ]]; then
    say "STEP 1b: bwa-mem2 index bouwen..."
    bwa-mem2 index "$REF" >> "$RUN_LOG" 2>&1
fi

# Samples (R1/R2)
shopt -s nullglob
R1_FILES=( "$READS_DIR"/*_R1.fastq.gz "$READS_DIR"/*_R1.fq.gz )
TMP=(); for f in "${R1_FILES[@]}"; do [[ -f "$f" ]] && TMP+=("$f"); done; R1_FILES=( "${TMP[@]}" )
[[ ${#R1_FILES[@]} -gt 0 ]] || die "Geen *_R1.fastq.gz in $READS_DIR"

say ""
say "Gevonden: ${#R1_FILES[@]} sample(s)"

for R1 in "${R1_FILES[@]}"; do
    SAMPLE=$(basename "$R1"); SAMPLE=${SAMPLE%_R1.fastq.gz}; SAMPLE=${SAMPLE%_R1.fq.gz}
    R2="${R1/_R1./_R2.}"
    [[ -f "$R2" ]] || { say "WAARSCHUWING: geen R2 voor $SAMPLE, overslaan"; continue; }

    LOG="$OUT/logs/${SAMPLE}.log"
    SAMPLE_START=$(date +%s)
    say ""
    say "================================================================"
    say "SAMPLE: $SAMPLE  ($N_SEGS segmenten)"
    say "================================================================"

    # fastp
    say "STEP 2: [$SAMPLE] fastp trimming"
    T2=$(date +%s)
    TRIM_R1="$OUT/trimmed/${SAMPLE}_R1.trimmed.fastq.gz"
    TRIM_R2="$OUT/trimmed/${SAMPLE}_R2.trimmed.fastq.gz"
    fastp -i "$R1" -I "$R2" -o "$TRIM_R1" -O "$TRIM_R2" \
        --thread "$THREADS" --detect_adapter_for_pe \
        --qualified_quality_phred 20 --length_required 50 \
        --json "$OUT/logs/${SAMPLE}.fastp.json" --html "$OUT/logs/${SAMPLE}.fastp.html" \
        >> "$LOG" 2>&1
    say "  -> trimming klaar ($(elapsed $T2)s)"

    # bwa-mem2
    say "STEP 3: [$SAMPLE] bwa-mem2 alignment"
    T3=$(date +%s)
    BAM="$OUT/alignments/${SAMPLE}.sorted.bam"
    bwa-mem2 mem -t "$THREADS" -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA" \
        "$REF" "$TRIM_R1" "$TRIM_R2" 2>> "$LOG" \
        | samtools sort -@ "$THREADS" -o "$BAM" - 2>> "$LOG"
    samtools index -@ "$THREADS" "$BAM" 2>> "$LOG"
    N_TOTAL=$(samtools view -c "$BAM" 2>/dev/null || echo "?")
    N_MAPPED=$(samtools view -c -F 4 "$BAM" 2>/dev/null || echo "?")
    say "  -> $N_MAPPED / $N_TOTAL reads gemapt ($(elapsed $T3)s)"

    # Per segment
    for seg_idx in "${!SEQIDS[@]}"; do
        SEG_ID="${SEQIDS[$seg_idx]}"
        SEG_LABEL="seg$((seg_idx+1))"
        say ""
        say "STEP 4-6: [$SEG_LABEL] $SEG_ID"
        T4=$(date +%s)

        RAW_VCF="$OUT/temp/${SAMPLE}.${SEG_LABEL}.varscan.vcf"
        FINAL_VCF="$OUT/variants/${SAMPLE}.${SEG_LABEL}.raw.vcf.gz"

        samtools mpileup -Q 20 -B -d "$MAXDEPTH" --min-MQ 20 \
            -f "$REF" -r "$SEG_ID" "$BAM" 2>> "$LOG" \
            | varscan mpileup2snp \
                --min-coverage "$MINREADS" --min-var-freq "$MINAF" \
                --min-avg-qual 20 --strand-filter 1 \
                --p-value "$VARSCAN_PVAL" --output-vcf 1 \
            > "$RAW_VCF" 2>> "$LOG"

        bgzip -f "$RAW_VCF"; tabix -f "${RAW_VCF}.gz"
        mv "${RAW_VCF}.gz" "$FINAL_VCF"; mv "${RAW_VCF}.gz.tbi" "$FINAL_VCF.tbi"
        N_VARS=$(bcftools view -H "$FINAL_VCF" | wc -l)
        say "  -> $N_VARS varianten ($(elapsed $T4)s)"

        # CSQ
        CURRENT_VCF="$FINAL_VCF"
        if [[ "$CSQ_OK" -eq 1 ]]; then
            CSQ_VCF_RAW="$OUT/temp/${SAMPLE}.${SEG_LABEL}.csq_raw.vcf.gz"
            CSQ_VCF="$OUT/variants/${SAMPLE}.${SEG_LABEL}.csq.vcf.gz"
            if bcftools csq -f "$REF" -g "$CSQ_GFF" -p a -c CSQ -O z -o "$CSQ_VCF_RAW" "$FINAL_VCF" >> "$LOG" 2>&1; then
                tabix -f "$CSQ_VCF_RAW"
                bcftools view "$CSQ_VCF_RAW" > "$OUT/temp/${SAMPLE}.${SEG_LABEL}.csq_raw.vcf"
                python3 - "$OUT/temp/${SAMPLE}.${SEG_LABEL}.csq_raw.vcf" "$CSQ_VCF" << 'PYEOF'
import sys, subprocess
in_file, out_file = sys.argv[1], sys.argv[2]
cache, lines = {}, open(in_file).readlines()
for line in lines:
    if not line.startswith("#"):
        F = line.rstrip("\n").split("\t")
        if len(F) >= 8 and "CSQ=" in F[7] and "CSQ=@" not in F[7]:
            for part in F[7].split(";"):
                if part.startswith("CSQ="): cache[F[1]] = part[4:]
proc = subprocess.Popen(["bgzip","-c"], stdin=subprocess.PIPE, stdout=open(out_file,"wb"))
for line in lines:
    if not line.startswith("#"):
        F = line.rstrip("\n").split("\t")
        if len(F) >= 8 and "CSQ=@" in F[7]:
            ni = []
            for part in F[7].split(";"):
                if part.startswith("CSQ=@"):
                    rp = part[5:]; part = "CSQ=" + cache.get(rp, "@"+rp)
                ni.append(part)
            F[7] = ";".join(ni); line = "\t".join(F)+"\n"
    proc.stdin.write(line.encode())
proc.stdin.close(); proc.wait()
PYEOF
                tabix -f "$CSQ_VCF"
                rm -f "$OUT/temp/${SAMPLE}.${SEG_LABEL}.csq_raw.vcf" "$CSQ_VCF_RAW" "$CSQ_VCF_RAW.tbi"
                CURRENT_VCF="$CSQ_VCF"
                say "  -> CSQ annotatie OK"
            else
                say "  -> CSQ FAILED (zie $LOG)"
            fi
        fi

        # Tabellen
        COA_TSV="$OUT/tables/${SAMPLE}.${SEG_LABEL}.coa.tsv"
        VAR_TSV="$OUT/tables/${SAMPLE}.${SEG_LABEL}.variants.tsv"
        QC_TSV="$OUT/tables/${SAMPLE}.${SEG_LABEL}.varscan_qc.tsv"

        python3 - "$CURRENT_VCF" "$COA_TSV" "$VAR_TSV" "$MINORITY_AF" "$SEG_LABEL" << 'PYEOF'
import sys, gzip
vcf_file, coa_out, var_out, min_af, seg = sys.argv[1:6]
min_af = float(min_af)
def opener(f): return gzip.open(f,"rt") if f.endswith(".gz") else open(f)
coa_rows, var_rows = [], []
with opener(vcf_file) as fh:
    for line in fh:
        if line.startswith("#"): continue
        F = line.rstrip("\n").split("\t")
        chrom,pos,_id,ref,alt,qual,filt,info = F[:8]
        fmt = F[8].split(":") if len(F)>8 else []
        smp = F[9].split(":") if len(F)>9 else []
        d = dict(zip(fmt,smp))
        freq = d.get("FREQ","0%")
        fv = float(freq.rstrip("%")) if freq.endswith("%") else 0.0
        dp = d.get("DP","0")
        gene, aa = "Intergenic","Untranslated"
        for part in info.split(";"):
            if part.startswith("CSQ="):
                cf = part[4:].split("|")
                if len(cf)>=2 and cf[1]: gene = cf[1]
                if len(cf)>=6 and cf[5]: aa = cf[5]
                elif len(cf)>=1 and cf[0]: aa = cf[0]
        vtype = "SNP" if (len(ref)==1 and len(alt)==1) else "INDEL"
        row = [vtype, f"{ref}{pos}{alt}", dp, "1", freq, seg, gene, aa]
        var_rows.append(row)
        if fv >= min_af*100: coa_rows.append(row)
header = ["Variant Type","Variant Position","Coverage","Length","Frequency","Segment","Gene","AA change"]
def wr(path, rows):
    import re
    with open(path,"w") as o:
        o.write("\t".join(header)+"\n")
        for r in sorted(rows, key=lambda x:int(re.search(r"(\d+)",x[1]).group(1)) if re.search(r"(\d+)",x[1]) else 0):
            o.write("\t".join(map(str,r))+"\n")
wr(coa_out, coa_rows); wr(var_out, var_rows)
PYEOF

        N_COA=$(tail -n +2 "$COA_TSV" | wc -l)
        say "  -> CoA: $N_COA varianten"

        # QC tabel (2%)
        QC_RAW="$OUT/temp/${SAMPLE}.${SEG_LABEL}.qc.vcf"
        samtools mpileup -Q 20 -B -d "$MAXDEPTH" --min-MQ 20 \
            -f "$REF" -r "$SEG_ID" "$BAM" 2>> "$LOG" \
            | varscan mpileup2snp --min-coverage "$MINREADS" --min-var-freq 0.02 \
                --min-avg-qual 20 --strand-filter 1 --p-value "$VARSCAN_PVAL" --output-vcf 1 \
            > "$QC_RAW" 2>> "$LOG"
        bcftools query -f '%POS\t[%FREQ]\n' "$QC_RAW" 2>/dev/null \
        | awk '{f=substr($2,1,length($2)-1)+0;
            if(f<3)b="02-03%";else if(f<5)b="03-05%";else if(f<10)b="05-10%";
            else if(f<20)b="10-20%";else if(f<50)b="20-50%";else b=">50%";
            c[b]++;tot++}
            END{print "AF bin\tAantal\tPercentage";
            split("02-03% 03-05% 05-10% 10-20% 20-50% >50%",bb," ");
            for(i=1;i<=6;i++){x=bb[i];n=(x in c)?c[x]:0;printf "%s\t%d\t%.1f%%\n",x,n,(tot>0?n/tot*100:0)}
            printf "Totaal\t%d\t100.0%%\n",tot}' > "$QC_TSV"
        rm -f "$QC_RAW"
    done

    say ""
    say "DONE: [$SAMPLE] in $(elapsed $SAMPLE_START)s"
done

say ""
say "================================================================"
say "ALL DONE in $(elapsed $PIPELINE_START)s"
say "Tabellen: $OUT/tables/"
say "================================================================"
