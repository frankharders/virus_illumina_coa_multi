#!/usr/bin/env bash
# =============================================================================
# virus_consensus_majority.sh
# Majority-rule consensus FASTA uit BAM alignments (GEEN IUPAC ambiguity codes)
# =============================================================================
#
# BESCHRIJVING
#   Bouwt per sample een consensus sequentie waarbij op elke positie de
#   MEEST VOORKOMENDE base wordt gekozen (pure majority call).
#   - Geen R/Y/W/S/K/M ambiguity codes
#   - Posities onder de minimale coverage drempel worden 'N'
#   - Alleen substituties (SNPs), geen indels (optie A)
#
# GEBRUIK
#   bash virus_consensus_majority.sh -o <results> -r <ref.fa> [opties]
#
# VERPLICHT
#   -o DIR    Results map (bevat alignments/*.sorted.bam)
#   -r FILE   Referentie FASTA
#
# OPTIONEEL
#   -d INT    Min coverage; daaronder wordt 'N' (default: 1000)
#   -f FLOAT  Min fractie voor majority base (default: 0.0 = altijd hoogste)
#   -h        Help
#
# OUTPUT
#   <results>/consensus/<sample>.consensus.fasta
#   <results>/consensus/<sample>.consensus_stats.tsv   (N-count, calls, etc.)
#   <results>/consensus/all_consensus.fasta            (alle samples gecombineerd)
#
# ENV: mamba activate coa_illumina  (of coa_viz; nodig: pysam, biopython)
#
# AUTEUR: WBVR Bioinformatics (harde004) | VERSIE 1.0
# DATUM : 2026-06-10

set -Eeuo pipefail

REQUIRED_HOST="lelycompute-02"
CURRENT_HOST=$(hostname -s)
if [[ "$CURRENT_HOST" != "$REQUIRED_HOST" ]]; then
    echo "ERROR: Run op ${REQUIRED_HOST} (nu: ${CURRENT_HOST})" >&2; exit 1
fi

# Env activeren (pysam + biopython nodig)
if [[ -z "${CONDA_DEFAULT_ENV:-}" ]] || ! python3 -c "import pysam" 2>/dev/null; then
    if [[ -f "${HOME}/miniconda3/etc/profile.d/conda.sh" ]]; then
        source "${HOME}/miniconda3/etc/profile.d/conda.sh"
    elif [[ -f "/opt/conda/etc/profile.d/conda.sh" ]]; then
        source "/opt/conda/etc/profile.d/conda.sh"
    fi
    # Probeer coa_viz (heeft pysam+biopython), val terug op coa_illumina
    conda activate coa_viz 2>/dev/null || conda activate coa_illumina 2>/dev/null || true
fi

usage(){ awk 'NR==1{next} /^#!/{next} /^[^#]/{exit} {sub(/^# ?/,""); print}' "$0"; exit "${1:-0}"; }

OUT=""; REF=""; MINCOV=1000; MINFRAC=0.0
while getopts ":o:r:d:f:h" opt; do
    case $opt in
        o) OUT="$OPTARG" ;; r) REF="$OPTARG" ;;
        d) MINCOV="$OPTARG" ;; f) MINFRAC="$OPTARG" ;; h) usage 0 ;;
        :) echo "ERROR: -$OPTARG vereist argument." >&2; usage 1 ;;
        \?) echo "ERROR: Onbekende optie -$OPTARG." >&2; usage 1 ;;
    esac
done

errors=0
[[ -z "$OUT" || ! -d "$OUT" ]] && { echo "ERROR: Output map (-o) ongeldig." >&2; errors=1; }
[[ -z "$REF" || ! -f "$REF" ]] && { echo "ERROR: Referentie (-r) ongeldig." >&2; errors=1; }
[[ $errors -gt 0 ]] && usage 1

ts(){ date +"%F %T"; }
say(){ echo "[$(ts)] $*" >&2; }
mkdir -p "$OUT/consensus"

say "================================================================"
say " virus_consensus_majority.sh v1.0 — WBVR"
say "================================================================"
say "  Referentie : $REF"
say "  Min cov    : ${MINCOV}x (daaronder -> N)"
say "  Min fractie: $MINFRAC"

export CONS_OUT="$OUT" CONS_REF="$REF" CONS_MINCOV="$MINCOV" CONS_MINFRAC="$MINFRAC"

python3 << 'PYEOF'
import os, glob
import pysam
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

OUT     = os.environ["CONS_OUT"]
REF     = os.environ["CONS_REF"]
MINCOV  = int(os.environ["CONS_MINCOV"])
MINFRAC = float(os.environ["CONS_MINFRAC"])

# Referentie laden (kan multi-contig zijn; we doen alle contigs)
ref_seqs = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(REF, "fasta")}
contigs = list(ref_seqs.keys())
print(f"[*] Referentie contigs: {len(contigs)} ({', '.join(contigs)})", flush=True)

bam_files = sorted(glob.glob(f"{OUT}/alignments/*.sorted.bam"))
print(f"[*] Samples: {len(bam_files)}", flush=True)

all_records = []

for bidx, bam_path in enumerate(bam_files, 1):
    sample = os.path.basename(bam_path).replace(".sorted.bam", "")
    print(f"\n[{bidx}/{len(bam_files)}] {sample}", flush=True)
    bam = pysam.AlignmentFile(bam_path, "rb")

    sample_seqs = []
    stats = []

    for contig in contigs:
        ref_seq = ref_seqs[contig]
        clen = len(ref_seq)
        consensus = list(ref_seq)  # start from ref, overwrite per positie

        n_count = 0
        n_changed = 0
        n_majority_alt = 0

        # count_coverage geeft per-base tellingen (A,C,G,T) als 4 arrays
        cov = bam.count_coverage(contig, 0, clen, quality_threshold=0)
        A, C, G, T = cov[0], cov[1], cov[2], cov[3]

        for i in range(clen):
            depth = A[i] + C[i] + G[i] + T[i]
            if depth < MINCOV:
                consensus[i] = "N"
                n_count += 1
                continue

            counts = {"A": A[i], "C": C[i], "G": G[i], "T": T[i]}
            best_base = max(counts, key=counts.get)
            best_count = counts[best_base]

            # Optionele min-fractie check
            if MINFRAC > 0 and (best_count / depth) < MINFRAC:
                consensus[i] = "N"
                n_count += 1
                continue

            consensus[i] = best_base
            if best_base != ref_seq[i]:
                n_changed += 1
                n_majority_alt += 1

        cons_str = "".join(consensus)
        # Header: sample + contig
        header = f"{sample}_{contig}" if len(contigs) > 1 else sample
        rec = SeqRecord(Seq(cons_str), id=header, description=f"majority_consensus mincov={MINCOV}")
        sample_seqs.append(rec)
        all_records.append(rec)

        pct_n = n_count / clen * 100
        stats.append({
            "contig": contig, "length": clen, "n_count": n_count,
            "pct_n": pct_n, "changed": n_changed
        })
        print(f"    {contig}: {clen:,} bp | N: {n_count:,} ({pct_n:.1f}%) | wijzigingen: {n_changed}", flush=True)

    # Schrijf sample consensus FASTA
    out_fa = f"{OUT}/consensus/{sample}.consensus.fasta"
    SeqIO.write(sample_seqs, out_fa, "fasta")

    # Schrijf stats
    out_stats = f"{OUT}/consensus/{sample}.consensus_stats.tsv"
    with open(out_stats, "w") as fh:
        fh.write("Contig\tLength\tN_count\tPct_N\tChanged_from_ref\n")
        for s in stats:
            fh.write(f"{s['contig']}\t{s['length']}\t{s['n_count']}\t{s['pct_n']:.2f}\t{s['changed']}\n")

    print(f"    ✓ {out_fa}", flush=True)
    bam.close()

# Gecombineerde FASTA
if all_records:
    combined = f"{OUT}/consensus/all_consensus.fasta"
    SeqIO.write(all_records, combined, "fasta")
    print(f"\n[✓] Gecombineerd: {combined} ({len(all_records)} sequenties)", flush=True)

print("[✓] Klaar!", flush=True)
PYEOF

say ""
say "Consensus FASTA's: $OUT/consensus/"
