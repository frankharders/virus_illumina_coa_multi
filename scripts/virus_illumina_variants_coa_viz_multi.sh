#!/usr/bin/env bash
# =============================================================================
# virus_illumina_variants_coa_viz_multi.sh
# Visualisatie Illumina multi-segment CoA — tabbed HTML, per-gen + SNP snippets
# =============================================================================
#
# GEBRUIK
#   bash virus_illumina_variants_coa_viz_multi.sh -o <results> -r <ref.fa> [-g gff3]
#
# VERPLICHT
#   -o DIR    Results map (alignments/ + tables/)
#   -r FILE   Referentie FASTA (multi-contig)
# OPTIONEEL
#   -g FILE   GFF3 annotatie (per-gen plots)
#   -m FLOAT  Min AF snippets (default: 0.05)
#   -c INT    Context bp (default: 10)
#   -h        Help
#
# OUTPUT: <results>/viz/<sample>_report.html  (tabs per segment)
# ENV: mamba activate coa_viz
# AUTEUR: WBVR Bioinformatics (harde004) | VERSIE 1.0 (Illumina multi-segment)

set -Eeuo pipefail

REQUIRED_HOST="lelycompute-02"
CURRENT_HOST=$(hostname -s)
if [[ "$CURRENT_HOST" != "$REQUIRED_HOST" ]]; then
    echo "ERROR: Run op ${REQUIRED_HOST} (nu: ${CURRENT_HOST})" >&2; exit 1
fi

CONDA_ENV="coa_viz"
if [[ -z "${CONDA_DEFAULT_ENV:-}" || "${CONDA_DEFAULT_ENV}" != "$CONDA_ENV" ]]; then
    if [[ -f "${HOME}/miniconda3/etc/profile.d/conda.sh" ]]; then
        source "${HOME}/miniconda3/etc/profile.d/conda.sh"
    elif [[ -f "/opt/conda/etc/profile.d/conda.sh" ]]; then
        source "/opt/conda/etc/profile.d/conda.sh"
    fi
    conda activate "$CONDA_ENV"
fi

usage(){ awk 'NR==1{next} /^#!/{next} /^[^#]/{exit} {sub(/^# ?/,""); print}' "$0"; exit "${1:-0}"; }

OUT=""; REF=""; GFF_IN=""; MINORITY_AF=0.05; CONTEXT=10
while getopts ":o:r:g:m:c:h" opt; do
    case $opt in
        o) OUT="$OPTARG" ;; r) REF="$OPTARG" ;; g) GFF_IN="$OPTARG" ;;
        m) MINORITY_AF="$OPTARG" ;; c) CONTEXT="$OPTARG" ;; h) usage 0 ;;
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
mkdir -p "$OUT/viz"

say "================================================================"
say " virus_illumina_variants_coa_viz_multi.sh v1.0 — MULTI-SEGMENT"
say "================================================================"

export VIZ_OUT="$OUT" VIZ_REF="$REF" VIZ_GFF="$GFF_IN"
export VIZ_MINAF="$MINORITY_AF" VIZ_CONTEXT="$CONTEXT"

python3 << 'PYEOF'
import os, glob, re
import pysam
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from Bio import SeqIO

OUT     = os.environ["VIZ_OUT"]
REF     = os.environ["VIZ_REF"]
GFF     = os.environ.get("VIZ_GFF", "")
MINAF   = float(os.environ["VIZ_MINAF"])
CONTEXT = int(os.environ["VIZ_CONTEXT"])

BASE_COLORS = {"A":"#2ECC40","T":"#CC2900","C":"#0055CC","G":"#CC7700","N":"#AAAAAA"}
GENE_BG = ["rgba(255,200,100,0.15)","rgba(100,200,150,0.15)","rgba(150,150,255,0.15)",
           "rgba(255,150,200,0.15)","rgba(200,255,150,0.15)","rgba(150,220,255,0.15)"]

ref_seqs = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(REF,"fasta")}
seg_ids = list(ref_seqs.keys())

# Parse genes per contig
genes_by_contig = {sid: [] for sid in seg_ids}
if GFF and os.path.exists(GFF):
    with open(GFF) as fh:
        for line in fh:
            if line.startswith("#"): continue
            F = line.rstrip("\n").split("\t")
            if len(F)<9 or F[2]!="gene": continue
            cid = F[0]
            if cid not in genes_by_contig: continue
            name="gene"
            for a in F[8].split(";"):
                if a.startswith("Name="): name=a[5:]; break
                if a.startswith("gene="): name=a[5:]
            name = re.sub(r"^gene-","",name)
            genes_by_contig[cid].append({"name":name,"start":int(F[3]),"end":int(F[4])})

print(f"[*] Segmenten: {len(seg_ids)} ({', '.join(seg_ids)})", flush=True)

bam_files = sorted(glob.glob(f"{OUT}/alignments/*.sorted.bam"))
print(f"[*] Samples: {len(bam_files)}", flush=True)

for bidx, bam_path in enumerate(bam_files,1):
    sample = os.path.basename(bam_path).replace(".sorted.bam","")
    print(f"\n[{bidx}/{len(bam_files)}] {sample}", flush=True)
    bam = pysam.AlignmentFile(bam_path,"rb")

    total_reads = bam.count()
    mapped_reads = bam.count(read_callback=lambda x: not x.is_unmapped)

    tabs_html = ""
    plots_html = ""
    seg_summary = []

    for seg_idx, seg_id in enumerate(seg_ids):
        seg_label = f"seg{seg_idx+1}"
        coa_file = f"{OUT}/tables/{sample}.{seg_label}.coa.tsv"
        if not os.path.exists(coa_file):
            print(f"    {seg_label}: SKIP (geen tabel)", flush=True); continue

        ref_seq = ref_seqs[seg_id]
        seg_len = len(ref_seq)
        genes = genes_by_contig.get(seg_id, [])

        coa = pd.read_csv(coa_file, sep="\t")
        coa.columns = coa.columns.str.strip()
        pos_col  = [c for c in coa.columns if "Position" in c][0]
        freq_col = [c for c in coa.columns if "Frequency" in c][0]
        gene_col = [c for c in coa.columns if "Gene" in c][0]
        aa_col   = [c for c in coa.columns if "AA" in c or "Amino" in c][0]
        coa["pos"] = coa[pos_col].str.extract(r"(\d+)").astype(int)
        coa["freq_val"] = coa[freq_col].str.replace("%","").astype(float)
        snps = coa[coa["freq_val"] >= MINAF*100].copy().sort_values("pos")

        print(f"    {seg_label} ({seg_id}): {seg_len:,} bp | {len(snps)} SNPs | {len(genes)} genen", flush=True)

        # Fast coverage
        cov = bam.count_coverage(seg_id, 0, seg_len, quality_threshold=0)
        total_cov = np.array(cov[0])+np.array(cov[1])+np.array(cov[2])+np.array(cov[3])
        xs = np.arange(1, seg_len+1)
        mean_cov = float(total_cov.mean()) if seg_len>0 else 0

        seg_summary.append({"label":seg_label,"id":seg_id,"len":seg_len,
                           "snps":len(snps),"meancov":mean_cov})

        n_genes = len(genes); n_snps = len(snps)
        n_rows = 1 + n_genes + n_snps
        row_heights = [0.7] + [0.4]*n_genes + [0.6]*n_snps

        titles = [f"{seg_label} Genome Coverage ({seg_id}, {seg_len:,} bp)"]
        titles += [f"Coverage: {g['name']} ({g['start']}-{g['end']})" for g in genes]
        titles += [f"{row[pos_col]} ({row[freq_col]}) | {row[gene_col]} | {row[aa_col]}" for _,row in snps.iterrows()]

        vspc = min(0.012, 0.5/max(n_rows-1,1))
        fig = make_subplots(rows=n_rows, cols=1, row_heights=row_heights,
                            subplot_titles=titles, vertical_spacing=vspc)

        # Genome coverage
        step = max(1, seg_len//3000)
        for gi,g in enumerate(genes):
            fig.add_vrect(x0=g["start"],x1=g["end"],fillcolor=GENE_BG[gi%len(GENE_BG)],
                         line_width=0,layer="below",row=1,col=1)
        fig.add_trace(go.Scatter(x=xs[::step],y=total_cov[::step],fill="tozeroy",
                                fillcolor="rgba(70,130,180,0.3)",line=dict(color="steelblue",width=1),
                                showlegend=False),row=1,col=1)
        for _,srow in snps.iterrows():
            fig.add_vline(x=int(srow["pos"]),line_color="red",line_width=1,line_dash="dot",row=1,col=1)
        fig.update_xaxes(title_text="Positie (bp)",row=1,col=1)
        fig.update_yaxes(title_text="Coverage",row=1,col=1)

        # Per-gen
        for gi,g in enumerate(genes):
            r = 2+gi
            gs,ge = g["start"],g["end"]
            gxx = xs[gs-1:ge]; gyy = total_cov[gs-1:ge]
            gstep = max(1,len(gxx)//2000)
            fig.add_trace(go.Scatter(x=gxx[::gstep],y=gyy[::gstep],fill="tozeroy",
                                    fillcolor=GENE_BG[gi%len(GENE_BG)].replace("0.15","0.4"),
                                    line=dict(color="steelblue",width=1),showlegend=False),row=r,col=1)
            for _,srow in snps[(snps["pos"]>=gs)&(snps["pos"]<=ge)].iterrows():
                pos=int(srow["pos"])
                fig.add_vline(x=pos,line_color="red",line_width=1,line_dash="dot",row=r,col=1,
                             annotation_text=f"{pos}({srow['freq_val']:.0f}%)",annotation_font_size=8)
            fig.update_xaxes(title_text="Positie (bp)",row=r,col=1)
            fig.update_yaxes(title_text="Cov",row=r,col=1)

        # SNP snippets
        for si,(_,srow) in enumerate(snps.iterrows()):
            r = 2+n_genes+si
            pos=int(srow["pos"])
            start=max(1,pos-CONTEXT); end=min(seg_len,pos+CONTEXT+1)
            snippet={}
            for col in bam.pileup(seg_id,start-1,end,truncate=True,min_base_quality=0):
                p=col.reference_pos+1
                bases={"A":0,"T":0,"C":0,"G":0,"N":0}
                for pr in col.pileups:
                    if not pr.is_del and not pr.is_refskip:
                        b=pr.alignment.query_sequence[pr.query_position].upper()
                        if b in bases: bases[b]+=1
                snippet[p]=bases
            ppos=sorted(snippet.keys())
            for base in ["A","T","C","G"]:
                counts=[snippet[p].get(base,0) for p in ppos]
                totals=[sum(snippet[p].values()) for p in ppos]
                pcts=[c/t*100 if t>0 else 0 for c,t in zip(counts,totals)]
                hov=[f"Pos:{p}<br>Ref:{ref_seq[p-1] if 0<=p-1<seg_len else 'N'}<br>{base}:{c}({pct:.1f}%)"
                    for p,c,pct in zip(ppos,counts,pcts)]
                fig.add_trace(go.Bar(x=ppos,y=counts,name=base,marker_color=BASE_COLORS[base],
                                    text=[base if c>0 else "" for c in counts],textposition="inside",
                                    textfont=dict(size=9,color="white"),hovertext=hov,hoverinfo="text",
                                    showlegend=(si==0 and seg_idx==0),legendgroup=base),row=r,col=1)
            fig.add_vline(x=pos,line_color="red",line_width=2,row=r,col=1)
            fig.update_xaxes(tickmode="array",tickvals=ppos,
                            ticktext=[f"{p}<br>{ref_seq[p-1] if 0<=p-1<seg_len else 'N'}" for p in ppos],
                            tickfont=dict(size=9,family="monospace"),row=r,col=1)
            fig.update_yaxes(title_text="Reads",row=r,col=1)

        total_height = 450 + n_genes*280 + n_snps*330
        fig.update_layout(height=total_height,barmode="stack",template="plotly_white",
                         legend=dict(title="Base",orientation="h",yanchor="bottom",y=1.002,xanchor="right",x=1),
                         margin=dict(l=60,r=40,t=80,b=40),autosize=True,
                         title=f"{sample} — {seg_label} ({seg_id})")

        seg_plot = fig.to_html(include_plotlyjs=("cdn" if seg_idx==0 else False),
                              div_id=f"plot_{seg_label}", config={"responsive":True})

        active = "active" if seg_idx==0 else ""
        tabs_html += f'<button class="b {active}" onclick="show(\'{seg_label}\')">{seg_label}</button>'
        plots_html += f'<div id="d_{seg_label}" class="tab {active}">{seg_plot}</div>'

    # Summary table
    summary_rows = ""
    for s in seg_summary:
        summary_rows += f"<tr><td>{s['label']}</td><td>{s['id']}</td><td>{s['len']:,} bp</td><td>{s['meancov']:.0f}x</td><td>{s['snps']}</td></tr>"

    html = f"""<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>{sample}</title>
<style>
*{{margin:0;padding:0;box-sizing:border-box}}
body{{font-family:Arial;background:#f5f5f5;padding:20px}}
.c{{max-width:1500px;margin:0 auto;background:white;padding:20px;border-radius:8px;box-shadow:0 2px 8px rgba(0,0,0,0.1)}}
h1{{color:#333;border-bottom:3px solid steelblue;padding-bottom:10px}}
h2{{border-bottom:2px solid #ddd;padding-bottom:8px;margin:25px 0 15px 0}}
.info{{background:#f0f8ff;border-left:4px solid steelblue;padding:15px;margin:20px 0;border-radius:4px}}
.stat{{display:inline-block;margin-right:25px;font-size:14px}}
.stat strong{{color:steelblue}}
table.sum{{width:100%;border-collapse:collapse;margin-top:10px;font-size:13px}}
table.sum th{{background:steelblue;color:white;padding:10px;text-align:left}}
table.sum td{{padding:8px;border-bottom:1px solid #ddd}}
table.sum tr:hover{{background:#f5f5f5}}
.tb{{display:flex;gap:10px;margin:20px 0;border-bottom:2px solid #ddd;flex-wrap:wrap}}
.b{{padding:12px 24px;background:#f0f0f0;border:none;cursor:pointer;border-radius:4px 4px 0 0;font-weight:500;transition:0.3s}}
.b:hover{{background:#e0e0e0}} .b.active{{background:steelblue;color:white}}
.tab{{display:none}} .tab.active{{display:block}}
.tab>div{{width:100%!important}}
</style></head><body><div class="c">
<h1>🦠 {sample} — Illumina Multi-segment CoA Report</h1>
<div class="info">
<div class="stat"><strong>Reads:</strong> {total_reads:,}</div>
<div class="stat"><strong>Mapped:</strong> {mapped_reads:,} ({mapped_reads/max(total_reads,1)*100:.1f}%)</div>
<div class="stat"><strong>Segmenten:</strong> {len(seg_summary)}</div>
</div>
<h2>Segment Overzicht</h2>
<table class="sum"><tr><th>Segment</th><th>ID</th><th>Lengte</th><th>Mean Cov</th><th>SNPs (≥{MINAF*100:.0f}%)</th></tr>{summary_rows}</table>
<h2>Visualisaties per Segment</h2>
<div class="tb">{tabs_html}</div>{plots_html}
</div>
<script>
function show(seg){{
    document.querySelectorAll('.tab').forEach(e=>e.classList.remove('active'));
    document.querySelectorAll('.b').forEach(e=>e.classList.remove('active'));
    document.getElementById('d_'+seg).classList.add('active');
    event.target.classList.add('active');
    window.dispatchEvent(new Event('resize'));
}}
</script>
</body></html>"""

    out_html = f"{OUT}/viz/{sample}_report.html"
    with open(out_html,"w") as f: f.write(html)
    print(f"    ✓ {out_html}", flush=True)
    bam.close()

print("\n[✓] Klaar!", flush=True)
PYEOF

say ""
say "Rapporten: $OUT/viz/"
