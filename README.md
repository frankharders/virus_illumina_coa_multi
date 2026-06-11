# virus_illumina_coa_multi

Illumina paired-end virus minority variant calling & Certificate of Analysis (CoA) reporting pipeline for **multi-segment** viruses (BTV, EHDV, NDV, SFTS, Avian Influenza).

Developed at **Wageningen Bioveterinary Research (WBVR)** — Veterinary Integrative Data Analytics Department.

---

> **MULTI-SEGMENT**
> This pipeline handles segmented virus genomes provided as a single multi-contig FASTA (one contig per segment) with a matching merged GFF3.
> For non-segmented viruses (e.g. SARS-CoV-2) use the single-segment version: `virus_illumina_coa_single`.

---

## Overview

The pipeline takes raw Illumina paired-end shotgun/metagenomic reads and produces, **per segment**:

- Minority variant calls (down to 5% allele frequency) annotated with gene and amino-acid changes
- A CoA variant table suitable for diagnostic reporting
- An interactive, zoomable HTML report with a tab per segment (genome coverage, per-gene coverage, IGV-style pileup snippets)
- A majority-rule consensus sequence (no IUPAC ambiguity codes), one record per segment

All variant calling uses **VarScan2** with parameters tuned for Illumina base quality, consistent with the ONT and single-segment Illumina pipelines.

## Pipeline steps

1. **fastp** — adapter trimming, quality filtering (Q20), length filtering (min 50 bp)
2. **bwa-mem2** — short-read alignment against the multi-contig reference (with read group tagging)
3. **VarScan2** (`mpileup2snp`) — minority variant calling, run separately per segment via `mpileup -r`
4. **bcftools csq** — gene / amino-acid consequence annotation
5. **Table generation** — per-segment CoA table, full variant table, QC allele-frequency distribution

Visualization and consensus are separate scripts run after the main pipeline.

## Scripts

| Script | Purpose |
|--------|---------|
| `virus_illumina_variants_coa_multi.sh` | Main pipeline: trimming → alignment → per-segment variant calling → annotation → tables |
| `virus_illumina_variants_coa_viz_multi.sh` | Interactive HTML report, tab per segment (coverage, per-gene plots, IGV-style SNP pileup snippets) |
| `virus_consensus_majority.sh` | Majority-rule consensus FASTA (multi-contig; N below coverage threshold, no ambiguity codes) |
| `make_minority_variant_testset.sh` | Helper: build a synthetic minority-variant test dataset with ground-truth VCF |

## Requirements

### Compute environment
- Host: `lelycompute-02.wur.nl` (hostname check is enforced in scripts)
- Conda/mamba environments

### Conda environments

**`coa_illumina`** (variant calling + consensus):
```
mamba env create -f envs/coa_illumina_env.yml
```
Key tools: `bwa-mem2`, `bwa`, `samtools`, `fastp`, `varscan`, `bcftools`, `mosdepth`, `bedtools`, `htslib`

**`coa_viz`** (visualization + consensus):
```
mamba env create -f envs/coa_viz_env.yml
```
Key tools: `python`, `pysam`, `pandas`, `plotly`, `biopython`, `matplotlib`, `seaborn`

## Input

### Reads
Paired-end FASTQ files in a reads directory (default `RAWREADS/`):
```
<sample>_R1.fastq.gz
<sample>_R2.fastq.gz
```

### Reference
- A **multi-contig** reference FASTA — one contig per segment
- A matching **merged** GFF3 annotation covering all segments (seqids must match the FASTA contig IDs)

Segments are auto-detected from the FASTA headers and labelled `seg1`, `seg2`, `seg3`, … in the order they appear. If the GFF3 lacks `mRNA`/`transcript` features, the pipeline synthesizes `gene`/`mRNA`/`exon` features from CDS records per segment so that `bcftools csq` can annotate.

#### Preparing a combined reference
Concatenate the per-segment FASTAs and GFF3s into one file each, e.g. for SFTS:
```
SFTS-HB29-SML.fa     # 3 contigs: S (NC_018137.1), M (NC_018138.1), L (NC_018136.1)
SFTS-HB29-SML.gff3   # merged annotation for all three
```

## Usage

### 1. Variant calling
```bash
mamba activate coa_illumina

bash scripts/virus_illumina_variants_coa_multi.sh \
    -r references/SFTS-HB29-SML.fa \
    -g references/SFTS-HB29-SML.gff3 \
    -i RAWREADS \
    -o results \
    -t 16
```

### 2. Visualization
```bash
mamba activate coa_viz

bash scripts/virus_illumina_variants_coa_viz_multi.sh \
    -o results \
    -r references/SFTS-HB29-SML.fa \
    -g references/SFTS-HB29-SML.gff3
```

### 3. Consensus sequence
```bash
mamba activate coa_viz   # or coa_illumina

bash scripts/virus_consensus_majority.sh \
    -o results \
    -r references/SFTS-HB29-SML.fa
```

## Parameters

### `virus_illumina_variants_coa_multi.sh`

| Flag | Description | Default |
|------|-------------|---------|
| `-r` | Reference FASTA, multi-contig (**required**) | — |
| `-g` | Merged GFF3 annotation | — |
| `-i` | Reads directory | `RAWREADS` |
| `-o` | Output directory | `results` |
| `-t` | Threads | `8` |
| `-d` | Minimum read depth | `10` |
| `-f` | Minimum allele frequency (variant calling) | `0.05` |
| `-m` | Minimum allele frequency (minorities / CoA) | `0.05` |
| `-q` | VarScan2 p-value | `0.001` |
| `-D` | Max read depth per position | `50000` |

### `virus_illumina_variants_coa_viz_multi.sh`

| Flag | Description | Default |
|------|-------------|---------|
| `-o` | Results directory (**required**) | — |
| `-r` | Reference FASTA (**required**) | — |
| `-g` | GFF3 annotation | — |
| `-m` | Minimum AF for SNP snippets | `0.05` |
| `-c` | Context bp left/right of SNP | `10` |

### `virus_consensus_majority.sh`

| Flag | Description | Default |
|------|-------------|---------|
| `-o` | Results directory (**required**) | — |
| `-r` | Reference FASTA (**required**) | — |
| `-d` | Min coverage; below this → `N` | `1000` |
| `-f` | Min fraction for majority base (0 = always pick highest) | `0.0` |

### `make_minority_variant_testset.sh`

| Flag | Description | Default |
|------|-------------|---------|
| `-r` | Reference FASTA (WT) (**required**) | — |
| `-o` | Output directory | `testset` |
| `-s` | Substitution rate for mutant | `0.01` |
| `-a` | Minority allele fraction | `0.10` |
| `-n` | Total read pairs | `500000` |
| `-l` | Read length | `150` |

## Output structure

```
results/
├── trimmed/                              fastp-trimmed reads
├── alignments/
│   ├── <sample>.sorted.bam               sorted, indexed alignment (all segments)
│   └── <sample>.sorted.bam.bai
├── variants/
│   ├── <sample>.seg<N>.raw.vcf.gz        VarScan2 calls per segment
│   └── <sample>.seg<N>.csq.vcf.gz        annotated calls per segment
├── tables/
│   ├── <sample>.seg<N>.coa.tsv           CoA variant table per segment
│   ├── <sample>.seg<N>.variants.tsv      all variants per segment
│   └── <sample>.seg<N>.varscan_qc.tsv    allele-frequency distribution per segment
├── consensus/
│   ├── <sample>.consensus.fasta          majority-rule consensus (one record per segment)
│   ├── <sample>.consensus_stats.tsv      per-segment N-count, %N, changes vs reference
│   └── all_consensus.fasta               all samples/segments combined
├── viz/
│   └── <sample>_report.html              interactive report, tab per segment
└── logs/                                 per-sample logs + fastp reports
```

## CoA table format

| Column | Description |
|--------|-------------|
| Variant Type | SNP or INDEL |
| Variant Position | e.g. `C144G` |
| Coverage | read depth at position |
| Length | variant length |
| Frequency | allele frequency (%) |
| Segment | seg1 / seg2 / seg3 … |
| Gene | annotated gene, or `Intergenic` |
| AA change | e.g. `34D>34E`, `41K>41*`, or `Untranslated` |

## Illumina-specific settings (vs ONT)

| Parameter | Illumina | ONT |
|-----------|----------|-----|
| `mpileup -Q` (min base quality) | 20 | 5 |
| VarScan `--min-avg-qual` | 20 | 5 |
| VarScan `--strand-filter` | 1 (on) | 0 (off) |

Illumina has higher per-base quality and meaningful strand information, so the strand-bias filter is enabled and quality thresholds are higher.

## Validation

The pipeline has been validated against a synthetic ground-truth dataset created with `make_minority_variant_testset.sh` (SFTS HB29, three segments):

- **123 minority variants** introduced at **10% allele frequency** via `mutate.sh`
- Reads simulated with `randomreads.sh`, mixed 90% wild-type / 10% mutant
- Pipeline recovered **all 123 variants** at the correct positions
- Observed allele frequencies clustered tightly around the expected 10% (per-segment means 9.9–10.2%; 122/123 within the 8–12% window)
- Majority-rule consensus correctly reported **0 changes** from reference (minority variants at 10% do not alter the majority base)

To reproduce:
```bash
mamba activate bbmap
bash make_minority_variant_testset.sh -r references/SFTS-HB29-SML.fa -o testset -s 0.01 -a 0.10 -n 500000

mamba activate coa_illumina
bash scripts/virus_illumina_variants_coa_multi.sh \
    -r references/SFTS-HB29-SML.fa -g references/SFTS-HB29-SML.gff3 \
    -i testset/RAWREADS -o testset/results -t 16

# Compare testset/results/tables/*.coa.tsv against testset/expected_frequencies.tsv
```

## Consensus calling

The consensus uses **pure majority rule**: at each position the most frequent base (A/C/G/T) is selected. IUPAC ambiguity codes (R/Y/W/S/K/M) are never produced. Positions with coverage below the threshold (default 1000×) are set to `N` — note this typically affects segment ends, where coverage tapers off. Only substitutions are considered (no indels). Works on multi-contig references, producing one consensus record per segment (`<sample>_<contig>`).

## Notes & known issues

- **GFF gene-name display**: When the input GFF3 only provides CDS features with `ID=cds-...` (and no `gene=`/`Name=` attribute), the synthesized gene name in the CoA `Gene` column appears as `ID=cds-<accession>` rather than a clean gene symbol. Amino-acid consequence calling is unaffected and remains correct. A cosmetic fix to extract cleaner gene names is planned.
- The pipeline assumes **shotgun / metagenomic** data. For amplicon (e.g. ARTIC) data, primer clipping must be added before variant calling.
- Segment labels (`seg1`, `seg2`, …) follow FASTA header order, not biological segment names. The contig ID is shown alongside the label throughout the reports.

## Author

Frank Harders — Veterinary Integrative Data Analytics Department, Wageningen Bioveterinary Research
GitHub: [@frankharders](https://github.com/frankharders)

## Related pipelines

- `virus_ont_coa` — ONT (Nanopore) single-segment CoA pipeline
- `virus_ont_coa_multi` — ONT multi-segment CoA pipeline
- `virus_illumina_coa_single` — Illumina single-segment CoA pipeline
