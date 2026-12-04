"""Builds the Supplementary Fig. 7 notebook (k-means version) from the cell sources below (run once; the .ipynb is what is committed).

usage: python3 upstream/make_nb_suppfig7.py [OUT.ipynb]     (default: 01_suppfig_7.ipynb, run from suppfig7/)
"""
import json, sys

OUT = sys.argv[1] if len(sys.argv) > 1 else "01_suppfig_7.ipynb"
REPO_COMMIT = "<commit>"   # fill in after commit: commit of this repository that holds upstream/

# md5 table of intermediates (Upstream processing cell). md5s are listed for the file kinds in DEPOSITED only; other
# rows show their count (BAMs: read count) or are left out. Kinds: barcodes, bigwig, narrowpeak, union_bed, matrix,
# bam, table.
DEPOSITED = {"barcodes", "bigwig", "narrowpeak", "union_bed", "matrix"}
SHOW_BAM_MD5 = False   # True also lists the md5 of every BAM

INTERMEDIATES = [  # (step, file, kind, count, md5)
    ("01", "`SRR6819238.dedup.bam`", "bam", "148,182,276 alignments (paired-end)", "85ce3dc31948e87c91ebbdecfba5257d"),
    ("01", "`SRR6819238.5.bw`", "bigwig", "", "7559e81fed400e9239b4869deec6b398"),
    ("02 input", "H3K27me3 section 1, deduplicated BAM", "bam", "28,012,000 reads", "b717a6637dbbf93171dd6b0fcd4e7bfd"),
    ("02 input", "H3K27me3 section 2, deduplicated BAM", "bam", "23,384,560 reads", "c5b35b38da8cfff7baad172bdb8dcc30"),
    ("02 input", "H3K27me3 section 3, deduplicated BAM", "bam", "19,054,025 reads", "b6539349cebf70da233d0d333485a5c2"),
    ("02 input", "H3K27me3 section 4, deduplicated BAM", "bam", "22,193,879 reads", "de167eb768a940562749a44ddf23f2e5"),
    ("02 input", "H3K27me3 section 5, deduplicated BAM", "bam", "19,684,464 reads", "a53b8e6598a6298a86e720db060deac8"),
    ("02 input", "H3K27ac section 1, deduplicated BAM", "bam", "42,044,096 reads", "9b548dd54fc3bd06f5d1400739e4bdd5"),
    ("02 input", "H3K27ac section 2, deduplicated BAM", "bam", "36,924,490 reads", "0072d48bc6e18c26f4e911bc12326aaf"),
    ("02 input", "H3K27ac section 3, deduplicated BAM", "bam", "54,378,277 reads", "80980fc542da7a95388b043c9d749d13"),
    ("02 input", "H3K27ac section 4, deduplicated BAM", "bam", "79,552,100 reads", "a0fcad4fe7e57626ab8b4a782f6bb016"),
    ("02a", "H3K27me3 section 1, topic 7 barcodes", "barcodes", "725 spots", "8fae849b5b12d8e9ba8ff7b0a0023725"),
    ("02a", "H3K27me3 section 2, topic 7 barcodes", "barcodes", "856 spots", "781dcf459b1c63c83a8c2a786d8fe87f"),
    ("02a", "H3K27me3 section 3, topic 7 barcodes", "barcodes", "816 spots", "356a9dc3bb5b2e621c5a27ae45126c48"),
    ("02a", "H3K27me3 section 4, topic 7 barcodes", "barcodes", "890 spots", "d78e46bf6bd36a7cd94873966297af9e"),
    ("02a", "H3K27me3 section 5, topic 7 barcodes", "barcodes", "1,071 spots", "8bf289f69e36e5251fa273f05eb71793"),
    ("02a", "H3K27ac section 1, topics 3, 5, 6 barcodes", "barcodes", "1,387 spots", "1d5d843faae53e3a33c3067d3e53dc7e"),
    ("02a", "H3K27ac section 2, topics 3, 5, 6 barcodes", "barcodes", "1,368 spots", "489b0a5773a4969812576d01a874e581"),
    ("02a", "H3K27ac section 3, topics 3, 5, 6 barcodes", "barcodes", "1,484 spots", "9c475c38322d9dd980e902c68f6a8590"),
    ("02a", "H3K27ac section 4, topics 3, 5, 6 barcodes", "barcodes", "2,099 spots", "19ce36603f77b011a743224ffb6204a8"),
    ("02", "H3K27me3 section 1, filtered BAM", "bam", "4,800,237 reads", "5cce0571d306b5b58a8b4a2ec32e6242"),
    ("02", "H3K27me3 section 2, filtered BAM", "bam", "4,340,879 reads", "e1e4d96b8812f13615f5d7b78371c77a"),
    ("02", "H3K27me3 section 3, filtered BAM", "bam", "3,158,751 reads", "a0a731134cd815186ba9813ac52689ff"),
    ("02", "H3K27me3 section 4, filtered BAM", "bam", "4,022,098 reads", "db874424afa53435dbd25b3a9632b074"),
    ("02", "H3K27me3 section 5, filtered BAM", "bam", "6,378,136 reads", "5f88df199fdc6965da44d484d50d0fd7"),
    ("02", "`combined_topic_7_merged.bam`", "bam", "22,700,101 reads", "dd346ab8a08097329647c1520930c83d"),
    ("02", "H3K27ac section 1, filtered BAM", "bam", "14,000,391 reads", "a5abb65c352efbea801a8e004c1639a3"),
    ("02", "H3K27ac section 2, filtered BAM", "bam", "12,218,151 reads", "f85aad1514b5ed884037ca5757cbd00f"),
    ("02", "H3K27ac section 3, filtered BAM", "bam", "19,724,645 reads", "251a13930d1f0c78c20ba186e57cfe10"),
    ("02", "H3K27ac section 4, filtered BAM", "bam", "40,731,805 reads", "b5a8444b9ab1e38bdf6c394c598cfa5d"),
    ("02", "`combined_topic_3_5_6_merged.bam`", "bam", "86,674,992 reads", "f4cf5c642ab3e57ced063300c4539a66"),
    ("03", "`combined_topic_7_merged.5.bw`", "bigwig", "", "de865cffed009c2ad91d562299227f3b"),
    ("03", "`combined_topic_3_5_6_merged.5.bw`", "bigwig", "", "576b8c0a738a5767fd1654acd3780416"),
    ("04", "`combined_topic_7_merged.bam_narrow_peaks.narrowPeak`", "narrowpeak", "303,838 lines", "1143e813a7f1d4e43c22d9325277f3dc"),
    ("04", "`combined_topic_3_5_6_merged_peaks.narrowPeak`", "narrowpeak", "472,856 lines", "72eb0704d1216d916024973410f7b297"),
    ("05, 07", "`k27me3_union_peaks.bed`", "union_bed", "32,853 lines", "2a37c59fa5f2cd12c91af727ac1a282b"),
    ("05, 07", "`k27ac_union_peaks.bed`", "union_bed", "30,300 lines", "33952c792b906308d8e28de52fd036b5"),
    ("05, 07", "`k27me3_matrix.gz` (decompressed `60efa2c493c7074d856d351cde4b843a`)", "matrix", "32,853 rows", "e057f9fbc995d4cdaa20ecd3f510a18d"),
    ("05, 07", "`k27ac_matrix.gz` (decompressed `e66876f996270d60efa9e3f8cc70dc9f`)", "matrix", "30,300 rows", "9824ec52d005b0bfbcfc4683f539d37e"),
    ("notebook", "`suppfig7_kmeans_cluster_summary.tsv`", "table", "", "30c0e7e01ae138e9cf86b1a7fda5fc48"),
    ("notebook", "`suppfig7_kmeans_H3K27me3_rows.tsv`", "table", "", "e3d4dea56b3e021d061de0fb3cd90064"),
    ("06, notebook", "`suppfig7_kmeans_H3K27ac_rows.tsv`", "table", "", "172a533be30d574594cc3b5c3cfdb247"),
]


def md5_table():
    out = ["| Step | File | Count | md5 |", "|---|---|---|---|"]
    for step, name, kind, count, h in INTERMEDIATES:
        show = kind in DEPOSITED or (kind == "bam" and SHOW_BAM_MD5)
        if show or count:
            out.append(f"| {step} | {name} | {count} | {'`' + h + '`' if show else ''} |")
    out += ["", "BAMs are checked by read count (`samtools view -c`; each mate counts in the paired-end ATAC-seq BAM)"
            + (" and by md5." if SHOW_BAM_MD5 else ", not by md5.")]
    return "\n".join(out)


cells = []
def md(s): cells.append(dict(cell_type="markdown", metadata={},
                             source=s.strip("\n").replace("{REPO_COMMIT}", REPO_COMMIT).replace("{MD5_TABLE}", md5_table())))
def code(s): cells.append(dict(cell_type="code", metadata={}, execution_count=None, outputs=[], source=s.strip("\n")))

md(r"""
# Supplementary Fig. 7: ATAC-seq signal at SPACE-Tag H3K27me3 and H3K27ac peaks

Redraws the four heatmaps of Supplementary Fig. 7 from the files in `processed_data/space-tag/suppfig7/`, writes the
cluster tables, then checks the numbers behind the figure. Nothing else is read.

The figure has two blocks, one per histone mark. In each block, every row is one SPACE-Tag peak of that mark (±3 kb around the peak centre), and the same rows are drawn twice: ATAC-seq signal on the left, SPACE-Tag signal on the right.

- **H3K27me3 block:** 32,853 H3K27me3 peaks called on SPACE-Tag reads from the cortex (STAMP topic 7; five sections pooled).
- **H3K27ac block:** 30,300 H3K27ac peaks called on SPACE-Tag reads from the cortex (STAMP topics 3, 5 and 6; four sections pooled).
- **ATAC-seq (left heatmap in both blocks):** adult mouse prefrontal cortex (Cusanovich et al.; GSM3034633, SRR6819238). This one dataset is used for both blocks.

Rows are grouped by k-means (k = 3) on the SPACE-Tag signal only, so ATAC-seq does not influence the ordering. ATAC-seq signal at H3K27ac peaks shows that SPACE-Tag H3K27ac marks accessible chromatin. The lack of ATAC-seq signal at H3K27me3 peaks shows that SPACE-Tag H3K27me3 marks repressed chromatin.

**Version shown: k-means.** For each mark the peak set is the union of the top 20,000 SPACE-Tag peaks under five
rankings (fold enrichment, width, −log10 P, −log10 q, fold enrichment × width), with duplicates removed. Peaks are
partitioned by k-means (k = 3) on the SPACE-Tag signal only, so the ATAC-seq signal plays no part in the partition.
Clusters are ordered by mean SPACE-Tag signal, highest first, and peaks within a cluster are sorted by mean SPACE-Tag
signal. All peaks are shown; both colour scales run from 0 to 50.

The layout, fonts and labels of the published figure were finished in Illustrator; this notebook reproduces the data
content of each panel, not the artwork.

**Input files.** The matrices were computed upstream by [`upstream/05_make_matrix_union.sh`](upstream/05_make_matrix_union.sh)
and are not recomputed here. [`upstream/07_export_inputs.py`](upstream/07_export_inputs.py) copied them byte for byte,
with the union peak files, into `processed_data/space-tag/suppfig7/`. Their md5s are in `MANIFEST.md5` next to this
notebook. *Upstream processing* below gives the chain from sequencing reads to these files: run order, software and the
md5 of every intermediate. Scripts: [`upstream/`](upstream/), repository commit `{REPO_COMMIT}`.

| File | Content | Panels | Made by |
|---|---|---|---|
| `k27me3_matrix.gz` | deepTools computeMatrix reference-point matrix: peak centre, ±3 kb, 50 bp bins, zero-signal regions skipped; samples ATAC then SPACE-Tag | H3K27me3 peaks: ATAC, SPACE-Tag | [`05_make_matrix_union.sh`](upstream/05_make_matrix_union.sh) (deepTools 3.5.6) from `SRR6819238.5.bw` ([`01`](upstream/01_atac_reprocess/)) and `combined_topic_7_merged.5.bw` ([`02`](upstream/02_filter_bams_by_topic.sh), [`03`](upstream/03_bam_to_bigwig.sh)) |
| `k27ac_matrix.gz` | as above, for H3K27ac | H3K27ac peaks: ATAC, SPACE-Tag | [`05_make_matrix_union.sh`](upstream/05_make_matrix_union.sh) (deepTools 3.5.6) from `SRR6819238.5.bw` ([`01`](upstream/01_atac_reprocess/)) and `combined_topic_3_5_6_merged.5.bw` ([`02`](upstream/02_filter_bams_by_topic.sh), [`03`](upstream/03_bam_to_bigwig.sh)) |
| `k27me3_union_peaks.bed` | union peak set (chrom, start, end, name); the regions given to computeMatrix | H3K27me3 peaks | [`05_make_matrix_union.sh`](upstream/05_make_matrix_union.sh) from the SPACE-Tag H3K27me3 narrowPeak file made by [`04_call_peaks.sh`](upstream/04_call_peaks.sh) (MACS3 3.0.3b) |
| `k27ac_union_peaks.bed` | as above, for H3K27ac | H3K27ac peaks | [`05_make_matrix_union.sh`](upstream/05_make_matrix_union.sh) from the SPACE-Tag H3K27ac narrowPeak file made by [`04_call_peaks.sh`](upstream/04_call_peaks.sh) (MACS2 2.2.9.1) |
| `MANIFEST.md5` (next to this notebook; paths relative to this folder) | md5 of every file above; checked in the first code cell | all | [`07_export_inputs.py`](upstream/07_export_inputs.py) |

computeMatrix ran with `--skipZeros`, so a matrix can hold fewer rows than its BED file; the Checks cell tests the
matrix row count and reports the BED line count separately.

**bigWigs read by `05_make_matrix_union.sh`.** All made with deepTools bamCoverage 3.5.6, `--binSize 20 --smoothLength 300
--normalizeUsing RPGC --effectiveGenomeSize 2150570000 --ignoreForNormalization chrX`.

* ATAC-seq: `SRR6819238.5.bw`, from SRR6819238 by [`upstream/01_atac_reprocess/`](upstream/01_atac_reprocess/)
* SPACE-Tag H3K27me3: `combined_topic_7_merged.5.bw` (5 sections, cortical STAMP topic 7), by
  [`02_filter_bams_by_topic.sh`](upstream/02_filter_bams_by_topic.sh) then [`03_bam_to_bigwig.sh`](upstream/03_bam_to_bigwig.sh)
* SPACE-Tag H3K27ac: `combined_topic_3_5_6_merged.5.bw` (4 sections, cortical STAMP topics 3, 5 and 6), by the same two scripts

**Peaks.** The two marks were called with different peak callers and settings (exact commands in
[`04_call_peaks.sh`](upstream/04_call_peaks.sh)): H3K27me3 with MACS3 3.0.3b, H3K27ac with MACS2 2.2.9.1.

**Software environment.** Save the text below as `environment.yml`, then run
`micromamba create -f environment.yml` (or `conda env create -f environment.yml`) and
`micromamba run -n spacetag_suppfig7 jupyter lab`, or run the notebook headless with
`micromamba run -n spacetag_suppfig7 jupyter nbconvert --to notebook --execute --inplace 01_suppfig_7.ipynb`.

```yaml
name: spacetag_suppfig7
channels:
  - conda-forge
dependencies:
  - python=3.11.15
  - numpy=2.4.3
  - scikit-learn=1.8.0   # version that produced the figure; k-means labels can change between versions
  - matplotlib-base=3.10.8
  - jupyterlab
  - nbconvert
  - ipykernel
```

Paths are relative to the folder the notebook runs in (Jupyter starts the kernel in the notebook's folder). Outputs go
to `suppfig7_output/` in that folder. To read the inputs from elsewhere, edit `D` in the first code cell or set the
environment variable `SUPPFIG7_DATA`.
""")

md(r"""
## Upstream processing

The notebook does not run these steps. They rebuild its four input files from sequencing reads. The scripts are in
[`upstream/`](upstream/), numbered in run order (this repository, commit `{REPO_COMMIT}`). Each script states its inputs,
outputs and software in its header; site-specific paths are arguments or `<placeholders>`.

**Starting point.** Upstream starts from the per-section deduplicated BAM files written by the
spatial_multiome_processing pipeline for regular-Visium SPACE-Tag: reads aligned to mm10 with Bowtie2 2.5.2
(`--very-sensitive-local`) and processed with samtools 1.18, spot barcode in the `CB` tag (versions from the BAM `@PG`
records). The second SPACE-Tag input is, per section, the list of spot barcodes assigned to the cortical STAMP topics
(`<section>_topic_<topics>_barcodes.txt`). H3K27me3: 5 sections, STAMP topic 7. H3K27ac: 4 sections, STAMP topics 3, 5
and 6. Step 02a writes these lists: spots are assigned to the topic with the largest STAMP proportion after removing
topics that do not correspond to tissue domains (H3K27me3: Topic2, Topic8; H3K27ac: Topic2, Topic7, Topic8), and the
cortex topics (H3K27me3: 7; H3K27ac: 3, 5, 6) are pooled across sections with a clean cortical region. Peaks are called
with MACS3 3.0.3b (H3K27me3) and MACS2 2.2.9.1 (H3K27ac); the commands are under *Notes for rerunning*. The ATAC-seq
track starts from SRA run SRR6819238.

| Step | Script | Command | Inputs → outputs |
|---|---|---|---|
| 01 | [`01_atac_reprocess/`](upstream/01_atac_reprocess/) | `sbatch download_sra.sh SRR6819238 <fastq dir>`; set the placeholders in `config.yaml`; in that folder `snakemake results/04_bigwigs/SRR6819238.5.bw --cores 8` | SRR6819238 FASTQ, mm10 Bowtie2 index → `SRR6819238.dedup.bam` → `SRR6819238.5.bw` |
| 02a | [`02a_export_topic_barcodes.R`](upstream/02a_export_topic_barcodes.R) | `Rscript upstream/02a_export_topic_barcodes.R <Seurat object> <topic proportion dir> <removed topics> <topics> <barcode dir>`; H3K27me3 `Topic2,Topic8 7`, H3K27ac `Topic2,Topic7,Topic8 3,5,6` | merged Seurat object of the mark, STAMP topic proportions per section → `<section>_topic_<topics>_barcodes.txt` |
| 02 | [`02_filter_bams_by_topic.sh`](upstream/02_filter_bams_by_topic.sh) | `sbatch upstream/02_filter_bams_by_topic.sh <mark> <sample sheet> <barcode dir> <out root>`, mark `H3K27me3` or `H3K27ac`; sheet format in [`02_sample_sheet_template.tsv`](upstream/02_sample_sheet_template.tsv) | deduplicated BAMs, topic barcode lists from 02a → `<section>_filtered.bam`, `combined_topic_7_merged.bam` (H3K27me3), `combined_topic_3_5_6_merged.bam` (H3K27ac) |
| 03 | [`03_bam_to_bigwig.sh`](upstream/03_bam_to_bigwig.sh) | `sbatch upstream/03_bam_to_bigwig.sh <combined_topic_*_merged.bam>` | merged BAM → `combined_topic_*_merged.5.bw` next to it |
| 04 | [`04_call_peaks.sh`](upstream/04_call_peaks.sh) | `sbatch upstream/04_call_peaks.sh H3K27me3 combined_topic_7_merged.bam [outdir]`; `sbatch upstream/04_call_peaks.sh H3K27ac combined_topic_3_5_6_merged.bam [outdir]` | merged BAM → `combined_topic_7_merged.bam_narrow_peaks.narrowPeak`, `combined_topic_3_5_6_merged_peaks.narrowPeak` |
| 05 | [`05_make_matrix_union.sh`](upstream/05_make_matrix_union.sh) | `ATAC_BW=<SRR6819238.5.bw> sbatch upstream/05_make_matrix_union.sh <bigWig from 03> <narrowPeak from 04> <matrix dir>/k27me3`, the same for `k27ac` (N = 20,000) | bigWigs from 01 and 03, narrowPeak from 04 → `union_peaks.bed`, `matrix.gz` |
| 06 | [`06_plot_suppfig7_kmeans.py`](upstream/06_plot_suppfig7_kmeans.py) | `python3 upstream/06_plot_suppfig7_kmeans.py <matrix dir> <prefix>` | draws the heatmap panels and cluster tables from the matrices; superseded by this notebook, not needed to reproduce the figure |
| 07 | [`07_export_inputs.py`](upstream/07_export_inputs.py) | `python3 upstream/07_export_inputs.py processed_data/space-tag/suppfig7 <H3K27me3 matrix dir> <H3K27ac matrix dir>` | out_dirs of 05 → the four input files and their md5 list |
| notebook | this file | `jupyter nbconvert --to notebook --execute --inplace 01_suppfig_7.ipynb` | `processed_data/space-tag/suppfig7/` → `suppfig7_output/` |

[`make_nb_suppfig7.py`](upstream/make_nb_suppfig7.py) writes this notebook from its cell sources.

**Notes for rerunning**

* Step 01: request `results/04_bigwigs/SRR6819238.5.bw` as the Snakemake target. Rule `macs3_callpeak` declares an
  output (`_treat_pileup.bdg`) that its command never writes, so a run of rule `all` ends with MissingOutputException.
  The ATAC-seq peaks are not used here.
* Step 04: the two marks use different peak callers and settings (`--outdir` omitted):
  * H3K27me3, MACS3 3.0.3b: `macs3 callpeak -t combined_topic_7_merged.bam -f BAM -g mm -q 0.05 --nolambda --nomodel --extsize 147 -n combined_topic_7_merged.bam_narrow`
  * H3K27ac, MACS2 2.2.9.1: `macs2 callpeak -t combined_topic_3_5_6_merged.bam -f BAM -g 2.7e9 -n combined_topic_3_5_6_merged -q 0.05 --keep-dup all --call-summits --nomodel --extsize 200`

  The H3K27ac narrowPeak holds sub-peak rows from `--call-summits`, so several lines can share one interval; step 05
  keeps columns 1 to 3 and removes duplicates.

**Software**

| Step | Software |
|---|---|
| 01 | sratoolkit, Snakemake 7.32.4 (Python 3.10.14), FastQC 0.11.9, Bowtie2 2.4.5, SAMtools 1.16.1, deepTools 3.5.6 |
| 02a | R, Seurat |
| 02 | samtools 1.21 |
| 03 | deepTools 3.5.6 |
| 04 | MACS3 3.0.3b (H3K27me3), MACS2 2.2.9.1 (H3K27ac) |
| 05 | deepTools 3.5.6, GNU coreutils |
| 06 | Python 3, NumPy, scikit-learn, Matplotlib (superseded by this notebook) |
| 07 | Python 3, standard library only |
| notebook | Python 3.11.15, NumPy 2.4.3, scikit-learn 1.8.0, Matplotlib 3.10.8, nbconvert 7.17.1 |

The H3K27me3 inputs were generated with the scripts in `upstream/` (steps 02a to 05). For H3K27ac, steps 02a and 03–05 were rerun with the same scripts and every output matched the file used for the figure; step 02 was checked by recounting reads. Step 01 (bigWig rule) was rerun and matched the ATAC-seq bigWig (md5 table below).

**md5 of intermediates.** md5s are listed for the files to be deposited. Section numbers are local to this figure.

{MD5_TABLE}

The raw SPACE-Tag data are deposited at [GEO accession]; the ATAC-seq data are Cusanovich et al., GEO GSM3034633.
""")

code(r"""
import os, sys, gzip, json, hashlib
from pathlib import Path
import numpy as np
import matplotlib, sklearn
import matplotlib.pyplot as plt
from sklearn.cluster import KMeans

# Working directory = this suppfig7/ folder; change it if you run the notebook elsewhere
# os.chdir("/path/to/SPACE-Tag-reproducibility/suppfig/suppfig7")
# Data: once deposited, download with: <Zenodo/GEO command>
#   (unpack so that the four input files are in processed_data/space-tag/suppfig7/)
D = Path(os.environ.get("SUPPFIG7_DATA", "processed_data/space-tag/suppfig7"))     # input folder, set only here
FIG = Path("suppfig7_output"); FIG.mkdir(exist_ok=True)                            # outputs next to the notebook
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Nimbus Sans", "Arial", "DejaVu Sans"],
                     "pdf.fonttype": 42, "font.size": 8})

# every input must be listed in, and match, MANIFEST.md5 next to this notebook (paths relative to this folder)
INPUTS = ["k27me3_matrix.gz", "k27me3_union_peaks.bed", "k27ac_matrix.gz", "k27ac_union_peaks.bed"]
listed = {}
for line in Path("MANIFEST.md5").read_text().split("\n"):
    if line.strip():
        h, f = line.split()
        listed[Path(f).name] = h
assert not [f for f in INPUTS if f not in listed], f"not in MANIFEST.md5: {[f for f in INPUTS if f not in listed]}"
for f, h in listed.items():
    assert hashlib.md5((D / f).read_bytes()).hexdigest() == h, f"{f}: md5 differs from MANIFEST.md5"
print(f"all {len(listed)} inputs in {D} match MANIFEST.md5")
""")

code(r"""
# versions used for this run; the Methods quote the scikit-learn version
print("python      ", sys.version.split()[0])
print("numpy       ", np.__version__)
print("scikit-learn", sklearn.__version__)
print("matplotlib  ", matplotlib.__version__)
""")

md(r"""
## Matrices

A deepTools matrix has one JSON header line, then one row per peak: chrom, start, end, name, score, strand and the
bin values, ATAC bins first and SPACE-Tag bins second. Missing values (`nan`) are set to 0, as in the plotting script.
""")

code(r"""
MARKS = {"H3K27me3": "k27me3", "H3K27ac": "k27ac"}       # left half, right half of the figure
K, SEED, ZMAX = 3, 0, 50

def load(p):
    with gzip.open(p, "rt") as fh:
        fh.readline()
        rows = [l.rstrip("\n").split("\t") for l in fh]
    regions = [r[:4] for r in rows]
    m = np.array([[np.nan if v == "nan" else float(v) for v in r[6:]] for r in rows])
    nb = m.shape[1] // 2
    return regions, np.nan_to_num(m[:, :nb]), np.nan_to_num(m[:, nb:]), nb     # ATAC half, SPACE-Tag half

def header(p):
    with gzip.open(p, "rt") as fh:
        return json.loads(fh.readline()[1:])

def centre_flank(mat, nb):
    c = mat[:, nb // 2 - 10: nb // 2 + 10].mean(1)              # +-500 bp
    f = np.concatenate([mat[:, :20], mat[:, -20:]], 1).mean(1)  # 2-3 kb on both sides
    return c, f

DATA = {}
for mark, tag in MARKS.items():
    hdr = header(D / f"{tag}_matrix.gz")
    assert hdr["sample_labels"] == ["ATAC", "SPACE-Tag"], f"{tag}: unexpected sample order {hdr['sample_labels']}"
    regions, atac, st, nb = load(D / f"{tag}_matrix.gz")
    n_bed = sum(1 for l in open(D / f"{tag}_union_peaks.bed") if l.strip())
    DATA[mark] = dict(regions=regions, atac=atac, st=st, nb=nb, n_bed=n_bed)
    print(f"{mark}: {len(regions):,} matrix rows, {nb} bins per sample; union BED {n_bed:,} lines")
""")

md(r"""
## k-means on the SPACE-Tag signal

k-means (k = 3, `n_init = 20`, `random_state = 0`) on the SPACE-Tag half of each matrix only. Clusters are renamed
C1–C3 by mean SPACE-Tag signal, highest first; rows within a cluster are sorted by mean SPACE-Tag signal (stable sort).
""")

code(r"""
for mark, r in DATA.items():
    st = r["st"]
    lab = KMeans(n_clusters=K, n_init=20, random_state=SEED).fit_predict(st)
    corder = sorted(range(K), key=lambda k: -st[lab == k].mean())
    order, bounds, sizes = [], [], []
    for k in corder:
        idx = np.where(lab == k)[0]
        idx = idx[np.argsort(-st[idx].mean(1), kind="stable")]
        order.extend(idx); sizes.append(len(idx)); bounds.append(len(order))
    r.update(lab=lab, corder=corder, order=np.array(order), bounds=bounds, sizes=sizes,
             newlab={k: n + 1 for n, k in enumerate(corder)})
    print(mark, "peaks", len(order), "cluster sizes", sizes)
""")

md(r"""
## Heatmaps

Colour maps (Blues, Reds), colour range (0 to 50 in all four panels), bilinear interpolation, horizontal layout and
the cluster boundaries follow [`upstream/06_plot_suppfig7_kmeans.py`](upstream/06_plot_suppfig7_kmeans.py), the
original plotting script. Cluster sizes are given in the summary table and the Checks, not on the figure. The same
code writes two renderings at 300 dpi: `suppfig7.png`/`.pdf` (6.2 × 5.4 in) and the tall `suppfig7_tall.png`/`.pdf`
(6.2 × 9 in). The heatmap layers are rasterized in the PDF.
""")

code(r"""
def draw(fig_h, name):
    fig = plt.figure(figsize=(6.2, fig_h))
    # fixed margins in inches so both renderings keep the same text spacing
    top_in, bot_in, cb_in, cbgap_in = 0.55, 0.88, 0.11, 0.30
    y0 = bot_in / fig_h; h = 1 - (top_in + bot_in) / fig_h
    cby = (bot_in - cbgap_in - cb_in) / fig_h + 0.0
    xpos = [0.06, 0.27, 0.56, 0.77]; w = 0.19
    for i, (mark, r) in enumerate(DATA.items()):
        atac, st, nb, order, bounds = r["atac"], r["st"], r["nb"], r["order"], r["bounds"]
        for j, (mat, cmap, top, cblab) in enumerate([
                (atac[order], "Blues", "ATAC (prefrontal cortex)\nCusanovich et al.", "ATAC-seq signal"),
                (st[order], "Reds", f"{mark} (cortex)\nSPACE-Tag", "SPACE-Tag signal")]):
            ax = fig.add_axes([xpos[2 * i + j], y0, w, h])
            im = ax.imshow(mat, aspect="auto", cmap=cmap, vmin=0, vmax=ZMAX,
                           interpolation="bilinear", rasterized=True)
            for b in bounds[:-1]:
                ax.axhline(b - 0.5, color="black", lw=0.6)                 # cluster boundaries
            ax.set_xticks([-0.5, nb / 2 - 0.5, nb - 0.5])
            ax.set_xticklabels(["−3 kb", "Center", "3 kb"], fontsize=6.5)
            tl = ax.get_xticklabels(); tl[0].set_ha("left"); tl[2].set_ha("right")
            ax.set_yticks([])
            ax.set_title(top, fontsize=6.5, pad=3)
            for s in ax.spines.values():
                s.set_linewidth(0.6)
            cax = fig.add_axes([xpos[2 * i + j], cby, w, cb_in / fig_h])
            cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[0, 20, 40])
            cb.outline.set_linewidth(0.5); cax.tick_params(labelsize=6, length=2)
            cb.set_label(cblab, fontsize=7, labelpad=2)
        fig.text((xpos[2 * i] + xpos[2 * i + 1] + w) / 2, 1 - 0.12 / fig_h, f"{mark} peaks",
                 ha="center", va="top", fontsize=8, fontweight="bold")
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"{name}.{ext}", dpi=300)
    return fig

fig = draw(5.4, "suppfig7")             # proportions of the published panel
fig_tall = draw(9.0, "suppfig7_tall")   # tall version, 6.2 x 9 in
""")

md(r"""
## Quantification (not part of the published figure)

The heatmaps above share one colour scale (0 to 50) for all four panels, so the ATAC-seq signal, whose means are in
the single digits, appears faint. The plot below shows the same matrices as mean profiles over the large cluster C3 of
each mark (mean per 50 bp bin, −3 to 3 kb). Panel A draws the ATAC-seq profiles at the two peak sets on one shared
y-axis; panel B draws the SPACE-Tag profiles. The ATAC-seq centre/flank ratios are the values of the cluster summary
below (centre ±500 bp, flank 2–3 kb).
""")

code(r"""
x = (np.arange(DATA["H3K27ac"]["nb"]) + 0.5) * 0.05 - 3                       # bin centres in kb, 50 bp bins
STYLE = {"H3K27me3": dict(ls="--", lw=1.0), "H3K27ac": dict(ls="-", lw=1.0)}
fig2, (axa, axb) = plt.subplots(1, 2, figsize=(4.4, 1.9), sharex=True)
for mark, r in DATA.items():
    c3 = r["lab"] == r["corder"][-1]                             # C3: lowest mean SPACE-Tag signal, the large cluster
    axa.plot(x, r["atac"][c3].mean(0), color="#2b6cb0", label=f"{mark} peaks (C3, n = {c3.sum():,})", **STYLE[mark])
    axb.plot(x, r["st"][c3].mean(0), color="#c53030", label=f"{mark} peaks (C3, n = {c3.sum():,})", **STYLE[mark])
    ac, af = centre_flank(r["atac"], r["nb"])
    print(f"ATAC-seq centre/flank, C3 of {mark} peaks: {ac[c3].mean() / af[c3].mean():.2f}")
for ax, title, ylab in [(axa, "A  ATAC-seq at SPACE-Tag peaks", "mean ATAC-seq signal"),
                        (axb, "B  SPACE-Tag at its own peaks", "mean SPACE-Tag signal")]:
    ax.set_title(title, fontsize=7, loc="left", pad=3)
    ax.set_ylabel(ylab, fontsize=6.5); ax.set_ylim(bottom=0)
    ax.set_xticks([-3, 0, 3]); ax.set_xticklabels(["−3 kb", "Center", "3 kb"], fontsize=6.5)
    ax.tick_params(labelsize=6.5, length=2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.legend(fontsize=5.5, frameon=False, loc="upper right")
fig2.tight_layout()
fig2.savefig(FIG / "suppfig7_atac_profiles.pdf"); fig2.savefig(FIG / "suppfig7_atac_profiles.png", dpi=200)
""")

md(r"""
## Cluster summary and per-peak tables

Centre: mean of the 20 bins around the peak centre (±500 bp). Flank: mean of the outer 20 bins on each side
(2–3 kb from the centre). Written to `suppfig7_output/` with the columns of the tables written by `06_plot_suppfig7_kmeans.py`.
""")

code(r"""
PREFIX = FIG / "suppfig7_kmeans"
with open(f"{PREFIX}_cluster_summary.tsv", "w") as summary:
    summary.write("mark\tcluster\tn_peaks\tSPACE_Tag_centre_mean\tSPACE_Tag_flank_mean\tATAC_centre_mean\tATAC_flank_mean\tATAC_centre_over_flank\n")
    for mark, r in DATA.items():
        regions, atac, st, nb, lab, order, newlab = (r[x] for x in ("regions", "atac", "st", "nb", "lab", "order", "newlab"))
        ac, af = centre_flank(atac, nb); sc, sf = centre_flank(st, nb)
        for k in r["corder"]:
            s = lab == k
            summary.write(f"{mark}\tC{newlab[k]}\t{s.sum()}\t{sc[s].mean():.3f}\t{sf[s].mean():.3f}\t{ac[s].mean():.3f}\t{af[s].mean():.3f}\t{ac[s].mean()/af[s].mean():.2f}\n")
        with open(f"{PREFIX}_{mark}_rows.tsv", "w") as fh:
            fh.write("rank\tcluster\tchrom\tstart\tend\tATAC_mean\tSPACE_Tag_mean\n")
            for rk, j in enumerate(order):
                g = regions[j]
                fh.write(f"{rk+1}\tC{newlab[lab[j]]}\t{g[0]}\t{g[1]}\t{g[2]}\t{atac[j].mean():.3f}\t{st[j].mean():.3f}\n")
print(Path(f"{PREFIX}_cluster_summary.tsv").read_text())
""")

md("## Checks: the numbers behind the figure")

code(r"""
# expected values: cluster summary of the figure (suppfig7_kmeans_cluster_summary.tsv)
EXPECTED = {
    "H3K27me3": dict(n=32853, sizes=[4, 100, 32749], ratio=[1.26, 0.99, 1.46]),
    "H3K27ac":  dict(n=30300, sizes=[1, 20, 30279], ratio=[2.07, 1.30, 2.71]),
}
checks = {}
for mark, r in DATA.items():
    e = EXPECTED[mark]
    ac, af = centre_flank(r["atac"], r["nb"])                               # recomputed from the matrix
    ratio = [float(f"{ac[r['lab'] == k].mean() / af[r['lab'] == k].mean():.2f}") for k in r["corder"]]
    checks[f"{mark} union peaks (matrix rows)"] = (len(r["regions"]), e["n"])
    checks[f"{mark} cluster sizes C1, C2, C3"] = ([int(s) for s in r["sizes"]], e["sizes"])
    checks[f"{mark} ATAC centre/flank C1, C2, C3"] = (ratio, e["ratio"])

print(f"{'':4} {'check':<36} {'got':<24} expected")
for k, (got, want) in checks.items():
    print(f"{'OK' if got == want else 'FAIL':4} {k:<36} {str(got):<24} {want}")
for mark, r in DATA.items():
    print(f"info {mark}: union_peaks.bed {r['n_bed']:,} lines, matrix {len(r['regions']):,} rows")
assert all(g == w for g, w in checks.values()), "a number differs from the figure"
""")

nb = dict(cells=cells, metadata=dict(kernelspec=dict(display_name="Python 3", language="python", name="python3"),
          language_info=dict(name="python")), nbformat=4, nbformat_minor=5)
for i, c in enumerate(nb["cells"]): c["id"] = f"c{i:02d}"
with open(OUT, "w") as fh:
    json.dump(nb, fh, indent=1, ensure_ascii=False)
