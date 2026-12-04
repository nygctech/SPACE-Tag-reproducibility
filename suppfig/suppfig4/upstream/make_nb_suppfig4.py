"""Builds the Supplementary Fig. 4e notebook from the cell sources below (run once; the .ipynb is what is committed).

usage: python3 upstream/make_nb_suppfig4.py [OUT.ipynb]     (default: 01_suppfig_4.ipynb, run from suppfig4/)
"""
import json, sys

OUT = sys.argv[1] if len(sys.argv) > 1 else "01_suppfig_4.ipynb"
REPO_COMMIT = "<commit>"   # fill in after commit: commit of this repository that holds upstream/

# per selected library: id, spots, in-tissue fragments, after subsampling, broadPeak lines,
# md5 of fragments (01), in-tissue barcode list, broadPeak, counts (05)
LIBS = [
    ("H3K27ac_before",    3936, 36865833, 36865833, 130586, "7cb02c1bdeb143bc0d266b98371cb0bf", "59cc2b8e0103ef5714b3c72ae826e1ba", "b88efe7f1b7bcc5413169a65ed260491", "d23ed48082ec0149d6ec504a5d545640"),
    ("H3K27ac_after_01",  4157, 71301562, 36866890,  98866, "5871269a097ca8b7a4795db0e5d0a6cf", "0b25cdfbdf1b3a3c2edfec3a75921f69", "1b56bc25078aca2bed63d4cbbd1cf8cf", "d1209406e6e64fe95fb47e2c22b38e04"),
    ("H3K27ac_after_02",  4193, 52802040, 36872363, 104977, "e1df15e5668da5c69cac9f5684649fd2", "3541ce4aa09215cb4f4f49ab44389d19", "a083d26229e49f67d5b6a69c4066c431", "285a2d9d93b4a65596869be132766a43"),
    ("H3K27ac_after_03",  4218, 47567298, 36869953,  97074, "262aebc7566f7147cdacd69126f0d56f", "277b17800b2e81d02b1e7406652ed8d3", "d07154c86eec4d92fa1ddfb82f9ffa7d", "ecab19df61495d29b6066adcb5c570f4"),
    ("H3K4me3_before",    3861, 14082801, 14082801,  80174, "cd896f4349c6605aa6c423ffad1ad16d", "d06bc49eda1e998ed0c71192748e88af", "731827354ea674d5d939ec42bee05332", "d8f57de803ae909e2e7475f0a091941d"),
    ("H3K4me3_after_01",  4430, 33668850, 14080847,  66511, "21ed4c8d5716dca2990c9a4b902a547c", "8a0eab5fbaa6bb897905f2efb5a713a9", "6fc0276b61ea6e2736980fb751115037", "3075e3a7dcfecfcc80f6d05618ca127a"),
    ("H3K4me3_after_02",  4269, 21755080, 14083227,  60005, "506c366993530b7f00e01ca89c7cee3d", "1e4f15ae6f37c08a0806825a04264327", "908fc7219e50841f0908973a99f866fc", "749704309781d305fe54edbf112717bb"),
    ("H3K4me3_after_03",  3390, 17482139, 14082485,  70809, "86aacc75c9bfaf1cf4e7fc3edafe2b30", "bd0b8cd7e49ad1ac31c3e49b95d1aa41", "1cc8ebb690b3b901262cfb3f067d623b", "8e8b7b43a90e7174e44046d02b0023d8"),
    ("H3K27me3_before",   4079, 29541412, 18576322, 144647, "4e56cc2b1b823e9816a7983ca1b177b6", "dbdfa4b4f529e8b8ece4e8c0ec916add", "3cd6fd8634b5615ae301450c8a58bcee", "2ed29ce3ae5c36cd7e682e8a6a271273"),
    ("H3K27me3_after_01", 4183, 32566639, 18573779, 137962, "53175a64650ced296dc3d4bc05227df1", "654af9871407beb6d5066baf77729237", "8f6cb884e22b736ac105842cdadffd3a", "16705d584e5f6a18816859cc44085116"),
    ("H3K27me3_after_02", 3739, 20952751, 18573776, 151759, "b3b1e03cf0d2539d2fc11610471ecda6", "8fb180cd406bb4ece06f75cfb9899027", "7da66ccd6481593f61b41769f4263791", "d8cde5ab3be569b60a56db47522fce6b"),
    ("H3K27me3_after_03", 3895, 18574259, 18574259, 154937, "106f29d6efc80b73f15b955168207a99", "52f68e4d6ed0e24137db09399d5d867e", "12bf9dc40dafb7a7480468cf29054691", "fb7071e9a5870794ed87e766bcb8cd3d"),
]
PEAKS = [("H3K27ac", 118663, "8b538a0b16bf95e73e1cb1d8d442daac"),
         ("H3K4me3", 95358, "97c87c8a24fcc08103c6571314a1d928"),
         ("H3K27me3", 122746, "dc0b18fa12d39ad6606851aad61df48b")]
BLACKLIST_MD5 = "e719cc2be48de84a7861dea83fde9632"


def md5_tables():
    a = ["| Library | Spots in tissue | In-tissue fragments (02) | After subsampling (05) | broadPeak lines | md5 fragments (01) | md5 in-tissue barcodes | md5 broadPeak | md5 counts (05) |",
         "|---|---|---|---|---|---|---|---|---|"]
    for i, s, n, k, p, h1, hb, hp, hc in LIBS:
        a.append(f"| `{i}` | {s:,} | {n:,} | {k:,} | {p:,} | `{h1}` | `{hb}` | `{hp}` | `{hc}` |")
    b = ["| Peak set (04) | Peaks | md5 |", "|---|---|---|"]
    for m, n, h in PEAKS:
        b.append(f"| `peaks_{m}.bed` | {n:,} | `{h}` |")
    return ("\n".join(a) + "\n\nmd5 of `<library>.frags.q30bl.bed.gz` is of the bgzip file; the in-tissue fragment BEDs of "
            "step 02 and the subsampled BEDs of step 05 are given by line count.\n\n" + "\n".join(b)
            + f"\n\nENCODE mm10 blacklist v2 (`mm10-blacklist.v2.bed`, uncompressed): `{BLACKLIST_MD5}`.")


cells = []
def md(s): cells.append(dict(cell_type="markdown", metadata={},
                             source=s.strip("\n").replace("{REPO_COMMIT}", REPO_COMMIT).replace("{MD5_TABLES}", md5_tables())))
def code(s): cells.append(dict(cell_type="code", metadata={}, execution_count=None, outputs=[], source=s.strip("\n")))

md(r"""
# Supplementary Fig. 4e: per-peak signal with HCl clearing before or after gap filling

This notebook reproduces **panel e** of Supplementary Fig. 4, the three scatter plots in the bottom row. Panels a–d
are not part of it. It reads the files in `processed_data/space-tag/suppfig4/`, draws the panel and checks the numbers
printed on it. Nothing else is read.

The panel compares SPACE-Tag libraries in which the acid-clearing step (0.1 M HCl) was placed before gap filling with
libraries in which it was placed after gap filling. There is one plot per histone mark (H3K27ac, H3K4me3, H3K27me3).
Each point is one peak. The y-axis is the signal of the single library made with HCl before gap filling; the x-axis is
the mean signal of three libraries of the same mark made with HCl after gap filling. Signal is log2(CPM + 1) of the
fragments in the peak, after the four libraries of a mark were subsampled to the same number of in-tissue fragments.
The red line is y = x. The title gives the number of peaks plotted. The subtitle gives the range of Pearson r between
the HCl-before library and each of the three HCl-after libraries (three values per mark), computed on the same
log2(CPM + 1) values.

**Reference set (mean of 3).** For each mark, the three HCl-after libraries are those with the most in-tissue fragments
among the HCl-after libraries of that mark listed in `suppfig4_libraries.tsv`; the choice uses library depth only and
was made before any fragments were counted in peaks.

**Plotting.** The panel is drawn with ggplot2 in R (R kernel) with the plotting code of the published figure: point
size 0.1, alpha 0.15, colour grey20, rasterised at 300 dpi; y = x line in `#C0392B`, line width 0.3; fixed aspect
ratio; `theme_classic(base_size = 9)`, subtitle size 7. Axis labels, titles and subtitles are those of the published
panel. The layout, fonts and labels of the published figure were finished in Illustrator; this notebook reproduces the
data content of the panel, not the artwork.

**Input files**, all in `processed_data/space-tag/suppfig4/` (relative to this `suppfig4/` folder). These files are not
yet deposited; the download command will be added here with the accession. Libraries carry neutral IDs:
`<mark>_before` for the HCl-before library and `<mark>_after_01`, `_02`, ... for the HCl-after libraries in order of
decreasing in-tissue fragments.

| File | Content | Made by |
|---|---|---|
| `suppfig4_libraries.tsv` | the 25 candidate libraries (per mark one HCl-before and 6 to 10 HCl-after libraries): mark, library ID, HCl position (`before`, `after`), in-tissue fragments | in-tissue fragments from [`02_intissue_fragments.sh`](upstream/02_intissue_fragments.sh); written by [`06_export_inputs.py`](upstream/06_export_inputs.py) |
| `H3K27ac_peak_counts.tsv.gz`, `H3K4me3_peak_counts.tsv.gz`, `H3K27me3_peak_counts.tsv.gz` | one row per peak of the mark's peak set (chrom, start, end) and the fragment count of each of the four selected libraries after subsampling to equal depth; columns named by library ID, HCl-before library first | peak set from [`04_union_peaks.sh`](upstream/04_union_peaks.sh), library set from [`03_select_libraries.py`](upstream/03_select_libraries.py), counts from [`05_subsample_count.sh`](upstream/05_subsample_count.sh); written by [`06_export_inputs.py`](upstream/06_export_inputs.py) |
| `MANIFEST.md5` (this folder; paths relative to this folder) and `01_inputs.md5` (file names only) | md5 of every file above; `MANIFEST.md5` is checked in the first code cell | [`06_export_inputs.py`](upstream/06_export_inputs.py) |

**Software environment.** Save the text below as `environment.yml`, then run `micromamba create -f environment.yml`
(or `conda env create -f environment.yml`), register the R kernel once with
`micromamba run -n spacetag_suppfig4 R -e 'IRkernel::installspec(name = "ir", displayname = "R")'`, and open the
notebook with `micromamba run -n spacetag_suppfig4 jupyter lab`, or run it headless with
`micromamba run -n spacetag_suppfig4 jupyter nbconvert --to notebook --execute --inplace 01_suppfig_4.ipynb`.

```yaml
name: spacetag_suppfig4
channels:
  - conda-forge
dependencies:
  - r-base=4.4.3
  - r-data.table=1.17.8
  - r-ggplot2=4.0.2
  - r-ggrastr=1.0.2
  - r-patchwork=1.3.2
  - r-ragg=1.5.0
  - r-cairo=1.7_0
  - r-irkernel=1.3.2
  - r-irdisplay=1.1
  - python=3.11
  - nbconvert=7.17.2
  - jupyterlab
```

Paths are relative to the folder the notebook runs in (Jupyter starts the kernel in the notebook's folder). Outputs go
to `suppfig4_output/` in that folder. To read the inputs from elsewhere, edit `D` in the first code cell or set the
environment variable `SUPPFIG4_DATA`.
""")

md(r"""
## Upstream processing

The notebook does not run these steps. They rebuild its input files from the outputs of the SPACE-Tag processing
pipeline. The scripts are in [`upstream/`](upstream/), numbered in run order (this repository, commit `{REPO_COMMIT}`).
Each script states its inputs, outputs and software in its header; site-specific paths are arguments or
`<placeholders>`.

**Starting point.** For each library, three outputs of the spatial_multiome_processing pipeline (regular Visium
SPACE-Tag, single-end genomic read):

* `<pipeline_output>/<library>.sorted.dedup.bam`: reads aligned to the full mm10 genome with Bowtie2 2.5.4
  (`--very-sensitive-local`), processed with samtools 1.20, deduplicated, spot barcode in the `CB` tag;
* `<pipeline_output>/<library>/filtered_peak_bc_matrix/barcodes.tsv`: the in-tissue spot barcodes (tissue mask from
  the image alignment);
* `<pipeline_output>/<library>/macs2_callpeak/<library>_peaks.broadPeak`: MACS2 2.2.9.1 broad peaks, called by the
  pipeline with `macs2 callpeak --SPMR -B -q 0.05 --keep-dup all -g 1.87e9 -f BAM --slocal 5000 --llocal 50000 --broad
  --max-gap 1000 -t <library>.sorted.dedup.bam -n <library>`.

Other inputs: the ENCODE mm10 blacklist v2 (Amemiya et al. 2019,
<https://github.com/Boyle-Lab/Blacklist/raw/master/lists/mm10-blacklist.v2.bed.gz>, uncompressed) and the mm10 FASTA
index `mm10.fa.fai` (chromosome order and lengths for `bedtools intersect -sorted`).

| Step | Script | Command | Inputs → outputs |
|---|---|---|---|
| 01 | [`01_filter_fragments.sh`](upstream/01_filter_fragments.sh) | `bash upstream/01_filter_fragments.sh <pipeline_output>/<library>.sorted.dedup.bam mm10-blacklist.v2.bed <frag_dir>/<library>`, each of the 25 candidate libraries | deduplicated BAM → `<library>.frags.q30bl.bed.gz` (+ `.tbi`): one record per read with MAPQ ≥ 30 outside the blacklist (chrom, start, end, spot barcode, 1) |
| 02 | [`02_intissue_fragments.sh`](upstream/02_intissue_fragments.sh) | `bash upstream/02_intissue_fragments.sh <frag_dir>/<library>.frags.q30bl.bed.gz <pipeline_output>/<library>/filtered_peak_bc_matrix/barcodes.tsv <work>/frags/<library>.bed`, each candidate | fragments, in-tissue barcodes → `<library>.bed` (in-tissue fragments on chr1–19, X, Y); the printed count goes into `libraries.tsv` (library, mark, hcl, in_tissue_fragments) |
| 03 | [`03_select_libraries.py`](upstream/03_select_libraries.py) | `python3 upstream/03_select_libraries.py libraries.tsv selection.tsv` | `libraries.tsv` → `selection.tsv`: per mark the HCl-before library and the three deepest HCl-after libraries, depth target = smallest in-tissue depth of the four |
| 04 | [`04_union_peaks.sh`](upstream/04_union_peaks.sh) | per mark `bash upstream/04_union_peaks.sh mm10-blacklist.v2.bed <work>/peaks_<mark>.bed <four broadPeak files of the selected libraries>` | broadPeak files → `peaks_<mark>.bed` (union, merged, blacklist removed) |
| 05 | [`05_subsample_count.sh`](upstream/05_subsample_count.sh) | per selected library `bash upstream/05_subsample_count.sh <work>/frags/<library>.bed <in_tissue_fragments> <depth_target> <work>/peaks_<mark>.bed mm10.fa.fai <work>/counts/<mark>_peaks_<library>.txt` | in-tissue fragments, peak set → count per peak after random subsampling to the depth target (GNU awk `rand()`, seed 20261005) |
| 06 | [`06_export_inputs.py`](upstream/06_export_inputs.py) | `python3 upstream/06_export_inputs.py processed_data/space-tag/suppfig4 libraries.tsv selection.tsv <work> <work>/counts`, from this folder | `libraries.tsv`, `selection.tsv`, peak sets, counts → the four input files, `MANIFEST.md5`, `01_inputs.md5` |
| notebook | this file | `jupyter nbconvert --to notebook --execute --inplace 01_suppfig_4.ipynb` | `processed_data/space-tag/suppfig4/` → `suppfig4_output/` |

[`make_nb_suppfig4.py`](upstream/make_nb_suppfig4.py) writes this notebook from its cell sources.

**Software**

| Step | Software |
|---|---|
| pipeline | Bowtie2 2.5.4, samtools 1.20, MACS2 2.2.9.1 |
| 01 | Python 3.10.14, pysam 0.23.3, bedtools 2.31.1, htslib 1.20 (bgzip, tabix), GNU coreutils |
| 02 | GNU awk 5.1.0, gzip |
| 03 | Python 3, standard library only |
| 04 | bedtools 2.31.1, GNU awk 5.1.0, GNU coreutils |
| 05 | GNU awk 5.1.0 (the subsample depends on its random number generator), bedtools 2.31.1, Python 3 |
| 06 | Python 3, standard library only |
| notebook | R 4.4.3, data.table 1.17.8, ggplot2 4.0.2, ggrastr 1.0.2, patchwork 1.3.2, ragg 1.5.0, IRkernel 1.3.2, nbconvert 7.17.2 |

**md5 of intermediates** (the twelve selected libraries).

{MD5_TABLES}

The raw SPACE-Tag data are deposited at [GEO accession].
""")

code(r"""
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

# Working directory = this suppfig4/ folder; change it if you run the notebook elsewhere
# setwd("/path/to/SPACE-Tag-reproducibility/suppfig/suppfig4")
# Data: once deposited, download with: <Zenodo/GEO command>
#   (unpack so that the four input files are in processed_data/space-tag/suppfig4/)
D <- Sys.getenv("SUPPFIG4_DATA", "processed_data/space-tag/suppfig4")     # input folder, set only here
FIG <- "suppfig4_output"; dir.create(FIG, showWarnings = FALSE)           # outputs next to the notebook

# every input must be listed in, and match, MANIFEST.md5 next to this notebook
INPUTS <- c("suppfig4_libraries.tsv", "H3K27ac_peak_counts.tsv.gz", "H3K4me3_peak_counts.tsv.gz", "H3K27me3_peak_counts.tsv.gz")
man <- do.call(rbind, strsplit(Filter(nzchar, readLines("MANIFEST.md5")), "\\s+"))
listed <- setNames(man[, 1], basename(man[, 2]))
missing <- setdiff(INPUTS, names(listed))
if (length(missing)) stop("not in MANIFEST.md5: ", paste(missing, collapse = ", "))
got <- tools::md5sum(file.path(D, names(listed)))
bad <- names(listed)[unname(got) != unname(listed)]
if (length(bad)) stop("md5 differs from MANIFEST.md5: ", paste(bad, collapse = ", "))
cat(sprintf("all %d inputs in %s match MANIFEST.md5\n", length(listed), D))
""")

code(r"""
# versions used for this run
cat(R.version.string, "\n")
for (p in c("data.table", "ggplot2", "ggrastr", "patchwork", "ragg", "IRkernel"))
  cat(sprintf("%-11s %s\n", p, as.character(packageVersion(p))))
""")

md(r"""
## Libraries and reference set

For each mark: the HCl-before library and the three HCl-after libraries with the most in-tissue fragments.
""")

code(r"""
MARKS <- c("H3K27ac", "H3K4me3", "H3K27me3")          # left to right in the panel
lib <- fread(file.path(D, "suppfig4_libraries.tsv"))
SEL <- lapply(setNames(MARKS, MARKS), function(m) {
  g <- lib[mark == m]
  list(before = g[hcl == "before", library],
       after = g[hcl == "after"][order(-in_tissue_fragments)][1:3, library])
})
lib[, selected := library %in% unlist(SEL)]
print(lib, nrows = 100)
""")

md(r"""
## Per-peak signal

For each mark: CPM = count / (sum of the library's counts over all peaks of the mark's peak set) × 10^6. Peaks with at
least 20 fragments summed over the four libraries are kept, and signal is log2(CPM + 1). x = mean of the three
HCl-after log2(CPM + 1) values; y = the HCl-before value. Points use these values rounded to 4 decimals, as stored for
the published plot; r is computed on the unrounded values.
""")

code(r"""
DAT <- lapply(setNames(MARKS, MARKS), function(m) {
  cnt <- fread(file.path(D, sprintf("%s_peak_counts.tsv.gz", m)))
  b <- SEL[[m]]$before; a <- SEL[[m]]$after
  stopifnot(setequal(c(b, a), names(cnt)[-(1:3)]))
  cm <- as.matrix(cnt[, c(b, a), with = FALSE])
  keep <- rowSums(cm) >= 20
  lg <- log2(sweep(cm, 2, colSums(cm), "/") * 1e6 + 1)[keep, ]
  lr <- round(lg, 4)
  list(d = data.frame(after = rowMeans(lr[, a]), before = lr[, b]),
       r = sapply(a, function(x) cor(lg[, b], lg[, x])), n_set = nrow(cnt), depth = colSums(cm))
})
for (m in MARKS)
  cat(sprintf("%-8s peak set %s, plotted %s; r vs %s\n", m, format(DAT[[m]]$n_set, big.mark = ","),
              format(nrow(DAT[[m]]$d), big.mark = ","), paste(sprintf("%s %.4f", names(DAT[[m]]$r), DAT[[m]]$r), collapse = ", ")))
""")

md(r"""
## Panel e

Written to `suppfig4_output/suppfig4_panel_e.png` (300 dpi) and `.pdf` (point layers rasterised), 200 × 75 mm.
""")

code(r"""
COL_B <- "#C0392B"
th <- theme_classic(base_size = 9) + theme(legend.key.size = unit(3, "mm"), plot.subtitle = element_text(size = 7))
sc <- lapply(MARKS, function(m) {
  d <- DAT[[m]]$d; rr <- range(DAT[[m]]$r)
  ggplot(d, aes(after, before)) +
    ggrastr::rasterise(geom_point(size = 0.1, alpha = 0.15, colour = "grey20"), dpi = 300) +
    geom_abline(slope = 1, intercept = 0, colour = COL_B, linewidth = 0.3) + coord_fixed() +
    labs(x = "After gap filling, mean of 3", y = "Before gap filling, single library",
         title = sprintf("%s, %s peaks", m, format(nrow(d), big.mark = ",")),
         subtitle = sprintf("log2(CPM + 1); r = %.3f to %.3f", rr[1], rr[2])) + th
})
p <- sc[[1]] | sc[[2]] | sc[[3]]
ggsave(file.path(FIG, "suppfig4_panel_e.png"), p, width = 200, height = 75, units = "mm", dpi = 300,
       device = ragg::agg_png, bg = "white")
ggsave(file.path(FIG, "suppfig4_panel_e.pdf"), p, width = 200, height = 75, units = "mm", device = cairo_pdf)
IRdisplay::display_png(file = file.path(FIG, "suppfig4_panel_e.png"))
""")

md("## Checks: the numbers on the panel")

code(r"""
EXPECTED <- list(H3K27ac  = list(n = "99,910", r = "0.968 to 0.970"),
                 H3K4me3  = list(n = "64,675", r = "0.966 to 0.967"),
                 H3K27me3 = list(n = "93,334", r = "0.974 to 0.978"))
chk <- rbindlist(lapply(MARKS, function(m) {
  rr <- range(DAT[[m]]$r)
  data.table(check = c(sprintf("%s peaks (title)", m), sprintf("%s r range (subtitle)", m)),
             got = c(format(nrow(DAT[[m]]$d), big.mark = ","), sprintf("%.3f to %.3f", rr[1], rr[2])),
             expected = c(EXPECTED[[m]]$n, EXPECTED[[m]]$r))
}))
chk[, status := ifelse(got == expected, "OK", "FAIL")]
print(chk[, .(status, check, got, expected)], row.names = FALSE)
stopifnot("a number differs from the published panel" = all(chk$status == "OK"))
""")

nb = dict(cells=cells, metadata=dict(kernelspec=dict(display_name="R", language="R", name="ir"),
          language_info=dict(name="R")), nbformat=4, nbformat_minor=5)
for i, c in enumerate(nb["cells"]): c["id"] = f"c{i:02d}"
with open(OUT, "w") as fh:
    json.dump(nb, fh, indent=1, ensure_ascii=False)
