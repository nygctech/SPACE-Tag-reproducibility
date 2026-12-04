# Super-enhancer candidate peak selection on the merged P28 H3K27ac SPACE-Tag object
# (high-signal peaks overlapping brain super-enhancers from SEdb).
# Usage: Rscript s12_se_peak_selection.R <h3k27ac_rds> <superenhancer_bed> <blacklist_bed> <out_dir>

suppressPackageStartupMessages({
  library(Signac)
  library(Seurat)
  library(GenomicRanges)
})

args <- commandArgs(trailingOnly = TRUE)
h3k27ac_rds <- args[1]
se_bed <- args[2]
blacklist_bed <- args[3]
out_dir <- args[4]

# Brain super-enhancers
seadb_superenhancers <- read.table(se_bed, sep = '\t', header = FALSE)
seadb_superenhancers <- seadb_superenhancers[, c('V1', 'V2', 'V3', 'V4', 'V5', 'V6', 'V7', 'V16', 'V17', 'V18', 'V20')]
colnames(seadb_superenhancers) <- c('SEID', 'chr', 'start', 'end', 'name', 'length', 'celltype', 'gene', 'enhancer_type', 'evidence', 'gene_type')
brain_annotations <- c('Cerebellum', 'Cortex', 'forebrain', 'hidbrain', 'midbrain', 'WholeBrain')
seadb_superenhancers <- seadb_superenhancers[seadb_superenhancers$celltype %in% brain_annotations, ]
print(dim(seadb_superenhancers))

cutntag <- readRDS(h3k27ac_rds)

# Depth-scaled peak signal
norm_factor <- cutntag@meta.data$nCount_cutntag_spatial / median(cutntag@meta.data$nCount_cutntag_spatial)
peak_signal <- sort(rowSums(GetAssayData(cutntag, assay = 'cutntag_spatial', slot = 'counts') * t(replicate(nrow(cutntag), norm_factor))))

# Blacklist filter
makeGRangesFromDataFrame(read.table(blacklist_bed, header = FALSE, sep = '\t', col.names = c('chr', 'start', 'end', 'annotation'))) -> blacklist
bl_idx <- names(peak_signal)[length(unique(queryHits(findOverlaps(StringToGRanges(names(peak_signal)), blacklist))))]
peak_signal <- peak_signal[!names(peak_signal) %in% bl_idx]

# Overlap with SEdb
overlaps <- findOverlaps(StringToGRanges(names(peak_signal)), makeGRangesFromDataFrame(seadb_superenhancers[, c('chr', 'start', 'end')]))
in_seadb <- rep(FALSE, length(peak_signal))
in_seadb[queryHits(overlaps)] <- TRUE
plot_df <- data.frame(index = 1:length(peak_signal), signal = peak_signal, in_seadb = in_seadb)
plot_df <- plot_df[plot_df$signal < 50000, ]

# Top decile of peak signal, restricted to SEdb overlaps
threshold <- round(0.9 * length(peak_signal))
print(threshold)
peaks_use <- names(peak_signal)[plot_df$index >= threshold]
filtered_overlaps <- findOverlaps(StringToGRanges(peaks_use), makeGRangesFromDataFrame(seadb_superenhancers[, c('chr', 'start', 'end')]))
peaks_use <- peaks_use[unique(queryHits(filtered_overlaps))]

peak_mat <- GetAssayData(cutntag, 'cutntag_spatial', slot = 'counts')[peaks_use, ]
print(dim(peak_mat))
write.table(peak_mat, file = file.path(out_dir, 'all_samples_superenhancer_featuremat.txt'), sep = '\t', quote = FALSE)
write.table(cutntag@images$image@coordinates, file = file.path(out_dir, 'all_samples_spot_coordinates.txt'), sep = '\t', quote = FALSE)
