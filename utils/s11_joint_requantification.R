# Supplementary Fig. 11: shared H3K27ac peak space for the joint SPACE-Tag + DBiT-seq STAMP model.
# Requantifies four SPACE-Tag sections and the DBiT-seq section (GSM6704979) on the union of the
# SPACE-Tag peak sets and writes 10x-style matrices to processed_data/fig_s11/upstream/<sample>/outs/.
# Run from suppfig/ in the sc_analysis environment (R kernel).

library(Signac)
library(Seurat)
library(GenomicRanges)
library(dplyr)
library(tibble)
library(tidyr)
library(jsonlite)
library(DropletUtils)
library(Matrix)

sample_names <- c('250521-visi-1', '250521-visi-2', '250820-visi-2', '250820-visi-3')
data_dir <- '/gpfs/commons/groups/vickovic_lab/rhe/projects/005/analysis/data/p28_brain_h3k27ac_reprocessed'
visium_coords <- '/gpfs/commons/groups/vickovic_lab/rhe/projects/005/analysis/visium-v1_coordinates.txt'
dbit_frags_file <- '/gpfs/commons/groups/vickovic_lab/rhe/projects/005/validation/compare_to_spatial/data/joint_analysis/GSM6704979_MouseBrain_20um_100barcodes_H3K27ac_fragments.tsv.gz'
dbit_positions <- '/gpfs/commons/groups/vickovic_lab/rhe/projects/005/validation/compare_to_spatial/data/joint_analysis/tissue_positions_list.csv'
outdir <- 'processed_data/fig_s11/upstream'

# Union of the SPACE-Tag peak sets
peaks_list <- c()
for (sample in sample_names) {
  peaks <- read.table(paste0(data_dir, '/', sample, '/filtered_peak_bc_matrix/peaks.bed'), sep = '\t')
  colnames(peaks) <- c('chr', 'start', 'end')
  peaks <- makeGRangesFromDataFrame(peaks)
  peaks_list <- c(peaks_list, peaks)
}
combined_peaks <- reduce(x = do.call('c', peaks_list))

# SPACE-Tag sections counted on the union peak set
objs <- list()
for (sample in sample_names) {
  frag_file <- paste0(data_dir, '/', sample, '/', sample, '_frags.sorted.bed.gz')
  barcodes <- readLines(paste0(data_dir, '/', sample, '/filtered_peak_bc_matrix/barcodes.tsv'))
  frags <- CreateFragmentObject(frag_file, cells = barcodes)
  counts <- FeatureMatrix(frags, combined_peaks, barcodes)

  assay <- CreateChromatinAssay(counts, fragments = frags)
  cutntag <- CreateSeuratObject(assay, assay = 'cutntag_spatial')

  total_fragments <- CountFragments(frag_file)
  total_fragments <- column_to_rownames(total_fragments, 'CB')
  cutntag@meta.data[['total_fragments']] <- total_fragments[WhichCells(cutntag), 'frequency_count']

  print(paste0('Dataset ', sample, ' has ', sum(counts), ' fragments in peaks and ',
               sum(cutntag@meta.data[['total_fragments']]), ' fragments in total.'))

  cutntag@meta.data[['batch']] <- sample
  objs[[sample]] <- cutntag
}

# DBiT-seq section counted on the same peak set, restricted to in-tissue pixels
frags <- CreateFragmentObject(dbit_frags_file)
counts <- FeatureMatrix(frags, combined_peaks)

assay <- CreateChromatinAssay(counts, fragments = frags)
cutntag <- CreateSeuratObject(assay, assay = 'cutntag_spatial')

total_fragments <- CountFragments(dbit_frags_file)
total_fragments <- column_to_rownames(total_fragments, 'CB')
cutntag@meta.data[['total_fragments']] <- total_fragments[WhichCells(cutntag), 'frequency_count']

print(paste0('Dataset has ', sum(counts), ' fragments in peaks and ',
             sum(cutntag@meta.data[['total_fragments']]), ' fragments in total.'))

coords <- read.table(dbit_positions, sep = ',', header = FALSE, row.names = 1)
colnames(coords) <- c('in_tissue', 'col', 'row', 'imgecol', 'imagerow')
rownames(coords) <- paste(rownames(coords), '-1', sep = '')
coords_keep <- coords[coords$in_tissue == 1, ]

cutntag@meta.data[['batch']] <- 'DBiT'
objs[['DBiT']] <- cutntag[, WhichCells(cutntag) %in% rownames(coords_keep)]

# 10x-style outputs
write_outs <- function(out_obj, sample) {
  dir.create(file.path(outdir, sample, 'outs', 'spatial'), recursive = TRUE, showWarnings = FALSE)
  write10xCounts(paste0(outdir, '/', sample, '/outs/', sample, '.h5'), out_obj, barcodes = colnames(out_obj),
                 gene.id = rownames(out_obj), gene.symbol = rownames(out_obj), type = 'HDF5')
  write10xCounts(paste0(outdir, '/', sample, '/outs/filtered_feature_bc_matrix'), out_obj, barcodes = colnames(out_obj),
                 gene.id = rownames(out_obj), gene.symbol = rownames(out_obj), type = 'sparse')
}

for (sample in sample_names) {
  out_obj <- GetAssayData(objs[[sample]], assay = 'cutntag_spatial', slot = 'counts')
  write_outs(out_obj, sample)

  # Spot positions in spaceranger format (barcode, in_tissue, array_row, array_col, pxl_row, pxl_col)
  fiducial <- fromJSON(txt = paste0(data_dir, '/', sample, '/', sample, '.json'))
  coord_df <- read.table(visium_coords, sep = '\t', row.names = 1)
  colnames(coord_df) <- c('col', 'row')
  coord_df[['barcode']] <- rownames(coord_df)
  merged_res <- dplyr::left_join(coord_df, fiducial$oligo, by = c('col', 'row'))

  out_df <- data.frame(barcode = merged_res$barcode, in_tissue = as.numeric(replace_na(merged_res$tissue, FALSE)),
                       array_row = merged_res$row, array_col = merged_res$col,
                       pxl_row_in_fullres = round(merged_res$imageY), pxl_col_in_fullres = round(merged_res$imageX))
  write.table(out_df, paste0(outdir, '/', sample, '/outs/spatial/tissue_positions_list.csv'),
              sep = ',', quote = FALSE, row.names = FALSE, col.names = FALSE)
}

# DBiT: the .h5 keeps the -1 barcode suffix; the sparse matrix drops it to match the pixel position table
out_obj <- GetAssayData(objs[['DBiT']], assay = 'cutntag_spatial', slot = 'counts')
dir.create(file.path(outdir, 'DBiT', 'outs', 'spatial'), recursive = TRUE, showWarnings = FALSE)
write10xCounts(paste0(outdir, '/DBiT/outs/DBiT.h5'), out_obj, barcodes = colnames(out_obj),
               gene.id = rownames(out_obj), gene.symbol = rownames(out_obj), type = 'HDF5')
colnames(out_obj) <- sub('-1$', '', colnames(out_obj))
write10xCounts(paste0(outdir, '/DBiT/outs/filtered_feature_bc_matrix'), out_obj, barcodes = colnames(out_obj),
               gene.id = rownames(out_obj), gene.symbol = rownames(out_obj), type = 'sparse')
file.copy(dbit_positions, file.path(outdir, 'DBiT', 'outs', 'spatial', 'tissue_positions_list.csv'), overwrite = TRUE)

sessionInfo()
