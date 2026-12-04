#!/usr/bin/env Rscript
# Step 02a: per section, the spot barcodes assigned to the cortical STAMP topics (barcode lists read by step 02).
# Rule: for each spot, remove the topics in NULL_TOPICS from the STAMP topic proportions, take the topic with the
#   highest remaining proportion (the first one on ties) and keep the spot if that topic is in TOPICS. Only spots
#   present in the Seurat object are written, in object order, as "<section>_<spot barcode>".
# Inputs: merged Seurat object of the mark with a 'batch' column (section name); per section, the STAMP topic
#   proportions <topic dir>/<section>_topic_props_10topics.csv (first column = spot barcode).
# Output: <out dir>/<section>_topic_<topics>_barcodes.txt for every section in the object.
# Software: R, Seurat.
# Usage: Rscript 02a_export_topic_barcodes.R <object.rds> <topic dir> <NULL_TOPICS> <TOPICS> <out dir>
#   Supplementary Fig. 7: H3K27me3 NULL_TOPICS = Topic2,Topic8, TOPICS = 7
#                         H3K27ac  NULL_TOPICS = Topic2,Topic7,Topic8, TOPICS = 3,5,6
suppressMessages(library(Seurat))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop("usage: 02a_export_topic_barcodes.R <object.rds> <topic dir> <NULL_TOPICS> <TOPICS> <out dir>")
obj_rds <- args[1]; topic_dir <- args[2]; out_dir <- args[5]
null_topics <- strsplit(args[3], ",")[[1]]
target_topic_numbers <- as.integer(strsplit(args[4], ",")[[1]])
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cutntag <- readRDS(obj_rds)

# STAMP topic proportions of every section, rows named <section>_<spot barcode>
samples <- unique(cutntag@meta.data$batch)
topic_props <- data.frame()
for (sample in samples) {
  f <- file.path(topic_dir, paste0(sample, "_topic_props_10topics.csv"))
  sample_props <- read.table(f, sep = ",", header = TRUE, row.names = 1)
  rownames(sample_props) <- paste0(sample, "_", rownames(sample_props))
  topic_props <- rbind(topic_props, sample_props)
}
topic_props[["sample_id"]] <- NULL
topic_props[["replicate"]] <- NULL
topic_props[null_topics] <- NULL

# Top topic per spot (argmax; first topic on ties); AddMetaData matches spots by name
topic_props$max_topic <- colnames(topic_props)[max.col(topic_props, ties.method = "first")]
cutntag <- AddMetaData(object = cutntag, metadata = topic_props)

target_topic_strings <- paste0("Topic", target_topic_numbers)
target_topics_label <- paste(target_topic_numbers, collapse = "_")
for (sample_name in samples) {
  topic_sample_barcodes <- rownames(cutntag@meta.data[
    cutntag@meta.data$max_topic %in% target_topic_strings &
    cutntag@meta.data$batch == sample_name, ])
  output_file <- file.path(out_dir, paste0(sample_name, "_topic_", target_topics_label, "_barcodes.txt"))
  writeLines(topic_sample_barcodes, output_file)
  message(sample_name, ": ", length(topic_sample_barcodes), " barcodes -> ", output_file)
}
