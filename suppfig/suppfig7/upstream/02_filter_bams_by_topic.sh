#!/bin/bash
# Purpose: keep the reads of spots assigned to the cortical STAMP topics (CB tag in the topic barcode list),
#   per section, then merge the sections. Inputs: deduplicated BAM of each section (spatial_multiome_processing
#   output, listed in the sample sheet), topic barcode lists. Outputs: <section>_filtered.bam,
#   combined_topic_<topics>_merged.bam (+ .bai). Software: samtools (1.21 for Supplementary Fig. 7).
# Usage: sbatch 02_filter_bams_by_topic.sh H3K27ac|H3K27me3 <sample_sheet.tsv> <barcode_dir> <out_root>
#   One script for both marks; the sections and their BAMs come from the sample sheet.
#SBATCH --job-name=filter_topic_bams
#SBATCH --mem=100G
#SBATCH --cpus-per-task=8

# =========================================================================
# 1. SETUP AND PATH DEFINITION
# =========================================================================
module load samtools/1.21

MARK=$1              # H3K27ac or H3K27me3: selects the STAMP topics below
SAMPLE_SHEET=$2      # TSV, one line per section: <section name><TAB><deduplicated BAM> (02_sample_sheet_template.tsv)
BARCODE_ROOT_DIR=$3  # folder with <section name>_topic_<topics>_barcodes.txt: spot barcodes of the cortical STAMP topics
OUT_ROOT=$4          # output folder; BAMs are written to ${OUT_ROOT}/filtered_bams_topic_<topics>
case "$MARK" in
  H3K27ac)  TARGET_TOPICS="3_5_6" ;;   # Supplementary Fig. 7: 4 sections
  H3K27me3) TARGET_TOPICS="7" ;;       # Supplementary Fig. 7: 5 sections
  *) echo "usage: sbatch 02_filter_bams_by_topic.sh H3K27ac|H3K27me3 <sample_sheet.tsv> <barcode_dir> <out_root>" >&2; exit 1 ;;
esac
if [ ! -s "$SAMPLE_SHEET" ] || [ ! -d "$BARCODE_ROOT_DIR" ] || [ -z "$OUT_ROOT" ]; then
    echo "usage: sbatch 02_filter_bams_by_topic.sh H3K27ac|H3K27me3 <sample_sheet.tsv> <barcode_dir> <out_root>" >&2; exit 1
fi
SAMPLES=()
declare -A BAM_PATHS
while IFS=$'\t' read -r section bam; do
    case "$section" in ""|\#*) continue ;; esac
    SAMPLES+=("$section"); BAM_PATHS["$section"]="$bam"
done < "$SAMPLE_SHEET"

OUTPUT_DIR="${OUT_ROOT}/filtered_bams_topic_${TARGET_TOPICS}"
mkdir -p ${OUTPUT_DIR}

FINAL_BAM_FILES=()

# =========================================================================
# 2. INDIVIDUAL BAM FILTERING LOOP (SIMPLIFIED PIPE)
# =========================================================================

echo "Starting individual BAM filtering for topics ${TARGET_TOPICS}..."

for SAMPLE_NAME in "${SAMPLES[@]}"; do
    INPUT_BAM="${BAM_PATHS[${SAMPLE_NAME}]}"
    FULL_BARCODE_LIST="${BARCODE_ROOT_DIR}/${SAMPLE_NAME}_topic_${TARGET_TOPICS}_barcodes.txt"
    OUTPUT_BAM_UNSORTED="${OUTPUT_DIR}/${SAMPLE_NAME}_filtered.unsorted.bam"
    FINAL_BAM="${OUTPUT_DIR}/${SAMPLE_NAME}_filtered.bam"
    TEMP_CLEAN_BARCODES="${OUTPUT_DIR}/${SAMPLE_NAME}_clean_barcodes.txt"

    echo "--- Processing ${SAMPLE_NAME} (Input: ${INPUT_BAM}) ---"
    
    # 2.1. Sanity Check for Input BAM and Barcode List
    if [ ! -f "${INPUT_BAM}" ]; then
        echo "ERROR: Input BAM not found at ${INPUT_BAM}. Skipping ${SAMPLE_NAME}."
        continue
    fi
    if [ ! -s "${FULL_BARCODE_LIST}" ]; then
        echo "WARNING: Barcode list is empty or missing at ${FULL_BARCODE_LIST}. Skipping core filtering."
        continue 
    fi

    # 2.2. Pre-process the Barcode List to remove the sample prefix
    # Use single quotes for sed expression for robustness
    sed -e "s/^${SAMPLE_NAME}_//" ${FULL_BARCODE_LIST} > ${TEMP_CLEAN_BARCODES}

    if [ ! -s "${TEMP_CLEAN_BARCODES}" ]; then
        echo "ERROR: Cleaned barcode list is empty. Skipping filtering for ${SAMPLE_NAME}."
        rm -f ${TEMP_CLEAN_BARCODES}
        continue
    fi

    # 2.3. Filtering Command: Stream BAM -> Convert to SAM -> Filter with AWK -> Convert back to BAM
    # The AWK script now uses the clean barcode file as a normal file argument.
    
    echo "Filtering reads by CB tag using ${TEMP_CLEAN_BARCODES}..."
    samtools view -h ${INPUT_BAM} | \
    awk -F '\t' -v BARCODE_FILE="${TEMP_CLEAN_BARCODES}" '
        BEGIN {
            while (getline < BARCODE_FILE) {
                # Store the barcode sequences prefixed with CB:Z:
                # The trailing space in the input file may cause issues, trim it.
                gsub(/[[:space:]]+$/, "", $0); 
                BARCODES["CB:Z:" $0] = 1;
            }
        }
        # Print the header lines immediately
        /^@/ {
            print $0;
            next;
        }
        # Process data lines. Search all optional fields for a match.
        {
            for (i = 12; i <= NF; i++) {
                if ($i in BARCODES) {
                    print $0;
                    break;
                }
            }
        }
    ' | \
    samtools view -@ 8 -b -o ${OUTPUT_BAM_UNSORTED} -

    # Clean up the temporary clean barcode list
    rm ${TEMP_CLEAN_BARCODES} 

    # Check for success (return code 0)
    if [ $? -ne 0 ]; then
        echo "ERROR: Filtering pipe failed for ${SAMPLE_NAME}. Skipping sort/index."
        rm -f ${OUTPUT_BAM_UNSORTED} 
        continue
    fi
    
    # 2.4. Sort and Index the final filtered BAM
    samtools sort -@ 8 -o ${FINAL_BAM} ${OUTPUT_BAM_UNSORTED}
    samtools index ${FINAL_BAM}
    
    rm ${OUTPUT_BAM_UNSORTED} 
    
    FINAL_BAM_FILES+=("${FINAL_BAM}")

    echo "Successfully created: ${FINAL_BAM}"

done

# =========================================================================
# 3. MERGE ALL FILTERED BAM FILES (UNCHANGED)
# =========================================================================

echo "Starting merge of individual filtered BAM files..."

MASTER_BAM="${OUTPUT_DIR}/combined_topic_${TARGET_TOPICS}_merged.bam"

if [ ${#FINAL_BAM_FILES[@]} -eq 0 ]; then
    echo "ERROR: No valid individual BAM files were created. Skipping merge."
else
    samtools merge -@ 8 ${MASTER_BAM} "${FINAL_BAM_FILES[@]}"
    samtools sort -@ 8 -o ${MASTER_BAM} ${MASTER_BAM}
    samtools index ${MASTER_BAM}
    echo "MASTER BAM created, sorted, and indexed: ${MASTER_BAM}"
fi

echo "---"
echo "PROCESS COMPLETE. Check ${OUTPUT_DIR}/ for results."