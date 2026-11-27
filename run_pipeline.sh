#!/bin/bash
# Usage: bash run_pipeline.sh <CHROMOSOME>
# Example:
#   export DX_PROJECT="project-YourProjectId"
#   export DX_VEP_DATA_PATH="/path/to/vep_data_files"
#   export DX_VARIANTS_PATH="/path/to/variants"
#   export DX_UPLOAD_PATH="/path/to/vep_annotations_output"
#   bash run_pipeline.sh 21

# --- 1. Validation & Configuration ---
if [ -z "$1" ]; then
    echo "ERROR: Please provide a chromosome number."
    echo "Usage: bash run_pipeline.sh <CHROMOSOME>"
    exit 1
fi

CHROM=$1
PROJECT="${DX_UPLOAD_PROJECT:-${DX_PROJECT:-project-XXXXXXXXXXXXXXXXXXXXXXXX}}"
UPLOAD_PATH="${DX_UPLOAD_PATH:-/path/to/vep_annotations_output}"
VEP_DATA_DIR="${VEP_DATA_DIR:-/home/dnanexus/vep_data}"
TIMESTAMP=$(date +"%Y%m%d_%H%M%S")
LOG_FILE="pipeline_chr${CHROM}_${TIMESTAMP}.log"

if [[ "$PROJECT" == "project-XXXXXXXXXXXXXXXXXXXXXXXX" || -z "$PROJECT" ]]; then
    echo "ERROR: Please set DX_PROJECT (or DX_UPLOAD_PROJECT) to your DNAnexus project ID."
    echo "Example: export DX_PROJECT=project-YourProjectId"
    exit 1
fi

# --- Start Logging ---
echo "Logging to: $LOG_FILE"
exec > >(tee -a "${LOG_FILE}") 2>&1

# Ensure scripts are executable
chmod +x setup_instance.sh vep_annotation_and_post_processing.sh vep_to_regenie_mask_creator.sh

echo "=========================================================="
echo " STARTING PIPELINE FOR CHROMOSOME: $CHROM"
echo "=========================================================="

# --- 2. Run Setup ---
echo ">>> [Step 1/5] Running Instance Setup..."
./setup_instance.sh "$CHROM"

# --- 3. Run VEP Annotation ---
echo ">>> [Step 2/5] Running VEP Annotation & Post-Processing..."
./vep_annotation_and_post_processing.sh "$CHROM"

# --- 4. Upload VEP Output ---
echo ">>> [Step 3/5] Uploading VEP Output..."
VEP_OUTPUT="${VEP_DATA_DIR}/chr${CHROM}_processed.vep.gz"

if [ -f "$VEP_OUTPUT" ]; then
    echo "    Uploading: $(basename "$VEP_OUTPUT")"
    dx upload "$VEP_OUTPUT" --path "${PROJECT}:${UPLOAD_PATH}/" --parents
else
    echo "ERROR: VEP output file not found at $VEP_OUTPUT"
    exit 1
fi

# --- 5. Run Mask Creator ---
echo ">>> [Step 4/5] Running Mask Creator..."
./vep_to_regenie_mask_creator.sh "$CHROM"

# --- RENAME STEP ---
# Rename Regenie setlist: chr<CHROM>_FINAL_Regenie.setlist.gz -> set_list_chr<CHROM>.txt.gz
COMBINED_DIR="${VEP_DATA_DIR}/wgs_masks/combined_masks"
OLD_SETLIST="${COMBINED_DIR}/chr${CHROM}_FINAL_Regenie.setlist.gz"
NEW_SETLIST="${COMBINED_DIR}/set_list_chr${CHROM}.txt.gz"

if [ -f "$OLD_SETLIST" ]; then
    echo "    Renaming setlist to: $(basename "$NEW_SETLIST")"
    mv "$OLD_SETLIST" "$NEW_SETLIST"
fi

# --- 5b. Run Split Logic ---
echo ">>> [Step 4b/5] Splitting Masks and Annotations..."

PYTHON_PREFIX="${COMBINED_DIR}/chr${CHROM}_PROCESSED"
MASKS_FILE="${PYTHON_PREFIX}_masks.txt"
ANNOTATIONS_FILE="${PYTHON_PREFIX}_final_annotations.txt"

# 1. Unzip the inputs (vep_to_regenie_mask_creator.sh gzipped them at the end)
if [ -f "${MASKS_FILE}.gz" ]; then gzip -d -f "${MASKS_FILE}.gz"; fi
if [ -f "${ANNOTATIONS_FILE}.gz" ]; then gzip -d -f "${ANNOTATIONS_FILE}.gz"; fi

if [ ! -f "$MASKS_FILE" ] || [ ! -f "$ANNOTATIONS_FILE" ]; then
    echo "ERROR: Mask or Annotation files missing after unzipping. Cannot split."
    exit 1
fi

# 2. Split Masks into Functional Categories
# ----------------------------------------
echo "    Running split_masks logic..."
# masks_1 (Regulatory/PhastCons/Constrained + specific RNA exception + mature_miRNA_coding)
grep -E 'regulatory|non_coding|phastcon|constrained' "$MASKS_FILE" | \
    awk '$1!="rna_regulatory_jarvis_over_0.99_gerp_over_2" {print}' > "${COMBINED_DIR}/masks_1_chr_${CHROM}"

awk '$1=="mature_miRNA_coding" {print}' "$MASKS_FILE" >> "${COMBINED_DIR}/masks_1_chr_${CHROM}"

# masks_2 (Remainder excluding UTR/Upstream)
grep -v -E 'regulatory|non_coding|phastcon|constrained' "$MASKS_FILE" | \
    grep -vE 'UTR|upstream' | \
    awk '$1!="mature_miRNA_coding" {print}' > "${COMBINED_DIR}/masks_2_chr_${CHROM}"

# masks_3 (UTR/Upstream)
grep -v -E 'regulatory|non_coding|phastcon|constrained' "$MASKS_FILE" | \
    grep -E 'UTR|upstream' > "${COMBINED_DIR}/masks_3_chr_${CHROM}"

# 3. Split Annotations by Mask Category
# ----------------------------------------
echo "    Running split_annotations logic..."

for j in 1 2 3; do
    MASK_SPLIT_FILE="${COMBINED_DIR}/masks_${j}_chr_${CHROM}"
    TEMP_LIST="${COMBINED_DIR}/temp_mask_${j}_${CHROM}"

    # Extract annotations from the mask file (col 2), split commas, sort unique
    cut -f2 "$MASK_SPLIT_FILE" | sed 's/\,/\n/g' | sort -k1 | uniq > "$TEMP_LIST"

    # Define output filename based on loop index
    if [ "$j" == "1" ]; then OUT_NAME="annotations_regulatory_chr${CHROM}"; fi
    if [ "$j" == "2" ]; then OUT_NAME="annotations_coding_proximal_chr${CHROM}"; fi
    if [ "$j" == "3" ]; then OUT_NAME="annotations_utr_chr${CHROM}"; fi

    # Filter the main annotation file ($3 matches the annotation list)
    awk 'NR == FNR {a[$1]; next} ($3 in a) {print}' "$TEMP_LIST" "$ANNOTATIONS_FILE" > "${COMBINED_DIR}/${OUT_NAME}"

    # Remove temp list
    rm "$TEMP_LIST"
done

# 4. Re-Compress Everything
# ----------------------------------------
echo "    Gzipping split outputs..."
gzip -f "${COMBINED_DIR}/masks_1_chr_${CHROM}"
gzip -f "${COMBINED_DIR}/masks_2_chr_${CHROM}"
gzip -f "${COMBINED_DIR}/masks_3_chr_${CHROM}"
gzip -f "${COMBINED_DIR}/annotations_regulatory_chr${CHROM}"
gzip -f "${COMBINED_DIR}/annotations_coding_proximal_chr${CHROM}"
gzip -f "${COMBINED_DIR}/annotations_utr_chr${CHROM}"

# Re-gzip the original inputs so the Upload step finds them
gzip -f "$MASKS_FILE"
gzip -f "$ANNOTATIONS_FILE"


# --- 6. Upload Outputs ---
echo ">>> [Step 5/5] Uploading Output Files..."

# 1. Standard Combined Files
ANNOTATION_FILE="${COMBINED_DIR}/chr${CHROM}_ALL_combined_masks_WGS_annotations.annotations.gz"
SETLIST_FILE="${COMBINED_DIR}/chr${CHROM}_ALL_combined_masks_WGS_annotations.setlist.gz"

# 2. Final Regenie Setlist (RENAMED)
FINAL_REGENIE_FILE="${NEW_SETLIST}"

# 3. Python Script Outputs
PYTHON_MASKS="${PYTHON_PREFIX}_masks.txt.gz"
PYTHON_ANNOTATIONS="${PYTHON_PREFIX}_final_annotations.txt.gz"

# 4. Split Script Outputs
SPLIT_MASK_1="${COMBINED_DIR}/masks_1_chr_${CHROM}.gz"
SPLIT_MASK_2="${COMBINED_DIR}/masks_2_chr_${CHROM}.gz"
SPLIT_MASK_3="${COMBINED_DIR}/masks_3_chr_${CHROM}.gz"
SPLIT_ANNOT_REG="${COMBINED_DIR}/annotations_regulatory_chr${CHROM}.gz"
SPLIT_ANNOT_COD="${COMBINED_DIR}/annotations_coding_proximal_chr${CHROM}.gz"
SPLIT_ANNOT_UTR="${COMBINED_DIR}/annotations_utr_chr${CHROM}.gz"

# Function to upload file if it exists
upload_file() {
    local file=$1
    if [ -f "$file" ]; then
        echo "    Uploading: $(basename "$file")"
        dx upload "$file" --path "${PROJECT}:${UPLOAD_PATH}/" --parents
    else
        echo "WARNING: File not found: $file"
    fi
}

# Upload Everything
upload_file "$ANNOTATION_FILE"
upload_file "$SETLIST_FILE"
upload_file "$FINAL_REGENIE_FILE"
upload_file "$PYTHON_MASKS"
upload_file "$PYTHON_ANNOTATIONS"

# Upload Split Files
upload_file "$SPLIT_MASK_1"
upload_file "$SPLIT_MASK_2"
upload_file "$SPLIT_MASK_3"
upload_file "$SPLIT_ANNOT_REG"
upload_file "$SPLIT_ANNOT_COD"
upload_file "$SPLIT_ANNOT_UTR"

echo "=========================================================="
echo " PIPELINE COMPLETE FOR CHROMOSOME $CHROM"
echo "=========================================================="

# --- 7. Upload Log and Terminate ---
echo ">>> Uploading Log File..."
dx upload "$LOG_FILE" --path "${PROJECT}:${UPLOAD_PATH}/" --parents

echo ">>> Terminating Instance..."
if [ -n "${DX_JOB_ID:-}" ]; then
    dx terminate "$DX_JOB_ID"
else
    echo "Not running inside a DNAnexus job (DX_JOB_ID unset). Skipping termination."
fi
