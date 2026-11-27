#!/bin/bash

# --- Configuration ---
set -euo pipefail

# --- 1. Input Validation ---
if [ -z "${1:-}" ]; then
    echo "ERROR: Chromosome argument missing."
    echo "Usage: bash vep_to_regenie_mask_creator.sh <CHROMOSOME>"
    exit 1
fi

CHR=$1

# --- PATHS ---
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )"
BASE_DIR="${BASE_DIR:-/home/dnanexus}"
INPUT_DIR="${VEP_DATA_DIR:-${BASE_DIR}/vep_data}"
OUTPUT_DIR="${OUTPUT_DIR:-${INPUT_DIR}/wgs_masks}"
PHASTCONS_FILTER_FILE="${PHASTCONS_FILTER_FILE:-${INPUT_DIR}/custom_annotations/phastConsElements100way_excluding_all_gencode_41_top_1_percent_for_wgs_masks.txt}"
if [ ! -f "$PHASTCONS_FILTER_FILE" ] && [ -f "${INPUT_DIR}/phastConsElements100way_excluding_all_gencode_41_top_1_percent_for_wgs_masks.txt" ]; then
    PHASTCONS_FILTER_FILE="${INPUT_DIR}/phastConsElements100way_excluding_all_gencode_41_top_1_percent_for_wgs_masks.txt"
fi
PYTHON_SCRIPT="${SCRIPT_DIR}/mask_masher.py"

INPUT_FILE="${INPUT_VEP_FILE:-${INPUT_DIR}/chr${CHR}_processed.vep.gz}"

if [ ! -f "$INPUT_FILE" ]; then
    echo "--- Error: Input file not found for chr${CHR}: $INPUT_FILE ---"
    exit 1
fi

# Define output sub-directories
CODING_DIR="${OUTPUT_DIR}/coding_masks"
PROXIMAL_DIR="${OUTPUT_DIR}/proximal_masks"
REGULATORY_DIR="${OUTPUT_DIR}/regulatory_masks"
RNA_DIR="${OUTPUT_DIR}/rna_masks"
COMBINED_DIR="${OUTPUT_DIR}/combined_masks"

mkdir -p "$CODING_DIR" "$PROXIMAL_DIR" "$REGULATORY_DIR" "$RNA_DIR" "$COMBINED_DIR"

echo "--- Starting processing for chr${CHR} ---"

# --- 3. Define Intermediate Output Files ---
CODING_ALL_ANNOTATIONS="${CODING_DIR}/chr${CHR}_ALL_coding_masks_WGS_annotations.annotations"
PROXIMAL_ALL_ANNOTATIONS="${PROXIMAL_DIR}/chr${CHR}_ALL_proximal_masks_WGS_annotations.annotations"
REGULATORY_ALL_ANNOTATIONS="${REGULATORY_DIR}/chr${CHR}_ALL_regulatory_masks_WGS_annotations.annotations"
RNA_ALL_ANNOTATIONS="${RNA_DIR}/chr${CHR}_ALL_rna_masks_WGS_annotations.annotations"

# Temp files
PHASTCONS_TMP_ANNOTATIONS="${REGULATORY_DIR}/chr${CHR}_conserved_phastcons100way.annotation"

# --- 4. Single-Pass AWK Processing ---
echo "Running single-pass AWK processing for chr${CHR}..."
zgrep -v "^##" "$INPUT_FILE" | awk -v chr="$CHR" \
    -v coding_out="$CODING_ALL_ANNOTATIONS" \
    -v proximal_out="$PROXIMAL_ALL_ANNOTATIONS" \
    -v regulatory_out="$REGULATORY_ALL_ANNOTATIONS" \
    -v rna_out="$RNA_ALL_ANNOTATIONS" \
    -v phastcons_out="$PHASTCONS_TMP_ANNOTATIONS" \
'
BEGIN { OFS="\t" }
{
    var_id=$1; feature_id=$5; consequence=$7; gene_symbol=$19; mane_select=$24;
    cadd_phred=$73; conservation=$75; spliceai_pred=$76; lof_confidence=$77; lof_info=$80;
    utr5_annot=$88; constraint_z=$89; phastcons_reg=$90; phastcons_lod=$91; jarvis_score=$92;
    promoter_ai_scores=$94; spliceai500_pred=$104;

    # Define IDs
    id_gene_alt = var_id "\t" gene_symbol "_" feature_id
    id_gene_only = var_id "\t" gene_symbol
    id_alt = var_id "\t" feature_id
    id_constrained = var_id "\t" constraint_z
    id_phastcons = var_id "\t" phastcons_reg

    # --- A. Coding Masks ---
    if (consequence ~ /splice_region_variant/) print id_gene_alt, "splice_region_variant" > coding_out
    if (lof_confidence == "HC") print id_gene_alt, "hc_lof" > coding_out
    if (lof_confidence == "LC") print id_gene_alt, "lc_lof" > coding_out
    if (consequence ~ /stop_lost/) print id_gene_alt, "lc_lof" > coding_out
    if (consequence ~ /start_lost/) print id_gene_alt, "lc_lof" > coding_out

    # 50_BP_RULE
    if (lof_info ~ /50_BP_RULE:PASS/) print id_gene_alt, "50_bp_pass" > coding_out
    if (lof_info ~ /50_BP_RULE:FAIL/) print id_gene_alt, "50_bp_fail" > coding_out
    if (consequence ~ /stop_lost/) print id_gene_alt, "50_bp_fail" > coding_out

    if (consequence ~ /missense/ && $82 != "likely_pathogenic") print id_gene_alt, "missense_low_am_cadd" > coding_out
    if (consequence ~ /missense/ && $82 == "likely_pathogenic") print id_gene_alt, "missense_high_am_cadd" > coding_out
    if (consequence ~ /inframe_insertion/ && cadd_phred < 25) print id_gene_alt, "missense_low_am_cadd" > coding_out
    if (consequence ~ /inframe_insertion/ && cadd_phred >= 25) print id_gene_alt, "missense_high_am_cadd" > coding_out
    if (consequence ~ /inframe_deletion/ && cadd_phred < 25) print id_gene_alt, "missense_low_am_cadd" > coding_out
    if (consequence ~ /inframe_deletion/ && cadd_phred >= 25) print id_gene_alt, "missense_high_am_cadd" > coding_out
    if (consequence ~ /synonymous_variant/) print id_gene_alt, "synonymous" > coding_out
    if (consequence ~ /protein_altering_variant/) print id_gene_alt, "protein_altering_variant" > coding_out
    if (consequence ~ /coding_sequence_variant/) print id_gene_alt, "coding_sequence_variant" > coding_out
    if (consequence ~ /stop_retained/) print id_gene_alt, "stop_retained_variant" > coding_out
    if (consequence ~ /start_retained/) print id_gene_alt, "start_retained_variant" > coding_out


    # --- New Combined Damaging LoF Mask ---
    # Conditions: hc_lof OR splice_AI_500 > 0.8
    # OR missense_high_am_cadd OR (Inframe Indel AND CADD >= 25)

    # 1. Check for SpliceAI scores (Global, not just intronic)
    is_splice_500 = 0
    if (spliceai500_pred != "-") {
        split(spliceai500_pred, s500, "|")
        if (s500[3] > 0.8 || s500[4] > 0.8 || s500[5] > 0.8 || s500[6] > 0.8) is_splice_500 = 1
    }

    # 2. Check for High-CADD Inframe Indels
    is_high_cadd_indel = 0
    if ((consequence ~ /inframe_insertion/ || consequence ~ /inframe_deletion/) && cadd_phred >= 25) {
        is_high_cadd_indel = 1
    }

    # 3. Evaluate full mask condition
    if (lof_confidence == "HC" || \
        is_splice_500 == 1 || \
        (consequence ~ /missense/ && $82 == "likely_pathogenic") || \
        is_high_cadd_indel == 1) {
        print id_gene_alt, "combined_damaging_lof" > coding_out
    }


    # --- SpliceAI Logic ---
    if (consequence == "intron_variant" && spliceai_pred != "-") {
        split(spliceai_pred, scores, "|")
        ds_ag = scores[2]; ds_al = scores[3]; ds_dg = scores[4]; ds_dl = scores[5]
        if (ds_ag > 0.5 || ds_al > 0.5 || ds_dg > 0.5 || ds_dl > 0.5) {
            print id_gene_only, "intron_splice_AI_50bp_over_050" > coding_out
        }
    }
    if (spliceai500_pred != "-" && consequence == "intron_variant") {
            n500 = split(spliceai500_pred, s500, "|")
            if (s500[3] > 0.5 || s500[4] > 0.5 || s500[5] > 0.5 || s500[6] > 0.5) {
                print id_gene_alt, "intron_splice_AI_500bp_over_050" > coding_out
            }
    }


    # --- B. Proximal Masks ---
    if (consequence ~ /5_prime_UTR_variant/) {
        is_annotated = (utr5_annot ~ /uAUG_gained|uAUG_lost|uFrameShift|uSTOP_gained|uSTOP_lost/) ? 1 : 0
        if (conservation >= 2) print id_gene_alt, (is_annotated ? "5_prime_UTR_variant_uAnnotated_gerp_over_2" : "5_prime_UTR_variant_uAUG_rest_gerp_over_2") > proximal_out
        if (conservation < 2 || conservation == "-") print id_gene_alt, (is_annotated ? "5_prime_UTR_variant_uAnnotated_gerp_under_2" : "5_prime_UTR_variant_uAUG_rest_gerp_under_2") > proximal_out
        if (jarvis_score >= 0.99) print id_gene_alt, (is_annotated ? "5_prime_UTR_variant_uAnnotated_jarvis_over_0_99" : "5_prime_UTR_variant_uAUG_rest_jarvis_over_0_99") > proximal_out
        if (jarvis_score < 0.99 || jarvis_score == "-") print id_gene_alt, (is_annotated ? "5_prime_UTR_variant_uAnnotated_jarvis_under_0_99" : "5_prime_UTR_variant_uAUG_rest_jarvis_under_0_99") > proximal_out
    }
    if (consequence ~ /3_prime_UTR_variant/) {
        if (conservation >= 2) print id_gene_alt, "3_prime_UTR_variant_gerp_over_2" > proximal_out
        if (conservation < 2 || conservation == "-") print id_gene_alt, "3_prime_UTR_variant_gerp_under_2" > proximal_out
        if (jarvis_score >= 0.99) print id_gene_alt, "3_prime_UTR_variant_jarvis_over_0_99" > proximal_out
        if (jarvis_score < 0.99 || jarvis_score == "-") print id_gene_alt, "3_prime_UTR_variant_jarvis_under_0_99" > proximal_out
    }
    if (consequence == "upstream_gene_variant") {
        if (conservation >= 2) print id_gene_alt, "upstream_gerp_over_2" > proximal_out
        if (conservation < 2 || conservation == "-") print id_gene_alt, "upstream_gerp_under_2" > proximal_out
        if (jarvis_score >= 0.99) print id_gene_alt, "upstream_jarvis_over_0_99" > proximal_out
        if (jarvis_score < 0.99 || jarvis_score == "-") print id_gene_alt, "upstream_jarvis_under_0_99" > proximal_out
    }
    if (consequence == "downstream_gene_variant") {
        if (conservation >= 2) print id_gene_alt, "downstream_gerp_over_2" > proximal_out
        if (conservation < 2 || conservation == "-") print id_gene_alt, "downstream_gerp_under_2" > proximal_out
        if (jarvis_score >= 0.99) print id_gene_alt, "downstream_jarvis_over_0_99" > proximal_out
        if (jarvis_score < 0.99 || jarvis_score == "-") print id_gene_alt, "downstream_jarvis_under_0_99" > proximal_out
    }
    if (promoter_ai_scores != "-" && promoter_ai_scores > 0.2) print id_gene_alt, "promAI_pos" > proximal_out
    if (promoter_ai_scores != "-" && promoter_ai_scores < -0.2) print id_gene_alt, "promAI_neg" > proximal_out

    # --- C. Regulatory Masks ---
    if (consequence ~ /regulatory_region_variant/) {
        if (conservation >= 2) print id_alt, "regulatory_region_variant_gerp_over_2" > regulatory_out
        if (conservation < 2 || conservation == "-") print id_alt, "regulatory_region_variant_gerp_under_2" > regulatory_out
        if (jarvis_score >= 0.99) print id_alt, "regulatory_region_variant_jarvis_over_0_99" > regulatory_out
        if (jarvis_score < 0.99 || jarvis_score == "-") print id_alt, "regulatory_region_variant_jarvis_under_0_99" > regulatory_out
    }
    if (constraint_z != "-") {
        n = split(constraint_z, parts, "_"); z_score = parts[n]
        if (z_score > 4) {
            if (conservation > 2) print id_constrained, "constrained_gerp_over_2" > regulatory_out
            if (conservation <= 2 || conservation == "-") print id_constrained, "constrained_gerp_under_2" > regulatory_out
            if (jarvis_score >= 0.99) print id_constrained, "constrained_jarvis_over_0_99" > regulatory_out
        }
    }
    if (phastcons_lod > 549) {
        print id_phastcons, "phastcons100way" > phastcons_out
        if (conservation >=2) print id_phastcons, "phastcons100way_gerp_over_2" > phastcons_out
        if (conservation < 2 || conservation == "-") print id_phastcons, "phastcons100way_gerp_under_2" > phastcons_out
        if (jarvis_score >=0.99) print id_phastcons, "phastcons100way_jarvis_over_0_99" > phastcons_out
        if (jarvis_score < 0.99 || jarvis_score == "-") print id_phastcons, "phastcons100way_jarvis_under_0_99" > phastcons_out
    }
    if (consequence ~ /non_coding_transcript_exon_variant/ || consequence ~ /mature_miRNA_variant/) {
        if (conservation >= 2) print id_gene_alt, "non_coding_transcript_exon_variant_regulatory_gerp_over_2" > regulatory_out
        if (conservation < 2 || conservation == "-") print id_gene_alt, "non_coding_transcript_exon_variant_regulatory_gerp_under_2" > regulatory_out
        if (jarvis_score >= 0.99) print id_gene_alt, "non_coding_transcript_exon_variant_regulatory_jarvis_over_0_99" > regulatory_out
        if (jarvis_score < 0.99 || jarvis_score == "-") print id_gene_alt, "non_coding_transcript_exon_variant_regulatory_jarvis_under_0_99" > regulatory_out
    }

    # --- D. RNA Masks ---
    if (consequence ~ /non_coding_transcript_exon_variant/ || consequence ~ /mature_miRNA_variant/) {
        if (conservation >= 2) print id_gene_alt, "non_coding_transcript_exon_variant_coding_gerp_over_2" > rna_out
        if (conservation < 2 || conservation == "-") print id_gene_alt, "non_coding_transcript_exon_variant_coding_gerp_under_2" > rna_out
        if (jarvis_score >= 0.99) print id_gene_alt, "non_coding_transcript_exon_variant_coding_jarvis_over_0_99" > rna_out
        if (jarvis_score < 0.99 || jarvis_score == "-") print id_gene_alt, "non_coding_transcript_exon_variant_coding_jarvis_under_0_99" > rna_out
    }

}'

# --- 5. Intermediate File Post-Processing ---
echo "Filtering PhastCons and merging temp files..."
PHASTCONS_FILTERED_ANNOTATIONS="${REGULATORY_DIR}/chr${CHR}_conserved_phastcons100way_filtered.annotation"
if [ -s "$PHASTCONS_TMP_ANNOTATIONS" ]; then
    grep -f "$PHASTCONS_FILTER_FILE" "$PHASTCONS_TMP_ANNOTATIONS" > "$PHASTCONS_FILTERED_ANNOTATIONS"
    cat "$PHASTCONS_FILTERED_ANNOTATIONS" >> "$REGULATORY_ALL_ANNOTATIONS"
    rm "$PHASTCONS_FILTERED_ANNOTATIONS"
fi
rm -f "$PHASTCONS_TMP_ANNOTATIONS"

# --- 6. Filter Coding Variants from Proximal/Regulatory ---
echo "Filtering coding SNPs to ensure exclusivity..."
CODING_SNPS_UNIQUE="${CODING_DIR}/chr${CHR}_ALL_coding_masks_WGS_annotations_UNIQUE.snps"
cut -f 1 "$CODING_ALL_ANNOTATIONS" | sort -u > "$CODING_SNPS_UNIQUE"

PROXIMAL_NO_CODING_ANNOTATIONS="${PROXIMAL_DIR}/chr${CHR}_ALL_proximal_masks_WGS_annotations_NO_CODING.annotations"
awk 'NR==FNR {a[$1]=1; next} !($1 in a)' "$CODING_SNPS_UNIQUE" "$PROXIMAL_ALL_ANNOTATIONS" > "$PROXIMAL_NO_CODING_ANNOTATIONS"
rm "$PROXIMAL_ALL_ANNOTATIONS"

REGULATORY_NO_CODING_ANNOTATIONS="${REGULATORY_DIR}/chr${CHR}_ALL_regulatory_masks_WGS_annotations_NO_CODING.annotations"
awk 'NR==FNR {a[$1]=1; next} !($1 in a)' "$CODING_SNPS_UNIQUE" "$REGULATORY_ALL_ANNOTATIONS" > "$REGULATORY_NO_CODING_ANNOTATIONS"
rm "$REGULATORY_ALL_ANNOTATIONS"

# --- 7. Generate Setlists ---
generate_setlist() {
    local input_file=$1
    local output_file=$2
    if [ ! -s "$input_file" ]; then
        echo "Warning: Input file $input_file is empty or missing. Creating empty output."
        touch "$output_file"
        return
    fi

    echo "Generating setlist for $(basename "$input_file")..."
    # Sort by Variant and Annotation to remove duplicates
    sort -u -t$'\t' -k1,2 "$input_file" | awk -F '\t' '
    BEGIN { OFS="\t" }
    {
        variant = $1; annotation = $2
        sub(/^chr/, "", variant)
        if (annotation in variants) { variants[annotation] = variants[annotation] "," variant }
        else { variants[annotation] = variant }

        if (!(annotation in count)) {
            split($1, parts, ":")
            first_var_chr[annotation] = parts[1]
            first_var_pos[annotation] = parts[2]
            sub(/^chr/, "", first_var_chr[annotation])
            count[annotation] = 1
        }
    }
    END {
        for (ann in variants) {
            print ann, first_var_chr[ann], first_var_pos[ann], variants[ann]
        }
    }' > "$output_file"
}

# Generate intermediate setlists
generate_setlist "$CODING_ALL_ANNOTATIONS" "${CODING_DIR}/chr${CHR}_ALL_coding_masks_WGS_annotations.setlist"
generate_setlist "$PROXIMAL_NO_CODING_ANNOTATIONS" "${PROXIMAL_DIR}/chr${CHR}_ALL_proximal_masks_WGS_annotations_NO_CODING.setlist"
generate_setlist "$REGULATORY_NO_CODING_ANNOTATIONS" "${REGULATORY_DIR}/chr${CHR}_ALL_regulatory_masks_WGS_annotations_NO_CODING.setlist"
generate_setlist "$RNA_ALL_ANNOTATIONS" "${RNA_DIR}/chr${CHR}_ALL_rna_masks_WGS_annotations.setlist"

# --- 8. Combine Masks ---
echo "Combining masks into ALL_combined files..."
COMBINED_ANNOTATIONS="${COMBINED_DIR}/chr${CHR}_ALL_combined_masks_WGS_annotations.annotations"
COMBINED_SETLIST="${COMBINED_DIR}/chr${CHR}_ALL_combined_masks_WGS_annotations.setlist"

# Combine Annotations: [VARIANT] [PREFIX_UNIT] [ANNOTATION]
awk -v OFS='\t' '{print $1, "coding_"$2, $3}' "$CODING_ALL_ANNOTATIONS" > "$COMBINED_ANNOTATIONS"
awk -v OFS='\t' '{print $1, "proximal_"$2, $3}' "$PROXIMAL_NO_CODING_ANNOTATIONS" >> "$COMBINED_ANNOTATIONS"
awk -v OFS='\t' '{print $1, "regulatory_"$2, $3}' "$REGULATORY_NO_CODING_ANNOTATIONS" >> "$COMBINED_ANNOTATIONS"
awk -v OFS='\t' '{print $1, "rna_"$2, $3}' "$RNA_ALL_ANNOTATIONS" >> "$COMBINED_ANNOTATIONS"

# Combine Setlists: [PREFIX_MASKNAME] [CHR] [POS] [VARIANTS]
[ -s "${CODING_DIR}/chr${CHR}_ALL_coding_masks_WGS_annotations.setlist" ] && \
    awk -v OFS='\t' '{print "coding_"$1, $2, $3, $4}' "${CODING_DIR}/chr${CHR}_ALL_coding_masks_WGS_annotations.setlist" > "$COMBINED_SETLIST"

[ -s "${PROXIMAL_DIR}/chr${CHR}_ALL_proximal_masks_WGS_annotations_NO_CODING.setlist" ] && \
    awk -v OFS='\t' '{print "proximal_"$1, $2, $3, $4}' "${PROXIMAL_DIR}/chr${CHR}_ALL_proximal_masks_WGS_annotations_NO_CODING.setlist" >> "$COMBINED_SETLIST"

[ -s "${REGULATORY_DIR}/chr${CHR}_ALL_regulatory_masks_WGS_annotations_NO_CODING.setlist" ] && \
    awk -v OFS='\t' '{print "regulatory_"$1, $2, $3, $4}' "${REGULATORY_DIR}/chr${CHR}_ALL_regulatory_masks_WGS_annotations_NO_CODING.setlist" >> "$COMBINED_SETLIST"

[ -s "${RNA_DIR}/chr${CHR}_ALL_rna_masks_WGS_annotations.setlist" ] && \
    awk -v OFS='\t' '{print "rna_"$1, $2, $3, $4}' "${RNA_DIR}/chr${CHR}_ALL_rna_masks_WGS_annotations.setlist" >> "$COMBINED_SETLIST"


# --- 9. Final Cleanup on Combined Files ---
grep -v "Uploaded_variation" "$COMBINED_ANNOTATIONS" | awk -F'\t' -v OFS='\t' '{gsub(",","_", $2); print}' > "${COMBINED_ANNOTATIONS}.tmp" && mv "${COMBINED_ANNOTATIONS}.tmp" "$COMBINED_ANNOTATIONS"
grep -v "Uploaded_variation" "$COMBINED_SETLIST" | awk -F'\t' -v OFS='\t' '{gsub(",","_", $1); print}' > "${COMBINED_SETLIST}.tmp" && mv "${COMBINED_SETLIST}.tmp" "$COMBINED_SETLIST"


# --- 10. CALL THE PYTHON SCRIPT ---
echo "Running Python Mask Masher..."
PYTHON_OUT_PREFIX="${COMBINED_DIR}/chr${CHR}_PROCESSED"

python3 "$PYTHON_SCRIPT" \
    --chr "$CHR" \
    --input "$COMBINED_ANNOTATIONS" \
    --out_prefix "$PYTHON_OUT_PREFIX"

PYTHON_FINAL_ANNOTATIONS="${PYTHON_OUT_PREFIX}_final_annotations.txt"

if [ ! -f "$PYTHON_FINAL_ANNOTATIONS" ]; then
    echo "Error: Python script did not generate expected annotation file."
    exit 1
fi

# --- 11. Generate Final Setlist from Python Output ---
echo "Generating final setlist from Python output..."
FINAL_SETLIST="${COMBINED_DIR}/chr${CHR}_FINAL_Regenie.setlist"

# Sort by Unit to ensure efficient aggregation
sort -k2,2 -t$'\t' "$PYTHON_FINAL_ANNOTATIONS" | awk -F'\t' '
BEGIN { OFS="\t" }
{
    variant = $1
    unit = $2

    # Use ONLY the Unit (Gene/Transcript) as the Mask Name
    # This prevents fragmentation into annotation-specific subsets
    mask_name = unit

    split(variant, parts, ":")
    chrom = parts[1]
    pos = parts[2]
    sub(/^chr/, "", chrom)

    if (mask_name in variants) {
        # Avoid duplicate variants in the list
        if (!seen[mask_name, variant]++) {
            variants[mask_name] = variants[mask_name] "," variant
        }
    } else {
        variants[mask_name] = variant
        first_chr[mask_name] = chrom
        first_pos[mask_name] = pos
        seen[mask_name, variant] = 1
    }
}
END {
    for (m in variants) {
        print m, first_chr[m], first_pos[m], variants[m]
    }
}' > "$FINAL_SETLIST"

# --- 12. Gzip All Final Outputs ---
echo "Gzipping final output files..."

# 1. Standard Combined Files
gzip -f "$COMBINED_ANNOTATIONS"
gzip -f "$COMBINED_SETLIST"

# 2. Final Regenie Setlist
gzip -f "$FINAL_SETLIST"

# 3. Python Generated Files
gzip -f "${PYTHON_OUT_PREFIX}_masks.txt"
gzip -f "${PYTHON_OUT_PREFIX}_final_annotations.txt"

echo "--- All done for chr${CHR}. Final gzipped setlist: ${FINAL_SETLIST}.gz ---"
