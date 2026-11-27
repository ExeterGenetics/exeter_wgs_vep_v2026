#!/bin/bash
set -e

# ==========================================
# CONFIGURATION
# ==========================================
# Generic multi-study VCF preparation, merging, multi-allelic splitting,
# GRCh38 normalization, and STUDIES INFO tagging.
#
# Configure your studies below (use {CHROM} as the chromosome placeholder).
# Input files should be uncompressed site-only VCFs with standard columns:
# CHROM POS ID REF ALT ...

STUDY_NAMES=(
    "STUDY_1"
    "STUDY_2"
)

STUDY_PATTERNS=(
    "/path/to/study_1_variants/chr{CHROM}_study_1.vcf"
    "/path/to/study_2_variants/chr{CHROM}_study_2.vcf"
)

# Output Directory
DIR_OUT="${DIR_OUT:-./combined_variants}"

# Reference Genome (For Normalization)
REF_GENOME="${REF_GENOME:-GRCh38_full_analysis_set_plus_decoy_hla.fa}"

# Chromosomes to process (override via env var, e.g. CHROMOSOMES="21 22")
CHROMOSOMES="${CHROMOSOMES:-1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X}"

# Optional DNAnexus Upload Destination (leave empty to skip upload)
# Example: DX_DEST="project-YourProjectId:/path/to/combined_vcf_files/"
DX_DEST="${DX_DEST:-}"

if [ "${#STUDY_NAMES[@]}" -ne "${#STUDY_PATTERNS[@]}" ] || [ "${#STUDY_NAMES[@]}" -eq 0 ]; then
    echo "ERROR: STUDY_NAMES and STUDY_PATTERNS must be non-empty arrays of equal length."
    exit 1
fi

# Create output directory
mkdir -p "$DIR_OUT"

# ==========================================
# HELPER FUNCTIONS
# ==========================================

prep_study() {
    local IN=$1
    local OUT=$2
    local TAG=$3
    local CHROM_NUM=$4

    # Define a temporary header specifically for this chromosome
    local TEMP_HEADER="$DIR_OUT/header_tmp_chr${CHROM_NUM}_${TAG}.txt"

    if [ -s "$IN" ]; then
        echo "  -> Prepping $TAG ($IN)..."

        # Create Header
cat <<EOF > "$TEMP_HEADER"
##fileformat=VCFv4.2
##INFO=<ID=STUDIES,Number=.,Type=String,Description="Origin of the variant">
##contig=<ID=chr${CHROM_NUM}>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
EOF

        # Run Pipeline: Header + Body + Sort + Format + Compress
        { cat "$TEMP_HEADER"; grep -v "^#" "$IN" | sort -k1,1 -k2,2n | \
          awk -v name="$TAG" '{ if($1 !~ /^chr/) $1="chr"$1; OFS="\t"; print $1, $2, $3, $4, $5, ".", "PASS", "STUDIES="name}'; } | \
          bcftools view --no-version -O z -o "$OUT"

        # Index
        bcftools tabix -f -p vcf "$OUT"
        rm "$TEMP_HEADER"
        return 0
    else
        echo "  -> WARNING: $TAG input ($IN) not found or empty. Skipping."
        return 1
    fi
}

# ==========================================
# MAIN PIPELINE LOOP
# ==========================================

for CHROM in $CHROMOSOMES; do

    echo "######################################################"
    echo "PROCESSING CHROMOSOME $CHROM"
    echo "######################################################"

    # --- PART 1: PREPARATION ---
    echo "--- Step 1: Prepping individual study files ---"

    PREP_FILES=()
    SRC_FILES=()
    ACTIVE_TAGS=()

    for idx in "${!STUDY_NAMES[@]}"; do
        TAG="${STUDY_NAMES[$idx]}"
        PATTERN="${STUDY_PATTERNS[$idx]}"
        IN_FILE="${PATTERN//\{CHROM\}/$CHROM}"
        PREP_FILE="$DIR_OUT/chr${CHROM}_${TAG}.prepared.vcf.gz"

        if prep_study "$IN_FILE" "$PREP_FILE" "$TAG" "$CHROM"; then
            PREP_FILES+=("$PREP_FILE")
            SRC_FILES+=("$IN_FILE")
            ACTIVE_TAGS+=("$TAG")
        fi
    done

    if [ "${#PREP_FILES[@]}" -eq 0 ]; then
        echo "WARNING: No input files found for Chr $CHROM. Skipping."
        continue
    fi

    # --- PART 2: MERGING ---
    MERGED_RAW="$DIR_OUT/chr${CHROM}_merged_all.vcf.gz"
    echo "--- Step 2: Merging (${#PREP_FILES[@]} study file(s)) ---"

    if [ "${#PREP_FILES[@]}" -eq 1 ]; then
        cp "${PREP_FILES[0]}" "$MERGED_RAW"
        bcftools tabix -f -p vcf "$MERGED_RAW"
    else
        bcftools merge --merge all --force-samples --info-rules STUDIES:join \
            "${PREP_FILES[@]}" -O z -o "$MERGED_RAW"
        bcftools tabix -f -p vcf "$MERGED_RAW"
    fi

    # --- PART 3: NORMALIZATION & SPLITTING ---
    NORMALIZED_VCF="$DIR_OUT/chr${CHROM}_merged_normalized.vcf"
    echo "--- Step 3: Normalizing & Splitting ---"

    bcftools norm -m -any -f "$REF_GENOME" "$MERGED_RAW" | \
    awk 'BEGIN {OFS="\t"}
            /^#/ {print; next}
            {
                sub(/^chr/, "", $1);
                $3 = $1 ":" $2 ":" $4 ":" $5;
                print
            }' > "$NORMALIZED_VCF"

    # --- PART 4: TAGGING STUDIES, COMPRESSING & OPTIONAL UPLOAD ---
    FINAL_GZ="$DIR_OUT/chr${CHROM}_normalized.vcf.gz"
    echo "--- Step 4: Updating STUDIES Tags & Compressing ---"

    TAG_LIST=$(IFS=,; echo "${ACTIVE_TAGS[*]}")

    awk -v study_list="$TAG_LIST" '
    BEGIN {
        OFS = "\t"
        n_studies = split(study_list, tags, ",")
        file_idx = 0
    }

    # Track input file index
    FNR == 1 { file_idx++ }

    # --- READ SOURCE STUDY FILES (Files 1..n_studies) ---
    file_idx <= n_studies {
        if (!/^#/) {
            key = $3
            if (key == "." || key == "") {
                c = $1
                sub(/^chr/, "", c)
                key = c ":" $2 ":" $4 ":" $5
            }
            present[file_idx, key] = 1
        }
        next
    }

    # --- PROCESS NORMALIZED TARGET VCF (File n_studies + 1) ---
    file_idx == n_studies + 1 {
        # Pass meta headers
        if (/^##/) { print; next }

        # Inject INFO header if missing
        if (/^#CHROM/) {
            print "##INFO=<ID=STUDIES,Number=.,Type=String,Description=\"Source Study\">"
            print
            next
        }

        target_id = $3
        hits = ""
        for (k = 1; k <= n_studies; k++) {
            if ((k, target_id) in present) {
                hits = (hits ? hits "_" : "") tags[k]
            }
        }

        if (hits == "") hits = "."
        new_tag = "STUDIES=" hits

        # Update INFO Column ($8)
        if ($8 ~ /STUDIES=/) {
            sub(/STUDIES=[^;]*/, new_tag, $8)
        } else {
            if ($8 == ".") $8 = new_tag
            else $8 = $8 ";" new_tag
        }

        print
    }
    ' "${SRC_FILES[@]}" "$NORMALIZED_VCF" | uniq | bgzip -c > "$FINAL_GZ"

    # Index the final output
    tabix -f -p vcf "$FINAL_GZ"

    # Optional upload to DNAnexus
    if [ -n "$DX_DEST" ]; then
        echo "  -> Uploading to DNAnexus ($DX_DEST)..."
        dx upload "$FINAL_GZ" --path "$DX_DEST"
        dx upload "${FINAL_GZ}.tbi" --path "$DX_DEST"
    fi

    echo ">>> Finished Chromosome $CHROM: $FINAL_GZ"

done

echo "All processing complete."
