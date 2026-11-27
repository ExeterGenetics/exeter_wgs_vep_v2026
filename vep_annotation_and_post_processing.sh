#!/bin/bash

# Check if a chromosome argument is provided
if [ -z "$1" ]; then
    echo "Error: No chromosome specified."
    echo "Usage: $0 <chromosome> (e.g., 21 or X)"
    exit 1
fi

CHROM=$1

# ================= CONFIGURATION =================
VEP_DATA_DIR="${VEP_DATA_DIR:-/home/dnanexus/vep_data}"
DOCKER_IMAGE="${DOCKER_IMAGE:-weedonml/vep_annotation_docker}"
VEP_FORKS="${VEP_FORKS:-60}"
INPUT_VCF_NAME="${INPUT_VCF_NAME:-chr${CHROM}_normalized.vcf.gz}"
RAW_VEP_NAME="chr${CHROM}_normalized.vcf.vep"
PROCESSED_VEP_NAME="chr${CHROM}_processed.vep.gz"

# Optional CADD indel scores file inside ${VEP_DATA_DIR}/plugin_data/
# Defaults to whole-genome SNVs only unless CADD_INDEL_FILE is specified.
# Example: export CADD_INDEL_FILE="gnomad.genomes.r4.0.indel.tsv.gz"
CADD_PLUGIN_ARG="CADD,/usr/data/plugin_data/whole_genome_SNVs.tsv.gz"
if [ -n "${CADD_INDEL_FILE:-}" ]; then
    CADD_PLUGIN_ARG="${CADD_PLUGIN_ARG},/usr/data/plugin_data/${CADD_INDEL_FILE}"
fi

echo "Starting VEP annotation for chromosome: $CHROM"

docker run --rm \
        -v "${VEP_DATA_DIR}:/usr/data" \
        "$DOCKER_IMAGE" vep \
        -i "/usr/data/${INPUT_VCF_NAME}" \
        -o "/usr/data/${RAW_VEP_NAME}" \
        --tab \
        --assembly GRCh38 \
        --offline \
        --cache \
        --gencode_primary \
        --dir_cache /usr/data/ \
        --fasta /usr/data/fasta/Homo_sapiens.GRCh38.dna.toplevel.fa.gz \
        --fork "$VEP_FORKS" \
        --buffer_size 200000 \
        --ccds \
        --hgvs \
        --symbol \
        --numbers \
        --regulatory \
        --canonical \
        --protein \
        --biotype \
        --af \
        --af_gnomade \
        --af_gnomadg \
        --max_af \
        --uniprot \
        --mane \
        --tsl \
        --appris \
        --variant_class \
        --no_stats \
        --custom /usr/data/custom_annotations/chen_constraint_z_Supplementary_Data_2_region_labels_with_constraint.sorted.bed.gz,constraint_z_region,bed,overlap,0 \
        --custom /usr/data/custom_annotations/phastConsElements100way_region_labels.bed.gz,phast_cons_100way_region,bed,overlap,0 \
        --custom /usr/data/custom_annotations/phastConsElements100way_lod.bed.gz,phast_cons_100way_lod,bed,overlap,0 \
        --custom "/usr/data/custom_annotations/jarvis_ranked_deduplicated.${CHROM}.hg38.percentile_score.bed.gz,jarvis_score_percentile,bed,exact,0" \
        --custom /usr/data/custom_annotations/promoterAI_tss500_no_version.vcf.gz,promoterAI,vcf,exact,0,promoterAI_score,promoterAI_transcript \
        --plugin "$CADD_PLUGIN_ARG" \
        --plugin Conservation,/usr/data/plugin_data/gerp_conservation_scores.homo_sapiens.GRCh38.bw \
        --plugin SpliceAI,snv=/usr/data/plugin_data/spliceai_scores.raw.snv.hg38.vcf.gz,indel=/usr/data/plugin_data/spliceai_scores.raw.indel.hg38.vcf.gz \
        --plugin LoF,loftee_path:/usr/.vep/Plugins/loftee,gerp_bigwig:/usr/data/plugin_data/gerp_conservation_scores.homo_sapiens.GRCh38.bw,human_ancestor_fa:/usr/data/plugin_data/human_ancestor.fa.gz,conservation_file:/usr/data/plugin_data/loftee.sql \
        --plugin REVEL,/usr/data/plugin_data/new_tabbed_revel_grch38.tsv.gz \
        --plugin AlphaMissense,file=/usr/data/plugin_data/AlphaMissense_isoforms_merged_hg38.tsv.gz \
        --plugin UTRannotator,/usr/.vep/Plugins/UTRannotator/uORF_5UTR_GRCh38_PUBLIC.txt \
        --custom file=/usr/data/custom_annotations/clinvar_08_12_2025.vcf.gz,short_name=ClinVar,format=vcf,type=exact,coords=0,fields=CLNSIG%CLNREVSTAT%CLNDN%CLNSIGCONF%CLNACC%CLNDISDB \
        --custom /usr/data/custom_annotations/all_vars_spliceAI500.vcf.gz,SpliceAI500,vcf,exact,0,SpliceAI500


# Wait until VEP annotation finishes, then run transcript-aware post-processing
echo "VEP annotation finished. Starting post-processing..."

awk 'BEGIN {FS=OFS="\t"}
/^#/ {print; next}
{
    # 1. Clean the master transcript in $5 (remove version)
    master_tx = $5
    sub(/\.[0-9]+$/, "", master_tx)

    # --- PROCESS COLUMN 104 (SpliceAI500) ---
    # Structure: score|TRANSCRIPT|...
    split($104, csqs, ",");
    matches_104 = "";

    for (i=1; i<=length(csqs); i++) {
        split(csqs[i], parts, "|");
        tx_in_104 = parts[2];            # Transcript is 2nd field
        sub(/\.[0-9]+$/, "", tx_in_104); # Strip version

        if (tx_in_104 == master_tx) {
            matches_104 = (matches_104 ? matches_104 "," : "") csqs[i];
        }
    }
    # Update $104: If matches found, use them; otherwise set to "-"
    $104 = (matches_104 != "" ? matches_104 : "-");

    # --- PROCESS COLUMN 94 (PromoterAI Score) & 95 (Promoter Transcript) ---
    split($94, scores, ",");
    split($95, tx_map, ",");
    matches_94 = "";
    matches_95 = "";

    # Iterate through 95 (transcripts) to find indices that match $5
    for (j=1; j<=length(tx_map); j++) {
        tx_in_95 = tx_map[j];
        sub(/\.[0-9]+$/, "", tx_in_95); # Strip version

        if (tx_in_95 == master_tx) {
            matches_94 = (matches_94 ? matches_94 "," : "") scores[j];
            matches_95 = (matches_95 ? matches_95 "," : "") tx_map[j];
        }
    }

    # Update 94 & 95: If matches found, use them; otherwise set to "-"
    $94 = (matches_94 != "" ? matches_94 : "-");
    $95 = (matches_95 != "" ? matches_95 : "-");

    # Print every line
    print;

}' "${VEP_DATA_DIR}/${RAW_VEP_NAME}" | gzip > "${VEP_DATA_DIR}/${PROCESSED_VEP_NAME}"

echo "Processing complete: ${VEP_DATA_DIR}/${PROCESSED_VEP_NAME}"
