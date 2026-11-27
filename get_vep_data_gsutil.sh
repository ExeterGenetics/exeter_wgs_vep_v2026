#!/bin/bash

# Create directory in which to place all required vep data
mkdir -p vep_data/
cd vep_data/ || exit 1

# Assumes gsutil configured
gsutil -m cp gs://vep_dependencies/v115/custom_annotations.tar.gz .
tar -zxvf custom_annotations.tar.gz
rm custom_annotations.tar.gz

gsutil -m cp gs://vep_dependencies/v115/fasta.tar.gz .
tar -zxvf fasta.tar.gz
rm fasta.tar.gz

gsutil -m cp gs://vep_dependencies/v115/plugin_data.tar.gz .
tar -zxvf plugin_data.tar.gz
rm plugin_data.tar.gz

gsutil -m cp gs://vep_dependencies/v115/homo_sapiens_vep_115_GRCh38.tar.gz .
tar -zxvf homo_sapiens_vep_115_GRCh38.tar.gz
rm homo_sapiens_vep_115_GRCh38.tar.gz

# This is a file required for the vep_to_regenie_mask script
gsutil -m cp gs://vep_dependencies/v115/phastConsElements100way_excluding_all_gencode_41_top_1_percent_for_wgs_masks.txt .
