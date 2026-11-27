import pandas as pd
import numpy as np
import argparse
import os
import sys

# Set up argument parser
parser = argparse.ArgumentParser(description='Mask Converter')

parser.add_argument('--chr', dest='chrom', required=True, help="Chromosome number")
parser.add_argument('--input', dest='input_file', required=True, help="Path to the combined annotations file from Bash script")
parser.add_argument('--out_prefix', dest='out_prefix', required=True, help="Output directory and prefix")

args = parser.parse_args()

# --- Hardcoded Path Logic ---
# Find the directory where this Python script is running
script_dir = os.path.dirname(os.path.abspath(__file__))
# Construct the path to mask_master (assumed to be in the same folder)
mask_file_path = os.path.join(script_dir, 'mask_master')

# Check if inputs exist
if not os.path.exists(mask_file_path):
    raise FileNotFoundError(f"CRITICAL ERROR: 'mask_master' file not found at expected location: {mask_file_path}")

if not os.path.exists(args.input_file):
    raise FileNotFoundError(f"Input annotation file not found: {args.input_file}")

# Load in mask master
try:
    mask_df = pd.read_csv(mask_file_path, names=["MASK", "MASK_ANNOTATIONS"], sep="\t")
except Exception as e:
    sys.exit(f"Error reading mask_master file: {e}")

allowed_annotations = set(mask_df["MASK_ANNOTATIONS"].str.split(",").explode().unique())

# Load the input file
# Expecting columns: VARIANT_ID, UNIT, ANNOTATION
# This matches the 'COMBINED_ANNOTATIONS' file from the bash script
df = pd.read_csv(args.input_file, names=["VARIANT_ID", "UNIT", "ANNOTATION"], sep="\t")

# Filter for allowed annotations
df = df[df["ANNOTATION"].isin(allowed_annotations)]

# Grouping Logic
df_grouped = df.groupby(["VARIANT_ID", "UNIT"])["ANNOTATION"].unique().apply(lambda x: "&".join(sorted(x))).reset_index()

# Extract unique &-joined annotation list
unique_grouped_annotations = df_grouped["ANNOTATION"].unique()

# Build mapping
annotation_to_combined = (
    pd.DataFrame({"GROUPED_ANNOTATION": unique_grouped_annotations})
    .assign(INDIVIDUAL_ANNOTATION=lambda df: df["GROUPED_ANNOTATION"].str.split("&"))
    .explode("INDIVIDUAL_ANNOTATION")
    .drop_duplicates()
    .groupby("INDIVIDUAL_ANNOTATION")["GROUPED_ANNOTATION"]
    .agg(set)
    .to_dict()
)

# Update mask file
def update_mask_annotations(mask_annotations):
    original_annotations = set(mask_annotations.split(","))
    new_annotations = set(original_annotations)

    for ann in original_annotations:
        if ann in annotation_to_combined:
            grouped_annotations = annotation_to_combined[ann]
            for grouped_annotation in grouped_annotations:
                new_annotations.add(grouped_annotation)

    return ",".join(sorted(new_annotations))

mask_df["MASK_ANNOTATIONS"] = mask_df["MASK_ANNOTATIONS"].apply(update_mask_annotations)

# Output
output_mask_file = f"{args.out_prefix}_masks.txt"
output_annotation_file = f"{args.out_prefix}_final_annotations.txt"

mask_df.to_csv(output_mask_file, header=False, index=None, sep='\t', mode='w')
df_grouped.to_csv(output_annotation_file, header=False, index=None, sep='\t', mode='w', encoding="utf-8")

print("Python Processing Complete.")
print(f"Generated Masks: {output_mask_file}")
print(f"Generated Annotations: {output_annotation_file}")
