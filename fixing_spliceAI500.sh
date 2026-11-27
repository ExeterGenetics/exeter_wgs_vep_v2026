#!/bin/bash
set -o pipefail

# 1. Define Chromosomes to process
# This creates a list: 1 2 3 ... 22 X
CHRS=({1..22} X)

echo "Starting SpliceAI500 non-SNV cleanup for ${#CHRS[@]} chromosomes using 60-core allocation..."

# 2. Loop through each chromosome
for CHR in "${CHRS[@]}"; do
    INPUT="chr${CHR}_processed.vep.gz"
    OUTPUT="chr${CHR}_processed_fixed.vep.gz"

    # Check if input file exists before starting
    if [[ -f "$INPUT" ]]; then
        echo "----------------------------------------------------------"
        echo "Processing Chromosome $CHR..."
        echo "Input:  $INPUT"
        echo "Output: $OUTPUT"

        # 3. Execution Pipe
        # Decompress (24 cores) -> AWK Modification -> Compress (32 cores)
        pigz -dc -p 24 "$INPUT" | \
        LC_ALL=C awk '
            BEGIN { FS="\t"; OFS="\t" }

            # Pass through headers
            /^#/ { print $0; next }

            # Data modification logic: clear SpliceAI500 on non-SNVs
            {
                if ($18 != "SNV") {
                    $104 = "-"
                }
                print $0
            }
        ' | pigz -p 32 > "$OUTPUT"

        if [[ $? -eq 0 ]]; then
            echo "Successfully completed Chromosome $CHR."
        else
            echo "Error occurred while processing Chromosome $CHR."
            exit 1
        fi
    else
        echo "Skipping Chromosome $CHR: File $INPUT not found."
    fi
done

echo "----------------------------------------------------------"
echo "All tasks complete."
