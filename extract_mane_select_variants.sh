#!/bin/bash
set -o pipefail

# 1. Handle Input Argument
CHR=$1
if [ -z "$CHR" ]; then
    echo "Usage: $0 <chromosome_number> [input_vep_gz]"
    echo "Example: $0 21"
    exit 1
fi

# 2. Configuration
INPUT_FILE="${2:-chr${CHR}_processed.vep.gz}"
OUT_DIR="chr${CHR}_mane_select_genes"
GENE_LIST="chr${CHR}_MANE_SELECT_genes.txt"

# Check if file exists
if [ ! -f "$INPUT_FILE" ]; then
    echo "Error: File $INPUT_FILE not found."
    exit 1
fi

# 3. Preparation
echo "Preparing environment for Chromosome $CHR..."
mkdir -p "$OUT_DIR"
ulimit -n 4000

# 4. Execution
echo "Starting extraction for $INPUT_FILE..."
pigz -dc -p 8 "$INPUT_FILE" | \
LC_ALL=C awk -v outdir="$OUT_DIR" '
  BEGIN { FS="\t" }

  # Capture the specific header line
  /^#Uploaded_variation/ {
      header = $0
      next
  }

  # Skip other comment lines
  /^#/ { next }

  # Filter Logic
  $24 != "-" {

      keep = 0

      # Logic Block 1: Simple Intron Filter
      if ($7 == "intron_variant") {
          if ($97 != "-") keep = 1
      }

      # Logic Block 2: UTR and Up/Downstream Filter
      else if ($7 == "3_prime_UTR_variant" || $7 == "5_prime_UTR_variant" ||
               $7 == "upstream_gene_variant" || $7 == "downstream_gene_variant") {
          if ($97 != "-") keep = 1
      }

      # Logic Block 3: All other variants (Exonic, Splice, etc.)
      else {
          keep = 1
      }

      if (keep) {
          gene = $19
          file = outdir "/" gene ".txt"

          if (!(gene in seen)) {
              print header > file
              seen[gene] = 1
          }
          print $0 >> file
      }

      # Heartbeat: Optional progress indicator (prints every 1M lines to console)
      if (NR % 1000000 == 0) {
          printf "\rProcessed %d million lines...", NR/1000000 > "/dev/stderr"
      }
  }

  # Summary list output
  END {
      printf "\n" > "/dev/stderr"
      for (g in seen) {
          print g
      }
  }
' > "$GENE_LIST"

echo "Process complete. Individual gene files are in '$OUT_DIR'."
