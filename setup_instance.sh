#!/bin/bash
# Usage: bash setup_instance.sh <CHROMOSOME_NUMBER>
# Example: DX_PROJECT=project-YourProjectId DX_VEP_DATA_PATH=/vep_data_files DX_VARIANTS_PATH=/variants bash setup_instance.sh 21
# Run this from your working directory on a fresh DNAnexus instance.

set -e

if [ -z "$1" ]; then
    echo "ERROR: Please provide a chromosome number."
    echo "Usage: bash setup_instance.sh <CHROMOSOME_NUMBER>"
    exit 1
fi

CHROMOSOME=$1

# ================= CONFIGURATION =================
# Override these via environment variables or edit the placeholders below.
DX_PROJECT="${DX_PROJECT:-project-XXXXXXXXXXXXXXXXXXXXXXXX}"
DX_VEP_DATA_PATH="${DX_VEP_DATA_PATH:-/path/to/vep_data_files}"
DX_VARIANTS_PATH="${DX_VARIANTS_PATH:-/path/to/variants}"
VEP_DATA_DIR="${VEP_DATA_DIR:-/home/dnanexus/vep_data}"
DOCKER_IMAGE="${DOCKER_IMAGE:-weedonml/vep_annotation_docker}"
FILE_NAME="${INPUT_VCF_NAME:-chr${CHROMOSOME}_normalized.vcf.gz}"

if [[ "$DX_PROJECT" == "project-XXXXXXXXXXXXXXXXXXXXXXXX" || -z "$DX_PROJECT" ]]; then
    echo "ERROR: Please set DX_PROJECT to your DNAnexus project ID."
    echo "Example: export DX_PROJECT=project-YourProjectId"
    exit 1
fi

echo "=================================================="
echo " AUTO-SETUP FOR CHROMOSOME: $CHROMOSOME"
echo "=================================================="

# ================= 1. SYSTEM INSTALLS (Silent) =================
echo "[1/6] Installing dependencies..."
export DEBIAN_FRONTEND=noninteractive

apt-get update -qq
apt-get install -y -qq nano parallel tabix wget build-essential bcftools > /dev/null

# ================= 2. DOCKER SETUP =================
echo "[2/6] Loading Docker Image..."

# Try loading from project storage first (fastest & avoids DockerHub rate limits)
if dx download -f "${DX_PROJECT}:${DX_VEP_DATA_PATH}/vep_annotation_docker.tar.gz" -o /tmp/vep_docker.tar.gz; then
    echo "      Loading image from tarball..."
    docker load -i /tmp/vep_docker.tar.gz
    rm /tmp/vep_docker.tar.gz
else
    echo "      Tarball not found. Pulling from DockerHub..."
    docker pull "$DOCKER_IMAGE"
fi

# ================= 3. DATA DIRECTORY PREP =================
echo "[3/6] Preparing Data Directory..."
mkdir -p "$VEP_DATA_DIR"
cd "$VEP_DATA_DIR"

# ================= 4. DOWNLOADING REFERENCE DATA =================
echo "[4/6] Downloading Reference Data..."

dx download -f -r "${DX_PROJECT}:${DX_VEP_DATA_PATH}/custom_annotations/" -o .
dx download -f -r "${DX_PROJECT}:${DX_VEP_DATA_PATH}/plugin_data/" -o .

# Fix timestamps for Tabix
find . -name "*.tbi" -exec touch {} \;

# Download Tarballs
dx download -f "${DX_PROJECT}:${DX_VEP_DATA_PATH}/homo_sapiens_vep_115_GRCh38.tar.gz" -o .
dx download -f "${DX_PROJECT}:${DX_VEP_DATA_PATH}/fasta.tar.gz" -o .

# ================= 5. EXTRACTION (Background) =================
echo "[5/6] Extracting files..."
tar -zxvf fasta.tar.gz > /dev/null 2>&1 &
PID1=$!
tar -zxvf homo_sapiens_vep_115_GRCh38.tar.gz > /dev/null 2>&1 &
PID2=$!

# Wait for extraction to finish
wait $PID1 $PID2

# Cleanup
rm fasta.tar.gz homo_sapiens_vep_115_GRCh38.tar.gz

# ================= 6. CHROMOSOME DOWNLOAD =================
echo "[6/6] Downloading Chr${CHROMOSOME} VCF..."

dx download -f "${DX_PROJECT}:${DX_VARIANTS_PATH}/${FILE_NAME}" -o .
dx download -f "${DX_PROJECT}:${DX_VARIANTS_PATH}/${FILE_NAME}.tbi" -o .

echo "=================================================="
echo " SETUP COMPLETE. READY TO RUN VEP."
echo "=================================================="
