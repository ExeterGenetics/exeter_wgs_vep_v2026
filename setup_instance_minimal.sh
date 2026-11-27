#!/bin/bash

# ================= 1. SYSTEM INSTALLS (Silent) =================
echo "Installing dependencies..."
export DEBIAN_FRONTEND=noninteractive

apt-get update -qq
apt-get install -y -qq nano parallel tabix wget build-essential bcftools > /dev/null

echo "=================================================="
echo " SETUP COMPLETE."
echo "=================================================="
