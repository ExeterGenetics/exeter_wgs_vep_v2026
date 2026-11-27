# VEP Annotation and Regenie Mask Pipeline for Large-Scale WGS

This repository provides a containerized environment using **VEP v115** and a complete suite of scripts to process, annotate, and generate Regenie burden test masks for large-scale whole-genome sequencing (WGS) datasets.

### Key Updates in this Version
* **VEP Version:** Updated to **v115**.
* **Specialized Scores:**
    * **PromoterAI:** Integration of PromoterAI TSS500 scores.
    * **SpliceAI 500bp:** Inclusion of SpliceAI scores for variants within 1kb of MANE splice junctions.
    * **CADD Indels:** Optional support for precomputed CADD indel scores via the `CADD_INDEL_FILE` environment variable (defaults to whole-genome SNVs only).
* **Constraint Scores:** Corrected bugs in constraint score annotation.
* **ClinVar:** Updated to the latest release (2025) with additional information columns including `CLNSIG`, `CLNDN`, and `CLNSIGCONF`.
* **Workflow:** Integrated Regenie mask creation and **automatic mask splitting**.

---

## 1. Pipeline Overview

The pipeline is designed to run on **DNAnexus** but can be adapted for any environment with Docker and `bcftools`.

### Core Components
| Script | Description |
| :--- | :--- |
| `run_pipeline.sh` | The master orchestrator. It runs setup, VEP annotation, mask creation, **splits masks into functional categories**, and renames outputs for downstream compatibility. |
| `setup_instance.sh` | Automates the DNAnexus environment setup, including dependency installation and reference data downloads from your configured project storage. |
| `setup_instance_minimal.sh` | Minimal dependency installer (`bcftools`, `tabix`, `parallel`, etc.) without data downloads. |
| `vep_annotation_and_post_processing.sh` | Runs the VEP Docker container and performs post-processing to match transcripts for SpliceAI500 and PromoterAI scores. |
| `vep_to_regenie_mask_creator.sh` | Converts VEP annotations into grouped masks and setlists compatible with Regenie. |
| `mask_masher.py` | A Python helper that maps individual annotations to specific mask definitions based on the `mask_master` file. |

### Utility & Setup Scripts
| Script | Description |
| :--- | :--- |
| `merging_splitting_normalising_tagging.sh` | A generic utility script to merge variant site lists from multiple studies (`STUDY_1`, `STUDY_2`, etc.) into a normalized, multi-allelic-split, `STUDIES`-tagged VCF. |
| `get_vep_data_wget.sh` / `get_vep_data_gsutil.sh` | Scripts to download the ~250GB of VEP cache and plugin data from Google Cloud Storage for public/local use. |
| `extract_mane_select_variants.sh` | Splits processed VEP annotations into per-gene files restricted to MANE Select transcripts. |
| `fixing_spliceAI500.sh` | Utility script to clear SpliceAI500 annotations on non-SNV variants across processed chromosome files. |

---

## 2. Setup & Data Dependencies

Before running the pipeline, reference data (cache, fasta, plugins, and custom annotations) must be available.

**For Public/Local Users:**
Scripts are provided to fetch these from Google Cloud Storage:

```bash
# To download data using wget:
bash get_vep_data_wget.sh

# Or using gsutil:
bash get_vep_data_gsutil.sh
```

**For DNAnexus Users:**
The `setup_instance.sh` and `run_pipeline.sh` scripts can pull reference data and upload results using your own DNAnexus project via environment variables:

```bash
export DX_PROJECT="project-YourProjectId"
export DX_VEP_DATA_PATH="/path/to/vep_data_files"
export DX_VARIANTS_PATH="/path/to/variants"
export DX_UPLOAD_PATH="/path/to/vep_annotations_output"
```

Optionally, to include precomputed CADD indel scores in addition to whole-genome SNVs, place the tabix-indexed file in `vep_data/plugin_data/` and set:

```bash
export CADD_INDEL_FILE="your_cadd_indels.tsv.gz"
```

---

## 3. Usage Instructions

### Step 1: Input Requirements (Mandatory)
The pipeline requires a bgzipped and tabix-indexed VCF site list (`chr<CHROM>_normalized.vcf.gz` by default, or override with `INPUT_VCF_NAME`) as input. Users must ensure their input VCF is:
* **Split & Normalized:** Multi-allelic variants must be split into biallelic records and normalized to the GRCh38 reference genome.
* **Formatted:** The VCF must include standard columns: `CHROM`, `POS`, `ID`, `REF`, and `ALT` (with `ID` formatted as `CHR:POS:REF:ALT`).
* **Optionally Study-Tagged:** If combining multiple studies, `merging_splitting_normalising_tagging.sh` can be configured with your study names and paths to produce a normalized VCF with a `STUDIES` INFO tag.

### Step 2: Running the Pipeline
The master script handles the entire workflow for a specified chromosome:

```bash
# Usage: bash run_pipeline.sh <CHROMOSOME>
bash run_pipeline.sh 21
```

This script will sequentially:
1. **Initialize** the instance and download reference data.
2. **Annotate** variants using the VEP v115 Docker container with specialized plugins.
3. **Post-process** VEP output to ensure transcript consistency for SpliceAI500 and PromoterAI.
4. **Generate Regenie Masks** using `vep_to_regenie_mask_creator.sh` and `mask_masher.py`.
5. **Split & Format Outputs:** Automatically splits masks and annotations into three distinct functional categories (Regulatory, Coding/Proximal, UTR) and renames the final setlist.
6. **Upload** all final results to the configured DNAnexus project path.

### Important Notes
* **Optional Study Origin Column:** By default, `vep_annotation_and_post_processing.sh` does not append a `--custom ...SOURCE,vcf,exact,0,STUDIES` flag. If your input VCF carries a `STUDIES` INFO field and you wish to retain it in the VEP output, append that `--custom` flag as the final VEP argument (appending it last preserves all downstream column indices).
* **Jarvis Scores:** Jarvis score files are chromosome-specific. Note that **no Jarvis files exist for chromosomes X, Y, or MT**.
* **Parallelization:** You can amend the number of VEP forks via `VEP_FORKS` (default: `60`) depending on available CPU cores.
* **Instance Type:** On DNAnexus, a high-CPU SSD worker such as `mem1_ssd1_v2_x72` (with `--fork 60`–`70`) is recommended for large-scale WGS datasets.

---

## 4. Mask Generation & Output Splitting

The pipeline transforms raw VEP annotations into functional groups (e.g., `hc_lof`, `missense_high_am_cadd`, `combined_damaging_lof`) based on the `mask_master` definition file.

### Primary Outputs
The pipeline uploads the following files to the configured output directory:

#### 1. Final Regenie Setlist
* **Filename:** `set_list_chr<CHROM>.txt.gz`
* **Description:** The formatted setlist containing variant groupings by Gene/Unit, ready for Regenie burden testing (renamed from `chr*_FINAL_Regenie.setlist.gz`).

#### 2. Split Mask & Annotation Files
To facilitate modular analysis, the pipeline automatically splits the master annotation files into three categories:

| Category | Mask File | Annotation File | Content Description |
| :--- | :--- | :--- | :--- |
| **1. Regulatory** | `masks_1_chr_<CHROM>.gz` | `annotations_regulatory_chr<CHROM>.gz` | Contains regulatory, PhastCons, Constrained regions, and mature miRNA coding variants. |
| **2. Coding/Proximal** | `masks_2_chr_<CHROM>.gz` | `annotations_coding_proximal_chr<CHROM>.gz` | Contains Coding and Proximal variants (excluding UTR/Upstream). |
| **3. UTR/Upstream** | `masks_3_chr_<CHROM>.gz` | `annotations_utr_chr<CHROM>.gz` | Contains 5'/3' UTR and Upstream gene variants. |

#### 3. Raw Combined Files (Archive)
* `*_ALL_combined_masks_WGS_annotations.annotations.gz`: The master file containing all annotations before splitting.
* `*_ALL_combined_masks_WGS_annotations.setlist.gz`: The intermediate setlist.
* `*_PROCESSED_masks.txt.gz`: The Python-generated master mask definitions.

---

## 5. Credits
This framework was originally developed by **Andy Wood** at the University of Exeter.

Significant updates to this version, including the implementation of VEP v115, automated study tagging, CADD indels, transcript-aware post-processing, and mask splitting logic were led by **Mike Weedon**, **Gareth Hawkes**, **Kartik Chundru**, **Caroline Wright**, **Harry Wright** and **Robin Beaumont** (Exeter Team, 2025).
