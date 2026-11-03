#!/bin/bash
#SBATCH -J igi_catalog
#SBATCH -c 24 --mem=64G -t 12:00:00
#SBATCH --array=1-2
# Stage 1: the designed catalog, one array task per dataset. Deterministic given design.yaml's seed.
# Dominated by netMHCpan; ~1 h per dataset.
#
# IGI_CATALOG_OUT writes a CANDIDATE catalog somewhere else instead of over `catalog/output/`, for the
# same reason IGI_RELEASE exists for the read builders: the committed catalog is what every running arm
# reads, so regenerating it in place both races those readers and destroys the only copy of what they
# were built from. Diff the candidate first, then move it in.
set -euo pipefail
source "${IGI_ENV:?export IGI_ENV=/path/to/jobs/env.sh before submitting}"
d=${DATASETS[$((SLURM_ARRAY_TASK_ID-1))]}
cd "$IGI_REPO/catalog"
O=${IGI_CATALOG_OUT:-output/}
mkdir -p "$O"
python3 -m igi_catalog.designer --design design.yaml --paths "$IGI_PATHS" --dataset "$d" --out "$O"
echo "DONE $d $(date)"
