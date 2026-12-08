#!/bin/bash
#SBATCH -J gatk_jc_dispatch
#SBATCH -o SLURM_outs/%x_%j.out
#SBATCH -c 1
#SBATCH --mem=2G
#SBATCH -t 10

##########################################################################################################################
# After interval generation completes, read the actual interval count and submit the
# GATK GenomicsDBImport -> GenotypeGVCFs -> merge job chain with the exact array size.
#
# Mirrors bcftools_joint_calling_parallel_dispatch.sh so SplitIntervals producing fewer
# bins than SCATTER_COUNT never leaves empty-line failed array tasks blocking afterok.
##########################################################################################################################

set -euo pipefail

SCRIPTS_DIR="$1"
ALIGNED_DIR="$2"
GENOMICSDB_DIR="$3"
SAMPLE_MAP="$4"
REFERENCE_GENOME="$5"
PER_INTERVAL_DIR="$6"
INTERVAL_LIST="$7"
FINAL_VCF="$8"

if [ ! -f "${INTERVAL_LIST}" ]; then
    echo "ERROR: Interval list not found: ${INTERVAL_LIST}"
    exit 1
fi

n_intervals=$(wc -l < "${INTERVAL_LIST}")
if [ "${n_intervals}" -eq 0 ]; then
    echo "ERROR: Interval list is empty: ${INTERVAL_LIST}"
    exit 1
fi

echo "============================================"
echo "Dispatching GATK GenomicsDB + GenotypeGVCFs + merge"
echo "============================================"
echo "Intervals produced: ${n_intervals}"
echo ""

mkdir -p "${GENOMICSDB_DIR}" "${PER_INTERVAL_DIR}"

genomicsdb_array_ID=$(sbatch --parsable \
    --array=1-${n_intervals} \
    "${SCRIPTS_DIR}/scripts/CapWGS/gatk_genomicsdb_import_array.sh" \
    "${ALIGNED_DIR}" \
    "${GENOMICSDB_DIR}" \
    "${SAMPLE_MAP}" \
    "${REFERENCE_GENOME}" \
    "${INTERVAL_LIST}")

echo "GenomicsDB import array submitted: ${genomicsdb_array_ID} (1-${n_intervals})"

jc_array_ID=$(sbatch --parsable \
    --dependency=afterok:${genomicsdb_array_ID} \
    --array=1-${n_intervals} \
    "${SCRIPTS_DIR}/scripts/CapWGS/gatk_joint_calling_parallel_array.sh" \
    "${GENOMICSDB_DIR}" \
    "${PER_INTERVAL_DIR}" \
    "${REFERENCE_GENOME}" \
    "${INTERVAL_LIST}")

echo "GenotypeGVCFs array submitted: ${jc_array_ID} (1-${n_intervals})"

merge_job_ID=$(sbatch --parsable \
    --dependency=afterok:${jc_array_ID} \
    "${SCRIPTS_DIR}/scripts/CapWGS/gatk_joint_calling_parallel_merge.sh" \
    "${PER_INTERVAL_DIR}" \
    "${FINAL_VCF}" \
    "${INTERVAL_LIST}")

echo "Merge VCFs job submitted: ${merge_job_ID}"
echo ""
echo "Final VCF: ${FINAL_VCF}"
