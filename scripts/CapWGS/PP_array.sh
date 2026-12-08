#!/bin/bash
#SBATCH -J PP_array
#SBATCH -o SLURM_outs/array_outs/%x_%A_%a.out
#SBATCH -c 4
#SBATCH -p short
#SBATCH -t 8:00:00

set -euo pipefail

##########################################################################################################################
# This job performs custom de-multiplexing and standard bioinformatics (trimming, alignment) on chunks of paired fastq's #
##########################################################################################################################

# Activate conda environment for Python scripts (atrandi_demux.py)
eval "$(micromamba shell hook --shell bash)"
micromamba activate spc_genome

mkdir -p SLURM_outs/array_outs

chunk_indices="$1"
genome="$2"
scripts_DIR="$3"
TMP_DIR="$4"
SAMPLE_NAME="$5"
RESULTS_DIR="$6"
DEBUG="${7:-false}"

barcodes="${scripts_DIR}/barcodes"
demux_scr="${scripts_DIR}/scripts/utils/atrandi_demux.py"

chunk=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$chunk_indices")

READ1="${TMP_DIR}/read1_chunk_${chunk}"
READ2="${TMP_DIR}/read2_chunk_${chunk}"

# In debug mode, keep intermediates instead of deleting them.
debug_rm() { [ "$DEBUG" = "true" ] && return 0; rm "$@"; }

# Create preprocessing stats directory
STATS_DIR="${RESULTS_DIR}/preprocessing_stats"
mkdir -p "${STATS_DIR}"

##########################################################################################################################
# Demultiplexing- extract barcode from read2, add to headers, delete reads lacking a legitimate barcode
##########################################################################################################################

python $demux_scr $READ1 $READ2 $barcodes \
  --R1_output "${TMP_DIR}/corr_read1_chunk_${chunk}" \
  --R2_output "${TMP_DIR}/corr_read2_chunk_${chunk}" \
  --gzip False \
  2>&1 | tee "${TMP_DIR}/demux_stats_chunk_${chunk}.txt"

#delete uncorrected fastqs
debug_rm $READ1 $READ2

##########################################################################################################################
# Trimming
##########################################################################################################################

# Reset read1 and read2 to corrected version
READ1="${TMP_DIR}/corr_read1_chunk_${chunk}"
READ2="${TMP_DIR}/corr_read2_chunk_${chunk}"

module load cutadapt/4.1-GCCcore-11.2.0 Trim_Galore/0.6.7-GCCcore-11.2.0

trim_galore --paired --cores 4 -o "${TMP_DIR}" --illumina --gzip "${READ1}" "${READ2}" \
  2>&1 | tee "${TMP_DIR}/trimming_stats_chunk_${chunk}.txt"

module unload cutadapt/4.1-GCCcore-11.2.0 Trim_Galore/0.6.7-GCCcore-11.2.0

# Delete untrimmed fastqs
debug_rm $READ1 $READ2

##########################################################################################################################
# Alignment
##########################################################################################################################

# Reset read1 and read2 to trimmed version
READ1="${TMP_DIR}/corr_read1_chunk_${chunk}_val_1.fq.gz"
READ2="${TMP_DIR}/corr_read2_chunk_${chunk}_val_2.fq.gz"

module load BWA

# Construct BWA index path - flexible for any genome
if [ -f "${genome}" ]; then
    # genome is a FASTA file path
    GENOME_DIR=$(dirname "${genome}")
    GENOME_BASE=$(basename "${genome}")

    # Try to find BWA index in BWAIndex subdirectory first, then same directory
    # Check for both 64-bit (.64 suffix) and standard indexes
    if [ -f "${GENOME_DIR}/BWAIndex/${GENOME_BASE}.64.amb" ]; then
        BWA_INDEX="${GENOME_DIR}/BWAIndex/${GENOME_BASE}.64"
    elif [ -f "${GENOME_DIR}/BWAIndex/${GENOME_BASE}.amb" ]; then
        BWA_INDEX="${GENOME_DIR}/BWAIndex/${GENOME_BASE}"
    elif [ -f "${GENOME_DIR}/${GENOME_BASE}.64.amb" ]; then
        BWA_INDEX="${GENOME_DIR}/${GENOME_BASE}.64"
    elif [ -f "${GENOME_DIR}/${GENOME_BASE}.amb" ]; then
        BWA_INDEX="${GENOME_DIR}/${GENOME_BASE}"
    else
        echo "Error: Could not find BWA index for ${genome}"
        echo "Tried:"
        echo "  ${GENOME_DIR}/BWAIndex/${GENOME_BASE}.64"
        echo "  ${GENOME_DIR}/BWAIndex/${GENOME_BASE}"
        echo "  ${GENOME_DIR}/${GENOME_BASE}.64"
        echo "  ${GENOME_DIR}/${GENOME_BASE}"
        exit 1
    fi
elif [ -d "${genome}" ]; then
    # genome is a directory, look for index files in expected locations
    if [ -f "${genome}/BWAIndex/genome.fa.amb" ]; then
        # UCSC iGenomes structure
        BWA_INDEX="${genome}/BWAIndex/genome.fa"
    elif [ -f "${genome}/BWAIndex/Homo_sapiens_assembly38.fasta.64.amb" ]; then
        # GATK bundle structure
        BWA_INDEX="${genome}/BWAIndex/Homo_sapiens_assembly38.fasta.64"
    elif [ -f "${genome}/genome.fa.amb" ]; then
        # UCSC genome.fa in root directory
        BWA_INDEX="${genome}/genome.fa"
    else
        # Search for any .fa or .fna file with BWA index (.amb file)
        found=false

        # Check BWAIndex subdirectory for .fa files
        for fasta in "${genome}/BWAIndex/"*.fa; do
            if [ -f "${fasta}.amb" ]; then
                BWA_INDEX="${fasta}"
                found=true
                break
            fi
        done

        # Check BWAIndex subdirectory for .fna files
        if [ "$found" = false ]; then
            for fasta in "${genome}/BWAIndex/"*.fna; do
                if [ -f "${fasta}.amb" ]; then
                    BWA_INDEX="${fasta}"
                    found=true
                    break
                fi
            done
        fi

        # Check root directory for .fa files
        if [ "$found" = false ]; then
            for fasta in "${genome}/"*.fa; do
                if [ -f "${fasta}.amb" ]; then
                    BWA_INDEX="${fasta}"
                    found=true
                    break
                fi
            done
        fi

        # Check root directory for .fna files
        if [ "$found" = false ]; then
            for fasta in "${genome}/"*.fna; do
                if [ -f "${fasta}.amb" ]; then
                    BWA_INDEX="${fasta}"
                    found=true
                    break
                fi
            done
        fi

        if [ "$found" = false ]; then
            echo "Error: Could not find BWA index in directory ${genome}"
            echo "Tried:"
            echo "  ${genome}/BWAIndex/genome.fa"
            echo "  ${genome}/BWAIndex/Homo_sapiens_assembly38.fasta.64"
            echo "  ${genome}/genome.fa"
            echo "  ${genome}/BWAIndex/*.fa (with .amb index)"
            echo "  ${genome}/BWAIndex/*.fna (with .amb index)"
            echo "  ${genome}/*.fa (with .amb index)"
            echo "  ${genome}/*.fna (with .amb index)"
            exit 1
        fi
    fi
else
    echo "Error: Genome parameter is neither a file nor directory: ${genome}"
    exit 1
fi

# Output file name
SAM_FILE="${TMP_DIR}/${chunk}.sam"

echo "Aligning with BWA-MEM"
# Add read group for GATK compatibility (use default -c 500; -c 1 drops ~18% of uniquely mappable reads)
RG="@RG\tID:${SAMPLE_NAME}\tSM:${SAMPLE_NAME}\tPL:ILLUMINA\tLB:${SAMPLE_NAME}"
bwa mem -t 4 -C -R "${RG}" -o "${SAM_FILE}" "${BWA_INDEX}" "${READ1}" "${READ2}" \
  2> >(tee "${TMP_DIR}/bwa_stats_chunk_${chunk}.txt" >&2)

# Delete fastq's
debug_rm "${READ1}" "${READ2}"

##########################################################################################################################
# Save preprocessing stats as structured JSON
##########################################################################################################################

python3 "${scripts_DIR}/scripts/CapWGS/save_chunk_stats.py" \
  --chunk-id "${chunk}" \
  --sample-name "${SAMPLE_NAME}" \
  --reference-genome "${genome}" \
  --demux-log "${TMP_DIR}/demux_stats_chunk_${chunk}.txt" \
  --trimming-log "${TMP_DIR}/trimming_stats_chunk_${chunk}.txt" \
  --bwa-log "${TMP_DIR}/bwa_stats_chunk_${chunk}.txt" \
  --output "${STATS_DIR}/chunk_${chunk}.json" || echo "Warning: Failed to save chunk stats (non-fatal)"

# Clean up stats temp files
if [ "$DEBUG" != "true" ]; then
    rm -f "${TMP_DIR}/demux_stats_chunk_${chunk}.txt" \
          "${TMP_DIR}/trimming_stats_chunk_${chunk}.txt" \
          "${TMP_DIR}/bwa_stats_chunk_${chunk}.txt"
fi
