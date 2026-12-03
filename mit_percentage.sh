#!/bin/bash
#SBATCH -p pascal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64gb
#SBATCH --time=12:00:00
#SBATCH -J seq_align
#SBATCH --export=ALL
#SBATCH --mail-type=FAIL,BEGIN,END
#SBATCH -o logs/slurm-%j.out
#SBATCH -e logs/slurm-%j.err
# NOTE: #SBATCH lines cannot use shell variables. Logs go to ./logs/ relative to
# the directory you submit from; create it first (mkdir -p logs), or override
# with: sbatch -o /path/slurm-%j.out -e /path/slurm-%j.err mit_percentage.sh

## =============================================================================
## mit_percentage.sh — align paired-end FASTQs to a NUMT-masked mm10 genome and
## report the percentage of reads mapping to chrM per sample.
##
## Usage:
##   sbatch mit_percentage.sh
##   FASTQ_DIR=/path/fastqs OUT_DIR=/path/out BOWTIE_INDEX=/path/mm10_masked sbatch mit_percentage.sh
##
## Expects FASTQs named <sample>.R1.fastq.gz / <sample>.R2.fastq.gz
## =============================================================================

## ---- User-configurable settings (override via environment variables) --------
BOWTIE_INDEX="${BOWTIE_INDEX:-/suffolk/WorkGenomicsH/spb54/reference_genomes/bowtie/mm10_masked/mm10_masked}"
OUT_DIR="${OUT_DIR:-/suffolk/RawGenomicsC/cdr42/shareseq/FP_QC6}"
FASTQ_DIR="${FASTQ_DIR:-${OUT_DIR}/fastqs}"
SAM_OUT="${SAM_OUT:-${OUT_DIR}/genome_sam}"
BAM_OUT="${BAM_OUT:-${OUT_DIR}/genome_bam}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
CONDA_ENV="${CONDA_ENV:-seq_align}"

## ---- Environment -------------------------------------------------------------
source "$(conda info --base)/etc/profile.d/conda.sh"
conda deactivate
conda activate "$CONDA_ENV"
conda list

module load samtools   # cluster-specific; remove if samtools is in the conda env

mkdir -p "$SAM_OUT" "$BAM_OUT"


# Get the list of sample names from the FASTQ files (<sample>.R1.fastq.gz)
shopt -s nullglob
samples=()
for fq in "${FASTQ_DIR}"/*.R1.fastq.gz; do
    sample_name=$(basename "$fq")            # Get filename from path
    sample_name=${sample_name%.R1.fastq.gz}  # Remove suffix
    samples+=("$sample_name")                # Append to array
done

if [ ${#samples[@]} -eq 0 ]; then
    echo "No *.R1.fastq.gz files found in ${FASTQ_DIR}" >&2
    exit 1
fi

# Align to nuclear genome
for sample in "${samples[@]}"; do
    bowtie2 -x "$BOWTIE_INDEX" \
        -1 "${FASTQ_DIR}/${sample}.R1.fastq.gz" \
        -2 "${FASTQ_DIR}/${sample}.R2.fastq.gz" \
        --threads "$THREADS" \
        -S "${SAM_OUT}/${sample}_genome.sam"
done


# Convert SAM to BAM, sort, index, and count reads
counts_file="${OUT_DIR}/mt_read_counts.tsv"   # read by figures.R
echo -e "Sample\tTotal_Reads\tMT_Reads\tMT_Percentage" > "$counts_file"
for sample in "${samples[@]}"; do
    # Convert and sort nuclear alignment
    samtools view -bS "${SAM_OUT}/${sample}_genome.sam" | samtools sort -o "${BAM_OUT}/${sample}_genome.sorted.bam"
    samtools index "${BAM_OUT}/${sample}_genome.sorted.bam"

    # Count reads
    total_reads=$(samtools view -c "${BAM_OUT}/${sample}_genome.sorted.bam")
    mt_reads=$(samtools idxstats "${BAM_OUT}/${sample}_genome.sorted.bam" | grep -i "chrM" | cut -f3)

    # Calculate percentage (avoid division by zero)
    if [ "$total_reads" -gt 0 ]; then
        percent_mt=$(awk "BEGIN {print ($mt_reads/$total_reads)*100}")
    else
        percent_mt=0
    fi

    # Save to file
    echo -e "${sample}\t${total_reads}\t${mt_reads}\t${percent_mt}%" >> "$counts_file"
done

echo "Done. See: $counts_file"
