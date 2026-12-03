#!/bin/bash
#SBATCH -p pascal
#SBATCH --ntasks=1
#SBATCH --mem=64gb
#SBATCH --time=12:00:00
#SBATCH -J seq_align
#SBATCH --export=ALL
#SBATCH --mail-type=FAIL,BEGIN,END
#SBATCH -o logs/slurm-%j.out
#SBATCH -e logs/slurm-%j.err
# NOTE: #SBATCH lines cannot use shell variables. Logs go to ./logs/ relative to
# the directory you submit from; create it first (mkdir -p logs), or override
# with: sbatch -o /path/slurm-%j.out -e /path/slurm-%j.err find_coverage.sh

## =============================================================================
## find_coverage.sh — per-BAM mapping, duplication and coverage summary
##
## Usage:
##   sbatch find_coverage.sh
##   BAM_DIR=/path/to/BAM OUT_DIR=/path/to/coverage sbatch find_coverage.sh
## =============================================================================

## ---- User-configurable settings (override via environment variables) --------
BAM_DIR="${BAM_DIR:-/suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/BAM}"
OUT_DIR="${OUT_DIR:-/suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/coverage}"
PICARD_JAR="${PICARD_JAR:-/usr/mbu/software/picard/picard-2.26.2/picard.jar}"
CONDA_ENV="${CONDA_ENV:-seq_align}"

## ---- Environment -------------------------------------------------------------
source "$(conda info --base)/etc/profile.d/conda.sh"
conda deactivate
conda activate "$CONDA_ENV"
conda list

module load samtools   # cluster-specific; remove if samtools is in the conda env

mkdir -p "$OUT_DIR"

# Output CSV file
output="${OUT_DIR}/bam_summary.csv"
echo "Sample,Total_Reads,Mapped_Reads,Percent_Mapped,Percent_Duplicates,Estimated_Library_Size,Mean_Coverage,Percent_Bases_Covered" > "$output"

for bam in "${BAM_DIR}"/*.bam; do
    sample=$(basename "$bam" .bam)
    echo "Processing $sample..."

    ## 1. samtools flagstat (only once)
    flagstat_output=$(samtools flagstat "$bam")
    total_reads=$(echo "$flagstat_output" | grep "in total" | awk '{print $1}')
    mapped_reads=$(echo "$flagstat_output" | grep "mapped (" | head -n 1 | awk '{print $1}')
    percent_mapped=$(echo "$flagstat_output" | grep "mapped (" | head -n 1 | awk -F '[()%]' '{print $2}')

    ## 2. Picard MarkDuplicates
    picard_output="${OUT_DIR}/${sample}_metrics.txt"
    java -jar "$PICARD_JAR" MarkDuplicates \
        I="$bam" O=/dev/null M="$picard_output" REMOVE_DUPLICATES=false \
        ASSUME_SORTED=true VALIDATION_STRINGENCY=SILENT

    percent_duplicates=$(grep -v '^#' "$picard_output" | tail -1 | awk '{printf "%.2f", $9 * 100}')
    estimated_library_size=$(grep -v '^#' "$picard_output" | tail -1 | awk '{print $10}')

    ## 3. samtools coverage
    coverage_file="${OUT_DIR}/${sample}_coverage.txt"
    samtools coverage "$bam" > "$coverage_file"
    mean_coverage=$(grep "^all" "$coverage_file" | awk '{print $6}')
    percent_bases_covered=$(grep "^all" "$coverage_file" | awk '{print $8}')

    ## 4. Append to CSV
    echo "$sample,$total_reads,$mapped_reads,$percent_mapped,$percent_duplicates,$estimated_library_size,$mean_coverage,$percent_bases_covered" >> "$output"
done

echo "Summary complete. See: $output"
