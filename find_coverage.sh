#!/bin/sh
#SBATCH -p pascal
#SBATCH --ntasks=1
#SBATCH --mem=64gb
#SBATCH --time=12:00:00
#SBATCH -J seq_align
#SBATCH --export=ALL
#SBATCH --mail-type=FAIL,BEGIN,END

#SBATCH -o /suffolk/WorkGenomics/cdr42/shareseq/logs/slurm-%j.out
#SBATCH -e /suffolk/WorkGenomics/cdr42/shareseq/logs/slurm-%j.err

conda deactivate

conda activate seq_align
conda list

module load samtools

BAM="/suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/BAM"
OUT="/suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/coverage"

# Output CSV file
output=${OUT}/"bam_summary.csv"
echo "Sample,Total_Reads,Mapped_Reads,Percent_Mapped,Percent_Duplicates,Estimated_Library_Size,Mean_Coverage,Percent_Bases_Covered" > "$output"

for bam in ${BAM}/*.bam; do
    sample=$(basename "$bam" .bam)
    echo "Processing $sample..."

    ## 1. samtools flagstat (only once)
    flagstat_output=$(samtools flagstat "$bam")
    total_reads=$(echo "$flagstat_output" | grep "in total" | awk '{print $1}')
    mapped_reads=$(echo "$flagstat_output" | grep "mapped (" | head -n 1 | awk '{print $1}')
    percent_mapped=$(echo "$flagstat_output" | grep "mapped (" | head -n 1 | awk -F '[()%]' '{print $2}')

    ## 2. Picard MarkDuplicates
    picard_output="${OUT}/${sample}_metrics.txt"
    java -jar /usr/mbu/software/picard/picard-2.26.2/picard.jar MarkDuplicates \
        I="$bam" O=/dev/null M="$picard_output" REMOVE_DUPLICATES=false \
        ASSUME_SORTED=true VALIDATION_STRINGENCY=SILENT

    percent_duplicates=$(grep -v '^#' "$picard_output" | tail -1 | awk '{printf "%.2f", $9 * 100}')
    estimated_library_size=$(grep -v '^#' "$picard_output" | tail -1 | awk '{print $10}')

    ## 3. samtools coverage
    coverage_file="${OUT}/${sample}_coverage.txt"
    samtools coverage "$bam" > "$coverage_file"
    mean_coverage=$(grep "^all" "$coverage_file" | awk '{print $6}')
    percent_bases_covered=$(grep "^all" "$coverage_file" | awk '{print $8}')

    ## 4. Append to CSV
    echo "$sample,$total_reads,$mapped_reads,$percent_mapped,$percent_duplicates,$estimated_library_size,$mean_coverage,$percent_bases_covered" >> "$output"
done

echo "✅ Summary complete! See: $output"
