#!/bin/sh
#SBATCH -p pascal
#SBATCH --ntasks=1
#SBATCH --mem=64gb
#SBATCH --time=12:00:00
#SBATCH -J seq_align
#SBATCH --export=ALL
#SBATCH --mail-type=FAIL,BEGIN,END

#SBATCH -o /suffolk/WorkGenomics/cdr42/eqtl/logs/slurm-%j.out
#SBATCH -e /suffolk/WorkGenomics/cdr42/eqtl/logs/slurm-%j.err

conda deactivate

conda activate seq_align
conda list

module load samtools

MASKED_REF="/suffolk/WorkGenomicsH/spb54/reference_genomes/bowtie/mm10_masked"
FASTQS="/suffolk/WorkGenomics/cdr42/HW_deletions/fastqs/uncombined/mouse"
SAM_OUT="/suffolk/WorkGenomics/cdr42/HW_deletions/reanalysis_sam"
BAM_OUT="/suffolk/WorkGenomics/cdr42/HW_deletions/reanalysis_bam"
mkdir -p "$SAM_OUT" "$BAM_OUT"



# Get the list of sample names from the FASTQ files (assuming they follow *_R1_001.fastq.gz)
samples=()
for fq in ${FASTQS}/*.R1.fastq.gz; do
    sample_name=$(basename "$fq")  # Get filename from path
    sample_name=${sample_name%.R1.fastq.gz}  # Remove suffix
    samples+=("$sample_name")  # Append to array
done

# Align to nuclear genome
for sample in "${samples[@]}"; do
    bowtie2 -x ${MASKED_REF}/mm10_masked \
        -1 ${FASTQS}/${sample}.R1.fastq.gz \
        -2 ${FASTQS}/${sample}.R2.fastq.gz \
        --threads 8 \
        -S ${SAM_OUT}/${sample}_genome.sam
done


# Convert SAM to BAM, sort, index, and count reads
echo -e "Sample\tTotal_Reads\tMT_Reads\tMT_Percentage" > ${BAM_OUT}/mt_read_counts.tsv
for sample in "${samples[@]}"; do
    # Convert and sort nuclear alignment
    samtools view -bS ${SAM_OUT}/${sample}_genome.sam | samtools sort -o ${BAM_OUT}/${sample}_genome.sorted.bam
    samtools index ${BAM_OUT}/${sample}_genome.sorted.bam


    # Count reads
    total_reads=$(samtools view -c ${BAM_OUT}/${sample}_genome.sorted.bam)
    mt_reads=$(samtools idxstats ${BAM_OUT}/${sample}_genome.sorted.bam | grep -i "chrM" | cut -f3)


    # Calculate percentage (avoid division by zero)
    if [ "$total_reads" -gt 0 ]; then
        percent_mt=$(awk "BEGIN {print ($mt_reads/$total_reads)*100}")
    else
        percent_mt=0
    fi

    # Save to file
    echo -e "${sample}\t${total_reads}\t${mt_reads}\t${percent_mt}%" >> ${BAM_OUT}/mt_read_counts.tsv
done
