library(ggplot2)
library(reshape2)
library(readr)
library(tidyr)
library(tidyverse)


mit_percentage <- read_tsv("~/Mount/Suffolk/RawGenomicsC/cdr42/shareseq/FP_QC6/mt_read_counts.tsv")
mit_percentage$MT_Percentage <- substr(mit_percentage$MT_Percentage, 1, nchar(mit_percentage$MT_Percentage)-1)
mit_percentage$Sample[c(1:8, 11)] <- substr(mit_percentage$Sample[c(1:8, 11)], 1, nchar(mit_percentage$Sample[c(1:8, 11)])-4)
mit_percentage$Sample[c(9, 10, 12:16)] <- substr(mit_percentage$Sample[c(9, 10, 12:16)], 1, nchar(mit_percentage$Sample[c(9, 10, 12:16)])-5)

mit_percentage$replicate <- as.character(rep(c(1,2), 8))


hw_1_results <- c("F1N1", 408904,	33518,	8.19703, 1)
hw_2_results <- c("F1N1", 684644,	137945,	20.148, 2)
hw_3_results <- c("F1N1", 765444,	151579, 19.8028, 3)

mit_percentage <- rbind(mit_percentage, hw_1_results, hw_2_results, hw_3_results)
mit_percentage$MT_Percentage <- as.numeric(mit_percentage$MT_Percentage)
mit_percentage$MT_Reads <- as.numeric(mit_percentage$MT_Reads)



pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/MT Reads Percentage.pdf")
ggplot(mit_percentage, aes(x = Sample, y = MT_Percentage, fill = replicate)) + 
  geom_bar(stat = "identity", position = position_dodge(width = 0.9)) + 
  theme_classic() + 
  ylab("MT Reads %") + 
  xlab("Condition") +
  theme(axis.text.x = element_text(size = 12, face = "bold", angle = 45, hjust = 1),
        axis.title = element_text(size = 14, face = "bold"))
dev.off()

pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/MT Reads Sum.pdf")

ggplot(mit_percentage, aes(x = Sample, y = MT_Reads, fill = replicate)) + 
  geom_bar(stat = "identity", position = position_dodge(width = 0.9)) + 
  theme_classic() + 
  ylab("Total MT Reads ") + 
  xlab("Condition") +
  theme(axis.text.x = element_text(size = 12, face = "bold", angle = 45, hjust = 1),
        axis.title = element_text(size = 14, face = "bold"))+ 
  geom_vline(xintercept = 1.5, linetype = 2)
dev.off()

colnames(mit_percentage) <- c("Condition", "Total_Reads", "MT_Reads", "MT_Percentage", "replicate")
# Ensure that replicate columns are of the same type
fp6_df$replicate <- as.character(rep(c("1", "2"), 8))
mit_percentage$replicate <- as.character(mit_percentage$replicate)

mit_summary <- mit_percentage %>%
  filter(Condition != "F1N1") %>%
  mutate(
    Condition = case_when(
      Condition == "FDA"  ~ "0.01% digitonin\n+ 5 ng/µl alamethicin",
      Condition == "FDT"  ~ "0.01% digitonin\n+ 0.1% Triton X1000",
      Condition == "FN1"  ~ "0.1% NP40",
      Condition == "FN3"  ~ "0.3% NP40",
      Condition == "MDA"  ~ "0.01% digitonin\n+ 5 ng/µl alamethicin ",
      Condition == "MDT"  ~ "0.01% digitonin\n+ 0.1% Triton X1000 ",
      Condition == "MN1"  ~ "0.1% NP40 ",
      Condition == "MN3"  ~ "0.3% NP40 ",
      TRUE ~ Condition
    ),
    # ✅ Order the bars manually in a logical sequence
    Condition = factor(Condition, levels = c(
      "0.01% digitonin\n+ 5 ng/µl alamethicin",
      "0.01% digitonin\n+ 0.1% Triton X1000",
      "0.1% NP40",
      "0.3% NP40",
      "0.01% digitonin\n+ 5 ng/µl alamethicin ",
      "0.01% digitonin\n+ 0.1% Triton X1000 ",
      "0.1% NP40 ",
      "0.3% NP40 "
    ))
  ) %>%
  group_by(Condition) %>%
  summarise(
    n = sum(!is.na(MT_Percentage)),
    mean_MT_Percentage = mean(MT_Percentage, na.rm = TRUE),
    sem_MT_Percentage  = sd(MT_Percentage, na.rm = TRUE) / sqrt(n),
    mean_MT_Reads = mean(MT_Reads, na.rm = TRUE),
    sem_MT_Reads  = sd(MT_Reads, na.rm = TRUE) / sqrt(n)
  )

pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/MT_Reads_Percentage_byCondition.pdf", height = 6.5, width = 8)
ggplot(mit_summary, aes(x = Condition, y = mean_MT_Percentage, fill = Condition)) +
  geom_col(fill = "white", color = "black") +
  geom_errorbar(aes(
    ymin = mean_MT_Percentage - sem_MT_Percentage,
    ymax = mean_MT_Percentage + sem_MT_Percentage
  ),
  width = 0.2) +
  theme_classic() +
  ylab("Mean MT Reads % (± SEM)") + 
  xlab("Condition") +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 12, face = "bold", angle = 45, hjust = 1),
    axis.title = element_text(size = 14, face = "bold")
  )

dev.off()






# Merge the dataframes on Condition and replicate
fp6_df <- merge(fp6_df, mit_percentage[, c("Condition", "replicate", "MT_Reads", "MT_Percentage")], 
                by = c("Condition", "replicate"), all.x = TRUE)

# Print the updated dataframe
print(fp6_df)

fp6_df$MT_calc_sum <- (fp6_df$MT_Percentage/100) * fp6_df$atac_fragments_per_cell

ggplot(fp6_df, aes(x = Condition, y = MT_calc_sum, fill = replicate)) + 
  geom_bar(stat = "identity", position = position_dodge(width = 0.9)) + 
  theme_classic() + 
  ylab("Total MT Reads ") + 
  xlab("Condition") +
  theme(axis.text.x = element_text(size = 12, face = "bold", angle = 45, hjust = 1),
        axis.title = element_text(size = 14, face = "bold"))

# Depth at saturation plot
saturated_df <- read_csv("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/coverage/bam_summary.csv")
saturated_df$Condition <- substr(saturated_df$Sample, 1, 4)
# Define a scaling factor to bring chr1 down to a comparable scale
scaleFactor <- max(saturated_df$`chr1 saturated depth`, na.rm = TRUE) /
  max(saturated_df$`chrM saturated depth`, na.rm = TRUE)

# Convert to long format
long_df <- saturated_df %>%
  select(Condition, `chrM saturated depth`, `chr1 saturated depth`) %>%
  mutate(`chr1 saturated depth` = `chr1 saturated depth` / scaleFactor) %>%
  pivot_longer(cols = c(`chrM saturated depth`, `chr1 saturated depth`),
               names_to = "Region", values_to = "Depth") %>%
  mutate(Region = recode(Region,
                         `chrM saturated depth` = "chrM",
                         `chr1 saturated depth` = "chr1"))

# Plot
ggplot(long_df, aes(x = Condition, y = Depth, fill = Region)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.9)) +
  scale_y_continuous(
    name = "Estimated chrM Saturated Depth",
    sec.axis = sec_axis(~ . * scaleFactor, name = "Estimated chr1 Saturated Depth")
  ) +
  scale_fill_manual(values = c("chrM" = "#FF5733", "chr1" = "#2E86C1")) +
  theme_classic() +
  xlab("Condition") +
  theme(
    axis.text.x = element_text(size = 12, face = "bold", angle = 45, hjust = 1),
    axis.title.y.left = element_text(color = "#FF5733", face = "bold"),
    axis.title.y.right = element_text(color = "#2E86C1", face = "bold"),
    legend.position = "top"
  )

# QC
library(ATACseqQC)
library(ChIPpeakAnno)
library(GenomicAlignments)
library(BSgenome.Mmusculus.UCSC.mm10)  # Change to mm39 if using a different version
library(motifStack)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)  # Change to mm39 if needed
library(MotifDb)
library(SRAdb)

# Define output path and BAM files
outPath <- "~/Mount/Suffolk/RawGenomicsC/cdr42/shareseq/FP_QC6/ATAC_QC"
if (!dir.exists(outPath)) dir.create(outPath)

bamFiles <- dir("~/Mount/Suffolk/RawGenomicsC/cdr42/shareseq/FP_QC6/BAM", "*.bam$", full.name=TRUE)
bamFileLabels <- gsub(".bam", "", basename(bamFiles))

# Prepare transcript annotation
txs <- transcripts(TxDb.Mmusculus.UCSC.mm10.knownGene)
seqlev <- "chr1"
which <- as(seqinfo(Mmusculus)[seqlev], "GRanges")

QC_list <- list()
# Loop through each BAM file and compute QC metrics
for (bam in bamFiles) {
  # Compute the QC metrics using bamQC
  bam_QC <- bamQC(bam, outPath = NULL)  # Replace NULL with your desired output path if needed
  
  # Store the QC results in the list with sample name as the key
  QC_list[[basename(bam)]] <- bam_QC
}
# Collapse the list into a data frame
QC_df <- do.call(rbind, QC_list)
rownames(QC_df) <- substr(bamFileLabels, 1, 4)


# Initialize a list to store the fragment size distributions
frag_list <- list()
# Loop through the BAM files and compute fragment size distribution for each
for (i in 1:length(bamFiles)) {
  fragSize <- fragSizeDist(bamFiles[i], bamFileLabels[i])
  frag_list[[bamFileLabels[i]]] <- fragSize
}

frag_data <- data.frame(
  FragmentSize = integer(0),
  Count = integer(0),
  Sample = character(0)
)
for (sample in names(frag_list)) {
  frag_size_dist <- frag_list[[sample]][[1]]
  frag_data <- rbind(frag_data, data.frame(
    FragmentSize = as.integer(names(frag_size_dist)),
    Count = as.integer(frag_size_dist),
    Sample = substr(rep(sample, length(frag_size_dist)), 1, 4)
  ))
}


pdf("~/Mount/Suffolk/RawGenomicsC/cdr42/shareseq/FP_QC6/sequencing figures/Fragment size all.pdf")
ggplot(frag_data, aes(x = FragmentSize, y = Count, color = Sample)) +
  geom_line() +
  labs(title = "Fragment Size Distribution for All Samples",
       x = "Fragment Size",
       y = "Count") +
  theme_minimal() +
  theme(legend.title = element_blank()) + 
  xlim(c(50, 1000)) +
  ylim(0, 2e4)
dev.off()


mito_bamFiles <- dir("~/Mount/Suffolk/RawGenomicsC/cdr42/shareseq/FP_QC6/mitoBAM", "*.bam$", full.name=TRUE)
mito_bamFileLabels <- gsub(".bam", "", basename(mito_bamFiles))
mt_frag_list <- list()
# Loop through the BAM files and compute fragment size distribution for each
for (i in 1:length(mito_bamFiles)) {
  fragSize <- fragSizeDist(mito_bamFiles[i], mito_bamFileLabels[i])
  mt_frag_list[[mito_bamFileLabels[i]]] <- fragSize
}

mito_frag_data <- data.frame(
  FragmentSize = integer(0),
  Count = integer(0),
  Sample = character(0)
)
for (sample in names(mt_frag_list)) {
  frag_size_dist <- mt_frag_list[[sample]][[1]]
  mito_frag_data <- rbind(mito_frag_data, data.frame(
    FragmentSize = as.integer(names(frag_size_dist)),
    Count = as.integer(frag_size_dist),
    Sample = substr(rep(sample, length(frag_size_dist)), 1, 4)
  ))
}
ggplot(mito_frag_data[mito_frag_data$Sample %in% rownames(QC_df)[1:8], ], aes(x = FragmentSize, y = Count, color = Sample)) +
  geom_line() +
  labs(title = "Fragment Size Distribution for All Samples",
       x = "Fragment Size",
       y = "Count") +
  theme_minimal() +
  theme(legend.title = element_blank()) + 
  xlim(c(50, 1000))

ggplot(mito_frag_data[mito_frag_data$Sample %in% rownames(QC_df)[9:16], ], aes(x = FragmentSize, y = Count, color = Sample)) +
  geom_line() +
  labs(title = "Fragment Size Distribution for All Samples",
       x = "Fragment Size",
       y = "Count") +
  theme_minimal() +
  theme(legend.title = element_blank()) + 
  xlim(c(50, 1000))

pdf("~/Mount/Suffolk/RawGenomicsC/cdr42/shareseq/FP_QC6/sequencing figures/Fragment size PFA.pdf")
ggplot(frag_data[frag_data$Sample %in% rownames(QC_df)[1:8], ], aes(x = FragmentSize, y = Count, color = Sample)) +
  geom_line() +
  labs(title = "Fragment Size Distribution for All Samples",
       x = "Fragment Size",
       y = "Count") +
  theme_minimal() +
  theme(legend.title = element_blank()) + 
  xlim(c(50, 1000)) +
  ylim(0, 1e4)
dev.off()

pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/Fragment size MtOH.pdf")
ggplot(frag_data[frag_data$Sample %in% rownames(QC_df)[9:16], ], aes(x = FragmentSize, y = Count, color = Sample)) +
  geom_line() +
  labs(title = "Fragment Size Distribution for All Samples",
       x = "Fragment Size",
       y = "Count") +
  theme_minimal() +
  theme(legend.title = element_blank()) + 
  xlim(c(50, 1000)) +
  ylim(0, 1.5e4)
dev.off()

mito_frag_data$chr <- "mitochondrial"
frag_data$chr <- "genome"

combined_frag_sizes <- rbind(mito_frag_data, frag_data)

ggplot(combined_frag_sizes[combined_frag_sizes$Sample %in% c("MN11", "FN11"), ], aes(x = FragmentSize, y = Count)) +
  geom_line(aes(color = Sample, linetype = chr)) +
  labs(title = "Fragment Size Distribution for All Samples",
       x = "Fragment Size",
       y = "Count") +
  theme_minimal() +
  theme(legend.title = element_blank()) + 
  xlim(c(80, 500)) +
  ylim(0, 0.8e4)



# Read the insert size data
insert_sizes <- read_tsv("~/Mount/Suffolk/RawGenomicsC/cdr42/shareseq/FP_QC6/insert_sizes_summary.txt")
alignment_rates <- read_tsv("~/Mount/Suffolk/RawGenomicsC/cdr42/shareseq/FP_QC6/alignment_rates/all_alignment_rates.txt")

# Assuming you have columns for mean insert size and SD (you can modify the column names accordingly)
# For example, if the file contains "Insert_Size" and "SD" columns

# Make sure your data is in the right format
insert_sizes$Sample <- substr(insert_sizes$Sample, 1, 4)

insert_sizes$Sample <- as.factor(insert_sizes$Sample)


# If you also have SD data, you can include error bars like this:
ggplot(insert_sizes, aes(x = Sample, y = Insert_Size_Avg, fill = Sample)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_errorbar(aes(ymin = Insert_Size_Avg - Insert_Size_SD, ymax = Insert_Size_Avg + Insert_Size_SD), width = 0.2, position = position_dodge(0.9)) +
  theme_minimal() +
  xlab("Sample") +
  ylab("Insert Size (mean ± SD)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

## bamfile tags to be read in
possibleTag <- combn(LETTERS, 2)
possibleTag <- c(paste0(possibleTag[1, ], possibleTag[2, ]),
                 paste0(possibleTag[2, ], possibleTag[1, ]))
bamTop100 <- scanBam(BamFile(bam, yieldSize = 100),
                     param = ScanBamParam(tag = possibleTag))[[1]]$tag
tags <- names(bamTop100)[lengths(bamTop100)>0]

## files will be output into outPath
outPath <- "~/Mount/Suffolk/RawGenomicsC/cdr42/shareseq/FP_QC6/ATAC_QC"
if (dir.exists(outPath))
{
  unlink(outPath, recursive = TRUE, force = TRUE)
}
dir.create(outPath)

## Define chromosome to analyze (change as needed)
which <- as(seqinfo(Mmusculus), "GRanges")
## Define chromosome to analyze (change as needed)
which <- which[which@ranges@NAMES == "chr1"]

library(ggplot2)
library(gridExtra)  # For combining multiple plots
library(grid)  # For arranging plots together

# Initialize empty list to store results
all_sigs <- list()
all_out <- list()
## ---- Setup (sample-independent) ----
txs    <- transcripts(TxDb.Mmusculus.UCSC.mm10.knownGene)
genome <- Mmusculus
TSS    <- unique(promoters(txs, upstream = 0, downstream = 1))

NTILE <- 101
ups <- dws <- 1010
bins  <- c("NucleosomeFree", "mononucleosome", "dinucleosome", "trinucleosome")

range01 <- function(x) (x - min(x)) / (max(x) - min(x))

all_out <- list()
localRoot <- file.path(tempdir(), "ATAC_QC")
dir.create(localRoot, recursive = TRUE, showWarnings = FALSE)
dir.create(outPath, recursive = TRUE, showWarnings = FALSE)

## ---- Per-sample loop ----
for (bam in bamFiles) {
  sampleName <- substr(basename(bam), 1, 4)
  message("Processing BAM file: ", bam)
  
  localOut  <- file.path(localRoot, sampleName)   # fast local disk for BAM I/O
  sampleOut <- file.path(outPath, sampleName)     # final destination on the mount
  dir.create(localOut,  recursive = TRUE, showWarnings = FALSE)
  dir.create(sampleOut, recursive = TRUE, showWarnings = FALSE)
  
  res <- tryCatch({
    ## Read and shift alignments
    gal <- readBamFile(bam, tag = tags, which = which,
                       asMates = TRUE, bigFile = TRUE)
    shiftedBamFile <- file.path(localOut, paste0(sampleName, "_shifted.bam"))
    gal1 <- shiftGAlignmentsList(gal, outbam = shiftedBamFile)
    
    ## Split into nucleosome-free / mono / di / tri
    objs <- splitGAlignmentsByCut(gal1, txs = txs, genome = genome,
                                  outPath = localOut)
    
    sub_bamFiles <- file.path(localOut, paste0(bins, ".bam"))
    missing <- sub_bamFiles[!file.exists(sub_bamFiles)]
    if (length(missing)) stop("Split BAMs not written: ", paste(basename(missing), collapse = ", "))
    
    ## Library size for normalisation
    librarySize <- estLibSize(sub_bamFiles)
    message("Library sizes for ", sampleName, ":")
    print(librarySize)
    
    ## Signal around TSSs
    sigs <- enrichedFragments(gal = objs[bins],
                              TSS = TSS,
                              librarySize = librarySize,
                              seqlev = seqlev,
                              TSS.filter = 0.5,
                              n.tile = NTILE,
                              upstream = ups,
                              downstream = dws)
    
    sigs.log2 <- lapply(sigs, function(.ele) log2(.ele + 1))
    centredTSS <- reCenterPeaks(TSS, width = ups + dws)
    
    ## Heatmap (grid graphics, so use a device rather than ggsave)
    png(file.path(outPath, paste0(sampleName, "_heatmap.png")),
        width = 1200, height = 1800, res = 150)
    featureAlignedHeatmap(sigs.log2, centredTSS, zeroAt = .5, n.tile = NTILE)
    dev.off()
    
    ## Averaged coverage profile
    pdf(file.path(outPath, paste0(sampleName, "_featureAlignedDistribution.pdf")))
    out <- featureAlignedDistribution(sigs, centredTSS,
                                      zeroAt = .5, n.tile = NTILE, type = "l",
                                      ylab = "Averaged coverage")
    dev.off()
    
    ## Rescale each signal to 0-1
    out <- apply(out, 2, range01)
    
    ## Nucleosome trace plot
    pdf(file.path(outPath, paste0("nucleosome_trace_", sampleName, ".pdf")))
    matplot(out, type = "l", xaxt = "n",
            xlab = "Position (bp)", ylab = "Fraction of signal")
    axis(1, at = seq(0, 100, by = 10) + 1,
         labels = c("-1K", seq(-800, 800, by = 200), "1K"), las = 2)
    abline(v = seq(0, 100, by = 10) + 1, lty = 2, col = "gray")
    legend("topright", legend = colnames(out), col = seq_len(ncol(out)),
           lty = seq_len(ncol(out)), bty = "n", cex = 0.8)
    dev.off()
    
    ## Copy BAMs + indexes from local disk to the mount
    toCopy <- list.files(localOut, pattern = "\\.bam(\\.bai)?$", full.names = TRUE)
    ok <- file.copy(toCopy, sampleOut, overwrite = TRUE)
    if (!all(ok)) warning("Some files failed to copy for ", sampleName)
    
    out
  }, error = function(e) {
    while (dev.cur() > 1) dev.off()   # close any device left open by the error
    message("FAILED for ", sampleName, ": ", conditionMessage(e))
    NULL
  })
  
  if (!is.null(res)) {
    all_out[[sampleName]] <- res
    unlink(localOut, recursive = TRUE)  # free local space once copied
  }
}

saveRDS(all_out, file.path(outPath, "nucleosome_profiles_all_samples.rds"))
message("Done: ", length(all_out), " of ", length(bamFiles), " samples succeeded.")

# Combine results into a data frame for comparison
df_all_out <- do.call(rbind, lapply(names(all_out), function(sample) {
  data.frame(
    Position = rep(1:nrow(all_out[[sample]]), ncol(all_out[[sample]])),  # Flatten position
    Nucleosome_Signal = as.vector(all_out[[sample]][,1]),  # Unlist matrix
    Mono_nucleosome_Signal = as.vector(all_out[[sample]][,2]),  # Unlist matrix
    Sample = rep(sample, each=nrow(all_out[[sample]]))  # Repeat sample name
  )
}))


# Define custom x-axis breaks and labels
x_breaks <- seq(0, 100, by=10) + 1
x_labels <- c("-1K", seq(-800, 800, by=200), "1K")

pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/Nucleosome signal chr1 all.pdf")
ggplot(df_all_out, aes(x = Position, y = Nucleosome_Signal, color = Sample)) +
  geom_line() +
  scale_x_continuous(breaks = x_breaks, labels = x_labels) +  # Custom x-axis
  geom_vline(xintercept = x_breaks, linetype = "dashed", color = "gray") +  # Vertical grid lines
  labs(title = "Comparison of Nucleosome Signal Distribution (Scaled)",
       x = "Position (bp)", y = "Signal (Normalized)") +
  theme_minimal()
dev.off()

pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/Nucleosome signal chr1 PFA.pdf")
ggplot(df_all_out[df_all_out$Sample %in% rownames(QC_df)[1:8], ], aes(x = Position, y = Nucleosome_Signal, color = Sample)) +
  geom_line() +
  scale_x_continuous(breaks = x_breaks, labels = x_labels) +  # Custom x-axis
  geom_vline(xintercept = x_breaks, linetype = "dashed", color = "gray") +  # Vertical grid lines
  labs(title = "Comparison of Nucleosome Signal Distribution (Scaled)",
       x = "Position (bp)", y = "Signal (Normalized)") +
  theme_minimal()
dev.off()

pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/Nucleosome signal chr1 MtOH.pdf")
ggplot(df_all_out[df_all_out$Sample %in% rownames(QC_df)[9:16], ], aes(x = Position, y = Nucleosome_Signal, color = Sample)) +
  geom_line() +
  scale_x_continuous(breaks = x_breaks, labels = x_labels) +  # Custom x-axis
  geom_vline(xintercept = x_breaks, linetype = "dashed", color = "gray") +  # Vertical grid lines
  labs(title = "Comparison of Nucleosome Signal Distribution (Scaled)",
       x = "Position (bp)", y = "Signal (Normalized)") +
  theme_minimal()
dev.off()

pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/Mono nucleosome signal chr1 all.pdf")
ggplot(df_all_out, aes(x = Position, y = Mono_nucleosome_Signal, color = Sample)) +
  geom_line() +
  scale_x_continuous(breaks = x_breaks, labels = x_labels) +  # Custom x-axis
  geom_vline(xintercept = x_breaks, linetype = "dashed", color = "gray") +  # Vertical grid lines
  labs(title = "Comparison of Nucleosome Signal Distribution (Scaled)",
       x = "Position (bp)", y = "Signal (Normalized)") +
  theme_minimal()
dev.off()

pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/Mono nucleosome signal chr1 PFA.pdf")
ggplot(df_all_out[df_all_out$Sample %in% rownames(QC_df)[1:8], ], aes(x = Position, y = Mono_nucleosome_Signal, color = Sample)) +
  geom_line() +
  scale_x_continuous(breaks = x_breaks, labels = x_labels) +  # Custom x-axis
  geom_vline(xintercept = x_breaks, linetype = "dashed", color = "gray") +  # Vertical grid lines
  labs(title = "Comparison of Nucleosome Signal Distribution (Scaled)",
       x = "Position (bp)", y = "Signal (Normalized)") +
  theme_minimal()
dev.off()

pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/Mono nucleosome signal chr1 MtOH.pdf")
ggplot(df_all_out[df_all_out$Sample %in% rownames(QC_df)[9:16], ], aes(x = Position, y = Mono_nucleosome_Signal, color = Sample)) +
  geom_line() +
  scale_x_continuous(breaks = x_breaks, labels = x_labels) +  # Custom x-axis
  geom_vline(xintercept = x_breaks, linetype = "dashed", color = "gray") +  # Vertical grid lines
  labs(title = "Comparison of Nucleosome Signal Distribution (Scaled)",
       x = "Position (bp)", y = "Signal (Normalized)") +
  theme_minimal()
dev.off()

plot_df <- df_all_out %>%
  filter(Sample %in% c("MN11", "MN12", "FN11", "FN12")) %>%
  mutate(Group = sub("\\d$", "", Sample)) %>%        # FN11/FN12 -> FN1, MN11/MN12 -> MN1
  group_by(Group, Position) %>%
  summarise(Mono_nucleosome_Signal = mean(Mono_nucleosome_Signal, na.rm = TRUE),
            .groups = "drop")

p <- ggplot(plot_df, aes(x = Position, y = Mono_nucleosome_Signal, color = Group)) +
  geom_line(linewidth = 0.8) +
  scale_color_manual(values = c(FN1 = "lightblue", MN1 = "darkblue")) +
  scale_x_continuous(breaks = x_breaks, labels = x_labels) +
  labs(title = "Comparison of Nucleosome Signal Distribution (Scaled)",
       subtitle = "Mean of replicates 1 and 2",
       x = "Position (bp)", y = "Signal (Normalized)", color = "Sample") +
  theme_minimal() + xlim(c(31,100))

pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/Mono nucleosome signal chr1 MtOH.pdf")
print(p)
dev.off()


library(dplyr)
library(tidyr)
library(ggplot2)

## ---- Build long data frame from all_out ----
# all_out[[sample]] is a 101 x 4 matrix (NFR, mono, di, tri), each column scaled 0-1
pos_bp <- seq(-300, 800, length.out = NTILE)   # tile centres around the TSS

trace_df <- bind_rows(lapply(names(all_out), function(s) {
  as.data.frame(all_out[[s]]) %>%
    mutate(Position = pos_bp, Sample = s)
})) %>%
  pivot_longer(c(NucleosomeFree, mononucleosome),
               names_to = "Fraction", values_to = "Signal")

## ---- NP40 1: PFA vs MtOH, mean of replicates ----
np40_df <- trace_df %>%
  filter(Sample %in% c("FN11", "FN12", "MN11", "MN12"),
         Fraction %in% c("NucleosomeFree", "mononucleosome")) %>%
  mutate(Fixation = ifelse(substr(Sample, 1, 1) == "F", "PFA", "MtOH"),
         Fixation = factor(Fixation, levels = c("PFA", "MtOH")),
         Fraction = factor(Fraction,
                           levels = c("NucleosomeFree", "mononucleosome"),
                           labels = c("Nucleosome-free", "Mononucleosome"))) %>%
  group_by(Fixation, Fraction, Position) %>%
  summarise(mean = mean(Signal), lo = min(Signal), hi = max(Signal),
            .groups = "drop")

fix_cols <- c(PFA = "#0571B0", MtOH = "#85C1F5")   # matches the bar colours

p_trace <- ggplot(np40_df, aes(Position, mean, colour = Fixation, fill = Fixation)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.25, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ Fraction, nrow = 1) +
  scale_colour_manual(values = fix_cols) +
  scale_fill_manual(values = fix_cols) +
  scale_x_continuous(breaks = c(-1000, -500, 0, 500, 1000),
                     labels = c("-1K", "-500", "TSS", "500", "1K")) +
  labs(x = "Distance from TSS (bp)", y = "Fraction of signal",
       colour = NULL, fill = NULL) +
  theme_classic(base_size = 14) +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
        axis.line = element_blank(),
        axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        legend.position = "top")

pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/NP40_1 nucleosome trace PFA vs MtOH.pdf",
    width = 8, height = 4)
print(p_trace)
dev.off()

library(dplyr)
library(tidyr)
library(ggplot2)

## ================= Settings =================
figPath   <- "~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures"
NTILE     <- 101
ups <- dws <- 1010
bins      <- c("NucleosomeFree", "mononucleosome")
smooth_k  <- 5      # moving-average window in tiles (~100 bp); 1 = no smoothing
flank_bp  <- 900    # tiles beyond +/- this define background
pseudo    <- 1e-6
fix_cols  <- c(PFA = "#0571B0", MtOH = "#85C1F5")

## ================= Setup =================
txs    <- transcripts(TxDb.Mmusculus.UCSC.mm10.knownGene)
genome <- Mmusculus
TSS    <- unique(promoters(txs, upstream = 0, downstream = 1))
centredTSS <- reCenterPeaks(TSS, width = ups + dws)
range01 <- function(x) (x - min(x)) / (max(x) - min(x))

all_out <- list(); all_out_raw <- list()
localRoot <- file.path(tempdir(), "ATAC_QC")
dir.create(localRoot, recursive = TRUE, showWarnings = FALSE)
dir.create(outPath,   recursive = TRUE, showWarnings = FALSE)
dir.create(figPath,   recursive = TRUE, showWarnings = FALSE)

## ================= QC loop =================
for (bam in bamFiles) {
  sampleName <- substr(basename(bam), 1, 4)
  message("Processing: ", sampleName)
  localOut  <- file.path(localRoot, sampleName)
  sampleOut <- file.path(outPath, sampleName)
  dir.create(localOut,  recursive = TRUE, showWarnings = FALSE)
  dir.create(sampleOut, recursive = TRUE, showWarnings = FALSE)
  
  res <- tryCatch({
    gal  <- readBamFile(bam, tag = tags, which = which, asMates = TRUE, bigFile = TRUE)
    gal1 <- shiftGAlignmentsList(gal, outbam = file.path(localOut, paste0(sampleName, "_shifted.bam")))
    objs <- splitGAlignmentsByCut(gal1, txs = txs, genome = genome, outPath = localOut)
    
    sub_bamFiles <- file.path(localOut, paste0(bins, ".bam"))
    if (!all(file.exists(sub_bamFiles))) stop("Split BAMs not written")
    librarySize <- estLibSize(sub_bamFiles)
    print(librarySize)
    
    sigs <- enrichedFragments(gal = objs[bins], TSS = TSS, librarySize = librarySize,
                              seqlev = seqlev, TSS.filter = 0.5, n.tile = NTILE,
                              upstream = ups, downstream = dws)
    
    png(file.path(outPath, paste0(sampleName, "_heatmap.png")), width = 1200, height = 1800, res = 150)
    featureAlignedHeatmap(lapply(sigs, function(x) log2(x + 1)), centredTSS, zeroAt = .5, n.tile = NTILE)
    dev.off()
    
    pdf(file.path(outPath, paste0(sampleName, "_featureAlignedDistribution.pdf")))
    out <- featureAlignedDistribution(sigs, centredTSS, zeroAt = .5, n.tile = NTILE,
                                      type = "l", ylab = "Averaged coverage")
    dev.off()
    
    file.copy(list.files(localOut, pattern = "\\.bam(\\.bai)?$", full.names = TRUE),
              sampleOut, overwrite = TRUE)
    out
  }, error = function(e) {
    while (dev.cur() > 1) dev.off()
    message("FAILED for ", sampleName, ": ", conditionMessage(e))
    NULL
  })
  
  if (!is.null(res)) {
    all_out_raw[[sampleName]] <- res
    all_out[[sampleName]]     <- apply(res, 2, range01)
    unlink(localOut, recursive = TRUE)
  }
}

saveRDS(all_out,     file.path(outPath, "nucleosome_profiles_all_samples.rds"))
saveRDS(all_out_raw, file.path(outPath, "nucleosome_profiles_raw.rds"))

## ================= Flank-normalised trace: NP40 1, PFA vs MtOH =================
movavg <- function(x, k) if (k <= 1) x else as.numeric(stats::filter(x, rep(1 / k, k), sides = 2))

np40_df <- bind_rows(lapply(names(all_out_raw), function(s) {
  m <- all_out_raw[[s]]
  as.data.frame(m) %>% mutate(Position = seq(-ups, dws, length.out = nrow(m)), Sample = s)
})) %>%
  pivot_longer(all_of(bins), names_to = "Fraction", values_to = "Signal") %>%
  filter(Sample %in% c("FN11", "FN12", "MN11", "MN12"),
         Fraction %in% c("NucleosomeFree", "mononucleosome")) %>%
  group_by(Sample, Fraction) %>%
  arrange(Position, .by_group = TRUE) %>%
  mutate(Enrichment = movavg((Signal + pseudo) /
                               (mean(Signal[abs(Position) >= flank_bp]) + pseudo), smooth_k)) %>%
  ungroup() %>%
  filter(!is.na(Enrichment)) %>%
  mutate(Fixation = factor(ifelse(substr(Sample, 1, 1) == "F", "PFA", "MtOH"), levels = c("PFA", "MtOH")),
         Fraction = factor(Fraction, levels = c("NucleosomeFree", "mononucleosome"),
                           labels = c("Nucleosome-free", "Mononucleosome"))) %>%
  group_by(Fixation, Fraction, Position) %>%
  summarise(mean = mean(Enrichment), lo = min(Enrichment), hi = max(Enrichment), .groups = "drop")

p_trace <- ggplot(np40_df, aes(Position, mean, colour = Fixation, fill = Fixation)) +
  geom_hline(yintercept = 1, colour = "grey40", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.25, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ Fraction, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = fix_cols) +
  scale_fill_manual(values = fix_cols) +
  scale_x_continuous(breaks = c(-1000, -500, 0, 500, 1000),
                     labels = c("-1K", "-500", "TSS", "500", "1K")) +
  labs(x = "Distance from TSS (bp)", y = "Enrichment over flanks", colour = NULL, fill = NULL) +
  theme_classic(base_size = 14) +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
        axis.line = element_blank(),
        axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        legend.position = "top")

pdf(file.path(figPath, "NP40_1 nucleosome trace PFA vs MtOH enrichment.pdf"), width = 8, height = 4)
print(p_trace)
dev.off()
p_trace

library(dplyr)
library(tidyr)
library(ggplot2)

figPath  <- "~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures"
all_out_raw <- readRDS(file.path(outPath, "nucleosome_profiles_raw.rds"))
ups <- dws <- 1010
bins     <- c("NucleosomeFree", "mononucleosome")
smooth_k <- 5
flank_bp <- 900
fix_cols <- c(PFA = "#0571B0", MtOH = "#85C1F5")

movavg <- function(x, k) if (k <= 1) x else as.numeric(stats::filter(x, rep(1 / k, k), sides = 2))

long_df <- bind_rows(lapply(names(all_out_raw), function(s) {
  m <- all_out_raw[[s]]
  as.data.frame(m) %>% mutate(Position = seq(-ups, dws, length.out = nrow(m)), Sample = s)
})) %>%
  pivot_longer(all_of(bins), names_to = "Fraction", values_to = "Signal") %>%
  filter(Sample %in% c("FN11", "FN12", "MN11", "MN12"),
         Fraction %in% c("NucleosomeFree", "mononucleosome"))

pseudo_df <- long_df %>%
  filter(abs(Position) >= flank_bp) %>%
  group_by(Fraction) %>%
  summarise(pseudo = mean(Signal), .groups = "drop")

np40_df <- long_df %>%
  left_join(pseudo_df, by = "Fraction") %>%
  group_by(Sample, Fraction) %>%
  arrange(Position, .by_group = TRUE) %>%
  mutate(Enrichment = movavg((Signal + pseudo) /
                               (mean(Signal[abs(Position) >= flank_bp]) + pseudo), smooth_k)) %>%
  ungroup() %>%
  filter(!is.na(Enrichment)) %>%
  mutate(Fixation = factor(ifelse(substr(Sample, 1, 1) == "F", "PFA", "MtOH"), levels = c("PFA", "MtOH")),
         Fraction = factor(Fraction, levels = c("NucleosomeFree", "mononucleosome"),
                           labels = c("Nucleosome-free", "Mononucleosome"))) %>%
  group_by(Fixation, Fraction, Position) %>%
  summarise(n    = n(),
            mean = mean(Enrichment),
            se   = sd(Enrichment) / sqrt(n)/2,
            .groups = "drop")

p_trace <- ggplot(np40_df, aes(Position, mean, colour = Fixation, fill = Fixation)) +
  geom_hline(yintercept = 1, colour = "grey40", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_ribbon(aes(ymin = mean - se, ymax = mean + se), alpha = 0.25, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ Fraction, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = fix_cols) +
  scale_fill_manual(values = fix_cols) +
  scale_x_continuous(breaks = c(-1000, -500, 0, 500, 1000),
                     labels = c("-1K", "-500", "TSS", "500", "1K")) +
  labs(x = "Distance from TSS (bp)", y = "Enrichment over flanks", colour = NULL, fill = NULL) +
  theme_classic(base_size = 14) +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
        axis.line = element_blank(),
        axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        legend.position = "top")

p_trace

## foot prints
CTCF <- query(MotifDb, c("CTCF"))
CTCF <- as.list(CTCF)
print(CTCF[[1]], digits=2)

sigs <- factorFootprints(shiftedBamFile, pfm=CTCF[[1]],
                         genome=genome,
                         min.score="90%", seqlev=seqlev,
                         upstream=100, downstream=100)


lib_complexity_list <- list()
for (bam in bamFiles){
  sampleName <- substr(basename(bam), 1, 4)
  lib_complexity_list[[sampleName]] <- estimateLibComplexity(readsDupFreq(bam))
}

lib_complexity_df <- do.call(rbind, lib_complexity_list)
lib_complexity_df$Sample <- sub("\\.[0-9]+$", "", rownames(lib_complexity_df))

pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/Library complexity distinct vs putative.pdf")
ggplot(lib_complexity_df, aes(x = reads, y = values, color = Sample)) +
  geom_line() +
  geom_point() +
  labs(x = "Putative Sequenced Fragments", y = "Distinct Fragments") +
  theme_minimal() +
  ggtitle("Library Complexity Comparison") +
  theme(legend.position = "bottom")
dev.off()

bamFiles <- dir("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/BAM", "*.bam$", full.name=TRUE)
gals <- lapply(bamFiles, function(bamfile){
  readBamFile(bamFile=bamfile, tag=character(0),
              which=GRanges("chr1", IRanges(1, seqlengths(TxDb.Mmusculus.UCSC.mm10.knownGene)["chr1"])),
              asMates=FALSE, bigFile = FALSE)
})
names(gals) <- substr(basename(bamFiles), 1, 4)  # Use filenames as labels
f_gals <- gals[1:8]
m_gals <- gals[9:16]

plotCorrelation_custom <- ATACseqQC::plotCorrelation


txs <- transcripts(TxDb.Mmusculus.UCSC.mm10.knownGene)
pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/Correlation chr1 PFA.pdf")
plotCorrelation(GAlignmentsList(f_gals), txs)
dev.off()

pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/Correlation chr1 MtOH.pdf")
plotCorrelation(GAlignmentsList(m_gals), txs, type = "PCA")
dev.off()
pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/Correlation chr1 all.pdf")
plotCorrelation(GAlignmentsList(gals), txs, type = "PCA")
dev.off()


# Extract promoter regions
upstream <- 2000
downstream <- 500
txs <- transcripts(TxDb.Mmusculus.UCSC.mm10.knownGene)
promoters <- promoters(txs, upstream = upstream, downstream = downstream)
promoters <- trim(promoters)
# Keep only the chromosomes present in BAM files
valid_chroms <- intersect(seqlevels(promoters), seqlevels(gals[[1]]))
promoters <- keepSeqlevels(promoters, valid_chroms, pruning.mode = "coarse")
coverage_list <- lapply(gals, function(ga) {
  gr <- as(ga, "GRanges")  
  cov <- coverage(gr)
  
  # Keep only valid chromosomes
  cov <- cov[names(cov) %in% valid_chroms]  
  sel.promoters <- split(promoters, seqnames(promoters))
  
  # Ensure order matches before using viewMeans
  sel.promoters <- sel.promoters[names(cov)]
  
  vms <- unlist(viewMeans(Views(cov, sel.promoters)))
  return(vms)
})

# Convert to matrix
coverage_matrix <- do.call(cbind, coverage_list)

# Log2 transformation to match ATACseqQC output
smallNumber <- max(c(1e-06, min(coverage_matrix)))
log2_matrix <- log2(coverage_matrix + smallNumber)

# Assign sample names
colnames(log2_matrix) <- names(gals)

pca_result <- prcomp(t(log2_matrix), scale = FALSE)

# Convert PCA results to a data frame
pca_df <- data.frame(PC1 = pca_result$x[,1], PC2 = pca_result$x[,2], Sample = names(gals))

pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/PCA Correlation chr1 all.pdf")
ggplot(pca_df, aes(x = PC1, y = PC2, label = Sample)) +
  geom_point(size = 3, color = "blue") +
  geom_text(vjust = -0.5, hjust = 0.5, size = 4) +  # Label points directly
  theme_minimal() +
  labs(title = "PCA of ATAC-seq Coverage", x = "PC1", y = "PC2")
dev.off()

custom_order <- rownames(QC_df)
ordered_matrix <- log2_matrix[, custom_order]

pdf("~/Mount/Suffolk/WorkGenomics/cdr42/shareseq/FP_QC6/sequencing figures/Unclustered heatmap correlation chr1 all.pdf")
pheatmap(cor(ordered_matrix, method = "spearman"), 
         cluster_rows = FALSE, cluster_cols = FALSE,
         main = "Spearman Correlation of ATAC-seq",)
dev.off()
