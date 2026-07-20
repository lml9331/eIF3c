# Load packages
suppressPackageStartupMessages({
  library(riboWaltz)
  library(dplyr)
  library(reshape2)
  library(ggplot2)
  library(plotly)
  library(rtracklayer)
  library(GenomicRanges)
})

# Load the gene_list 
gene_list <- read.csv("/path/to/gene_list.csv", sep =",") 

# import and extract gtf information
gtf_file <- "/path/to/Homo_sapiens.GRCh38.107.gtf"
gtf_gr <- import(gtf_file)
gtf_df <- as.data.frame(gtf_gr)
genes <- unique(gtf_df[ ,c("gene_id","gene_name", "transcript_id")])
genes_1 <- genes[genes$gene_id%in%gene_list$gene_id,]
genes_1 <- na.omit(genes_1)

# Create annotation from gtf file
annotation_dt <- create_annotation(gtfpath = gtf_file, dataSource = NA, organism = "Homo sapiens")

# Filter annotation for the gene_list
annotation_dt <- annotation_dt[annotation_dt$transcript%in%genes_1$transcript_id,] 

# Name the files
name_of_bams <- c("eIF3C_WT_1", "eIF3C_WT_2", "eIF3C_WT_3", "eIF3C_5G8_1", "eIF3C_5G8_2", "eIF3C_5G8_3")
names(name_of_bams) <- c("FP_WT_1.sorted", "FP_WT_2.sorted", "FP_WT_3.sorted", "FP_5G8_1.sorted", "FP_5G8_2.sorted", "FP_5G8_3.sorted")

# Generate reads list from transcript_aligned .bam files and filtered annotation for the gene_list
reads_list <- bamtolist(bamfolder = "/path/to/bamfiles/folder", name_samples = name_of_bams, annotation = annotation_dt)

# Unlist the reads_list
R1 <- reads_list[[1]]
R2 <- reads_list[[2]]
R3 <- reads_list[[3]]
R4 <- reads_list[[4]]
R5 <- reads_list[[5]]
R6 <- reads_list[[6]]

# Prepare the bin coverage from the annotation and generate the read coverage from the unlisted reads_list 
l_transcripts <- as.character(annotation_dt[, transcript])
bin <- 1
binn <- annotation_dt[as.character(transcript) %in% l_transcripts
                      ][order(transcript)
                        ][, start := l_tr %% bin
                          ][, l_tr := l_tr - (l_tr %% bin)
                            ][, transcript := factor(transcript, levels = transcript)
                              ][, len := l_tr - (l_tr %% bin)
                                ][, list(start = seq(from = start, to = start + len - bin, by = bin),
                                         end = seq(from = start, to = start + len - bin, by = bin) + bin),
                                  by = transcript]

gr_interval <- GRanges(seqnames = binn$transcript,
                                      IRanges::IRanges(binn$start + 1,  width = bin),
                                      strand = "+")

dt_1 <- R1[as.character(transcript) %in% levels(binn$transcript)]

gr_1 <- GRanges(seqnames = dt_1$transcript, IRanges::IRanges(dt_1$end5, dt_1$end3), strand="+")

dt_2 <- R2[as.character(transcript) %in% levels(binn$transcript)]

gr_2 <- GRanges(seqnames = dt_2$transcript, IRanges::IRanges(dt_2$end5, dt_2$end3), strand="+")

dt_3 <- R3[as.character(transcript) %in% levels(binn$transcript)]

gr_3 <- GRanges(seqnames = dt_3$transcript, IRanges::IRanges(dt_3$end5, dt_3$end3), strand="+")

dt_4 <- R4[as.character(transcript) %in% levels(binn$transcript)]

gr_4 <- GRanges(seqnames = dt_4$transcript, IRanges::IRanges(dt_4$end5, dt_4$end3), strand="+")

dt_5 <- R5[as.character(transcript) %in% levels(binn$transcript)]

gr_5 <- GRanges(seqnames = dt_5$transcript, IRanges::IRanges(dt_5$end5, dt_5$end3), strand="+")

dt_6 <- R6[as.character(transcript) %in% levels(binn$transcript)]

gr_6 <- GRanges(seqnames = dt_6$transcript, IRanges::IRanges(dt_6$end5, dt_6$end3), strand="+")

coverage <- binn[,("eIF3C_WT_1") := countOverlaps(gr_interval, gr_1, minoverlap = 1)
                 ][,("eIF3C_WT_2") := countOverlaps(gr_interval, gr_2, minoverlap = 1)
                   ][,("eIF3C_WT_3") := countOverlaps(gr_interval, gr_3, minoverlap = 1)
                     ][,("eIF3C_5G8_1") := countOverlaps(gr_interval, gr_4, minoverlap = 1)
                       ][,("eIF3C_5G8_2") := countOverlaps(gr_interval, gr_5, minoverlap = 1)
                         ][,("eIF3C_5G8_3") := countOverlaps(gr_interval, gr_6, minoverlap = 1)]

# Load the gene_name and transcript_id, filter its annotation information from the annotation_dt

gene_name <- "FP coverage - RTL6"
transcript_id <- "ENST00000341255"
transcript <- annotation_dt[annotation_dt$transcript == transcript_id,]

# Collect the start and stop codon positions of the selected transcript from its annotation
point1 <- transcript$l_utr5+1
point2 <- transcript$l_utr5 + transcript$l_cds+1

# Filter 5'-end read data for the selected transcript
end5 <- lapply(reads_list, subset, transcript == transcript_id)

C0 <- data.frame(position = c(1:transcript$l_tr))
C1 <- end5[[1]]
C1 <- C1[,c(2)]
C1 <- as.data.frame(table(C1$end5))
colnames(C1)[1:2] <- c("position", "eIF3C_WT_1")
C2 <- end5[[2]]
C2 <- C2[,c(2)]
C2 <- as.data.frame(table(C2$end5))
colnames(C2)[1:2] <- c("position", "eIF3C_WT_2")
C3 <- end5[[3]]
C3<- C3[,c(2)]
C3 <- as.data.frame(table(C3$end5))
colnames(C3)[1:2] <- c("position", "eIF3C_WT_3")
C4 <- end5[[4]]
C4 <- C4[,c(2)]
C4 <- as.data.frame(table(C4$end5))
colnames(C4)[1:2] <- c("position", "eIF3C_5G8_1")
C5 <- end5[[5]]
C5 <- C5[,c(2)]
C5 <- as.data.frame(table(C5$end5))
colnames(C5)[1:2] <- c("position", "eIF3C_5G8_2")
C6 <- end5[[6]]
C6 <- C6[,c(2)]
C6 <- as.data.frame(table(C6$end5))
colnames(C6)[1:2] <- c("position", "eIF3C_5G8_3")

# Join all 5'-end read data into one data frame 
list <- list(C0, C1, C2, C3, C4, C5, C6)
end5_reads <- Reduce(function(x, y) merge(x, y, all=TRUE), list)
end5_reads[is.na(end5_reads)] <- 0

# transform the 5'-end read data
end5_reads <- transform(end5_reads, eIF3C_WT_1=eIF3C_WT_1/(sum(end5_reads[, 'eIF3C_WT_1'], na.rm = TRUE)), eIF3C_WT_2=eIF3C_WT_2/(sum(end5_reads[, 'eIF3C_WT_2'], na.rm = TRUE)),
                eIF3C_WT_3=eIF3C_WT_3/(sum(end5_reads[, 'eIF3C_WT_3'], na.rm = TRUE)), eIF3C_5G8_1=eIF3C_5G8_1/(sum(end5_reads[, 'eIF3C_5G8_1'], na.rm = TRUE)), 
                eIF3C_5G8_2=eIF3C_5G8_2/(sum(end5_reads[, 'eIF3C_5G8_2'], na.rm = TRUE)), eIF3C_5G8_3=eIF3C_5G8_3/(sum(end5_reads[, 'eIF3C_5G8_3'], na.rm = TRUE)))

# compute mean and sd for each condition 
end5_reads$mean_eIF3C_WT <- apply((end5_reads[,2:4]), 1, FUN=mean, na.rm=TRUE)
end5_reads$sd_eIF3C_WT <- apply((end5_reads[,2:4]), 1, FUN=sd, na.rm=TRUE)
end5_reads$mean_eIF3C_5G8 <- apply((end5_reads[,5:7]), 1, FUN=mean, na.rm=TRUE)
end5_reads$sd_eIF3C_5G8 <- apply((end5_reads[,5:7]), 1, FUN=sd, na.rm=TRUE)
end5_mean <- end5_reads[, c(1,8,10)]
end5_sd <- end5_reads[, c(1,9,11)]

# Process mean and sd of 5'-end read data of the selected transcript 
end5_melt_mean <- melt(end5_mean, id="position")
end5_melt_sd <- melt(end5_sd, id="position")
end5_melt_mRNA <- cbind(end5_melt_mean, sd=end5_melt_sd$value)
colnames(end5_melt_mRNA)[1:4] <- c("position", "condition", "end5", "end5sd")
end5_melt_mRNA$condition <- as.character( end5_melt_mRNA$condition )
conditions <- "mean_eIF3C_WT"
replacement_values <- "eIF3C_WT"
end5_melt_mRNA$condition <- replace(end5_melt_mRNA$condition, end5_melt_mRNA$condition %in% conditions, replacement_values)
conditions <- "mean_eIF3C_5G8"
replacement_values <- "eIF3C_5G8"
end5_melt_mRNA$condition <- replace(end5_melt_mRNA$condition, end5_melt_mRNA$condition %in% conditions, replacement_values)

# Filter and process the coverage information of the selected transcript
coverage_1 <- coverage[coverage$transcript == transcript_id,]

coverage_1 <- transform(coverage_1, eIF3C_WT_1=eIF3C_WT_1/(sum(coverage_1[, 'eIF3C_WT_1'], na.rm = TRUE)), eIF3C_WT_2=eIF3C_WT_2/(sum(coverage_1[, 'eIF3C_WT_2'], na.rm = TRUE)),
                        eIF3C_WT_3=eIF3C_WT_3/(sum(coverage_1[, 'eIF3C_WT_3'], na.rm = TRUE)), eIF3C_5G8_1=eIF3C_5G8_1/(sum(coverage_1[, 'eIF3C_5G8_1'], na.rm = TRUE)), 
                        eIF3C_5G8_2=eIF3C_5G8_2/(sum(coverage_1[, 'eIF3C_5G8_2'], na.rm = TRUE)), eIF3C_5G8_3=eIF3C_5G8_3/(sum(coverage_1[, 'eIF3C_5G8_3'], na.rm = TRUE)))

coverage_1$mean_eIF3C_WT <- apply((coverage_1[,4:6]), 1, FUN=mean, na.rm=TRUE)
coverage_1$sd_eIF3C_WT <- apply((coverage_1[,4:6]), 1, FUN=sd, na.rm=TRUE)
coverage_1$mean_eIF3C_5G8 <- apply((coverage_1[,7:9]), 1, FUN=mean, na.rm=TRUE) 
coverage_1$sd_eIF3C_5G8 <- apply((coverage_1[,7:9]), 1, FUN=sd, na.rm=TRUE)
coverage_1_mean <- coverage_1[, c(3,10,12)]
coverage_1_sd <- coverage_1[, c(3,11,13)]

# Process mean and sd of coverage data of a selected transcript
coverage_melt_mean <- melt(coverage_1_mean, id="end")
coverage_melt_sd <- melt(coverage_1_sd, id="end")
coverage_melt_mRNA <- cbind(coverage_melt_mean, sd=coverage_melt_sd$value)
colnames(coverage_melt_mRNA)[1:4] <- c("position", "condition", "score", "sd")
coverage_melt_mRNA$condition <- as.character( coverage_melt_mRNA$condition )
conditions <- "mean_eIF3C_WT"
replacement_values <- "eIF3C_WT"
coverage_melt_mRNA$condition <- replace(coverage_melt_mRNA$condition, coverage_melt_mRNA$condition %in% conditions, replacement_values)
conditions <- "mean_eIF3C_5G8"
replacement_values <- "eIF3C_5G8"
coverage_melt_mRNA$condition <- replace(coverage_melt_mRNA$condition, coverage_melt_mRNA$condition %in% conditions, replacement_values)

# Join 5'-end read data and read coverage data 
coverage_melt_mRNA_1 <- left_join(coverage_melt_mRNA, end5_melt_mRNA, by = c("position", "condition"))

# Plot the combined data in one interactome plot
p <- ggplot(coverage_melt_mRNA_1) +
  geom_line(aes(x=position, y=20*score, colour = condition),stat="identity",linewidth=0.5)+
  geom_ribbon(aes(x=position, y=20*score, ymin = 20*score - sd, ymax = 20*score + sd, fill = condition), alpha = 0.2, colour = NA) +
  geom_bar(aes(x=position, y=end5, fill = condition),stat="identity")+
  labs(title= gene_name, x=transcript_id, y="FP coverage frequency")+
  geom_hline(yintercept = 0, colour="gray", linetype = "dotted") +
  geom_vline(xintercept = point1, colour="darkgreen", linetype = "solid", linewidth=0.25)+
  geom_vline(xintercept = point2, colour="darkred", linetype = "solid", linewidth=0.25)+
  theme(panel.background = element_blank(),
        axis.line = element_line(colour = "Black"))+
  scale_colour_hue(name="condition",      # Set legend title
                   l=30) 

p1 <- p + scale_x_continuous(breaks = c(point1, point2), labels = c("point1" = "AUG", "point2" = "STOP"))

p2 <- p1 + theme(plot.title = element_text(color="deepskyblue4", size=16, face="bold.italic", hjust = 0.5),
                axis.title.x = element_text(face="bold.italic", color="black",
                                            size = 16),
                axis.title.y = element_text(face="bold", color="black",
                                            size=16))
p3 <- p2 + theme(axis.text.x = element_text(face="bold", color="darkorange",
                                            size=16, angle=90, vjust = 0.5),
                 axis.text.y = element_text(face="bold", color="black",
                                            size=16))

ggplotly(p3)