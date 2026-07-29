#LLY
#uses result 2: filtered for initiation

#mutant----
#load libraries----
library(dplyr)
library(ggplot2)
library(ggExtra)
library(tidyr)


##PART1: make rna corrected file----

#load files----
raw_RNA = read.csv("/Volumes/LLY_Vogel_Lab_Backup/mutant_data/RNA_counts_from_anna/r01M1_sE-Ensembl-CDS.tsv",
                   sep = "\t",
                   header = TRUE)
tbl_design = read.csv("/Volumes/LLY_Vogel_Lab_Backup/mutant_data/RNA_counts_from_anna/design-all.tbl",
                      sep = "\t")

head(raw_RNA)
colnames(raw_RNA)[1] = "GeneID"
raw_RNA = raw_RNA[,c(1, 8:13)]
head(raw_RNA)
tbl_design



#TPM normalization----
#get gene lengths deom gene anno file (SW)

gene_anno = read.csv("StSt_and_U9_and_Control_info_with_different_levels_of_cleanness.txt",
                     sep = "\t",
                     header = TRUE)

#use SW's genome file, add up UTR and CDS lengths to get RNA lengths
gene_anno$tx_length = as.numeric(gene_anno$X5.UTRLength) + as.numeric(gene_anno$CDSLength) + as.numeric(gene_anno$X3.UTRLength)

# Match gene lengths to genes in raw rna counts
raw_RNA_anno = inner_join(x = raw_RNA,
                          y = gene_anno,
                          by = "GeneID")

foo = raw_RNA_anno[is.na(raw_RNA_anno$tx_length),]
#re-extract RNA counts, but now in same order as tx lengths
counts = raw_RNA_anno %>%
  dplyr::select(GeneID,
                mRNA_5G8_1,
                mRNA_5G8_2,
                mRNA_5G8_3,
                mRNA_WT_1,
                mRNA_WT_2,
                mRNA_WT_3)
rownames(counts) = counts$GeneID
counts = counts[,2:7] 

tx_lengths = raw_RNA_anno$tx_length

#TPM
#divide counts by the vector of gene lengths
rpk = counts / (tx_lengths / 1000) 
rpk = round(rpk, digits = 5)
head(rpk)
tpm = sweep(rpk, 2, colSums(rpk), "/") * 1e6
tpm = round(tpm, digits = 5)
tpm$GeneID = rownames(tpm) 

tpm_WT = tpm %>%
  dplyr::select(GeneID,
                mRNA_WT_1,
                mRNA_WT_2,
                mRNA_WT_3)

tpm_WT$WT_mean_tpm = round((as.numeric(tpm_WT$mRNA_WT_1) + as.numeric(tpm_WT$mRNA_WT_2) + as.numeric(tpm_WT$mRNA_WT_3)) / 3, 5)


tpm_MT = tpm %>%
  dplyr::select(GeneID,
                mRNA_5G8_1,
                mRNA_5G8_2,
                mRNA_5G8_3)

tpm_MT$MT_mean_tpm = round((as.numeric(tpm_MT$mRNA_5G8_1) + as.numeric(tpm_MT$mRNA_5G8_2) + as.numeric(tpm_MT$mRNA_5G8_3)) / 3, 5)

tpm_all_means = inner_join(x = tpm_WT,
                           y = tpm_MT,
                           by = "GeneID")

tpm_all_means = tpm_all_means %>%
  filter(WT_mean_tpm > 0 & MT_mean_tpm > 0)

tpm_all_means$log2_WT_mean_tpm = log2(as.numeric(tpm_all_means$WT_mean_tpm))
tpm_all_means$log2_MT_mean_tpm = log2(as.numeric(tpm_all_means$MT_mean_tpm))

tpm_all_means$RNA_log2fc = tpm_all_means$log2_MT_mean_tpm - tpm_all_means$log2_WT_mean_tpm

write.csv(tpm_all_means,
          "./tpm_all_means_MT.csv",
          row.names = FALSE)




#make rna corrected----
tpm_all_means = read.csv("tpm_all_means_MT.csv")

#RESULT1: high confidence, with elognation filters
# MT_dwnsm_filtered_for_plots1 = read.csv("./dwnsm_filtered_for_plots1_mutant.csv",
#                                         sep = ",",
#                                         header = TRUE)

#RESULT2: more starts, no elongation filters
MT_dwnsm_filtered_for_plots1 = read.csv("./dwnsm_filtered_for_plots1_mutant_result2.csv",
                                        sep = ",",
                                        header = TRUE)

#genes must have rna reads to have riboseq reads
#cant just assign 0, that would mess iwth the fc for rna
#maybe just leave these out?
MT_dwnsm_filtered_for_plots1_rna = inner_join(x = MT_dwnsm_filtered_for_plots1,
                                              y = tpm_all_means,
                                              by = "GeneID")

colnames(tpm_all_means)
colnames(MT_dwnsm_filtered_for_plots1_rna)

foo = MT_dwnsm_filtered_for_plots1_rna[is.na(MT_dwnsm_filtered_for_plots1_rna$log2_WT_initiation_corrected),]

#downsm filtered for plots is a subset of gene anno, so when i join there shouldnt be any NAs, since RNA used gene anno file for normalization

# foo = MT_dwnsm_filtered_for_plots1_rna %>%
#   select(GeneID, start_ID, init_log2fc_manual_avg, RNA_log2fc)

MT_dwnsm_filtered_for_plots1_rna$corrected_init_log2fc_manual_avg = as.numeric(MT_dwnsm_filtered_for_plots1_rna$init_log2fc_manual_avg) - as.numeric(MT_dwnsm_filtered_for_plots1_rna$RNA_log2fc)

MT_dwnsm_filtered_for_plots1_rna$log2_WT_initiation_corrected = as.numeric(MT_dwnsm_filtered_for_plots1_rna$log2_WT_initiation) - as.numeric(MT_dwnsm_filtered_for_plots1_rna$log2_WT_mean_tpm)

MT_dwnsm_filtered_for_plots1_rna$log2_MT_initiation_corrected = as.numeric(MT_dwnsm_filtered_for_plots1_rna$log2_mut_initiation) - as.numeric(MT_dwnsm_filtered_for_plots1_rna$log2_MT_mean_tpm)

write.csv(MT_dwnsm_filtered_for_plots1_rna,
          "./MT_dwnsm_filtered_for_plots1_rna_corrected_RESULT2.csv",
          row.names = FALSE)


#make df for candidate selection----

MT_dwnsm_filtered_for_plots1_rna = read.csv("./MT_dwnsm_filtered_for_plots1_rna_corrected_RESULT2.csv",
                                            sep = ",",
                                            header = TRUE)

gene_anno = read.csv("StSt_and_U9_and_Control_info_with_different_levels_of_cleanness.txt",
                     sep = "\t",
                     header = TRUE)

colnames(gene_anno)

gene_anno = data.frame(gene_anno[,1:20])

MT_dwnsm_filtered_for_plots1_rna_gene_anno = inner_join(x = MT_dwnsm_filtered_for_plots1_rna,
                                                        y = gene_anno,
                                                        by = c("GeneID", "TranscriptID"))

sample_agg_seq = read.csv("./sample_agg_for_analysis_seq_mutant_1555.csv",
                          sep = ",",
                          header = TRUE)

colnames(sample_agg_seq)

MT_dwnsm_filtered_for_candidates = inner_join(x = MT_dwnsm_filtered_for_plots1_rna_gene_anno,
                                              y = sample_agg_seq,
                                              by = c("GeneID", "TranscriptID", "start_ID"))

write.csv(MT_dwnsm_filtered_for_candidates,
          "./MT_dwnsm_filtered_for_candidates_RESULT2.csv",
          row.names = FALSE)





