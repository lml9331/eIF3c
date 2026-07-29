#LLY
#uses result 1: filtered for initiation and elongation

#KD----
#load libraries----
library(dplyr)
library(ggplot2)
library(ggExtra)
library(Hmisc)
library(tidyr)

#PART1: make rna corrected file----
#load files----
raw_RNA = read.csv("./r01M1_sE-Ensembl-CDS eIF3cKD.tsv",
                   sep = "\t",
                   header = TRUE)

col1 = colnames(raw_RNA)[2:ncol(raw_RNA)]
col2 = c(rep("FP", times = 10), rep("mRNA", times = 10))
col3 = c(rep("WT", times = 6), rep("KD", times = 4), rep("WT", times = 6), rep("KD", times = 4))
id = c(1:6, 1:4, 1:6, 1:4)

tbl_design = data.frame(cbind(col1, col2, col3, id))

head(raw_RNA)
colnames(raw_RNA)[1] = "GeneID"
raw_RNA = raw_RNA[,c(1, 12:21)]
head(raw_RNA)
tbl_design

#TPM normalization----
#get gene lengths from gene anno file (SW)

gene_anno = read.csv("StSt_and_U9_and_Control_info_with_different_levels_of_cleanness.txt",
                     sep = "\t",
                     header = TRUE)

#use SW's genome file, add up UTR and CDS lengths to get RNA lengths
gene_anno$tx_length = as.numeric(gene_anno$X5.UTRLength) + as.numeric(gene_anno$CDSLength) + as.numeric(gene_anno$X3.UTRLength)

#join gene lengths to genes in raw rna counts
raw_RNA_anno = inner_join(x = raw_RNA,
                          y = gene_anno,
                          by = "GeneID")

foo = raw_RNA_anno[is.na(raw_RNA_anno$tx_length),]
#re-extract RNA counts, but now in same order as tx lengths
colnames(raw_RNA_anno)
counts = raw_RNA_anno %>%
  dplyr::select(GeneID,
                mRNA_nt_21,
                mRNA_nt_22,
                mRNA_nt_23,
                mRNA_nt_24,
                mRNA_nt_31,
                mRNA_nt_42,
                mRNA_c_21,
                mRNA_c_22,
                mRNA_c_23,
                mRNA_c_24)
rownames(counts) = counts$GeneID
counts = counts[,2:11]
# counts = as.numeric(counts)

tx_lengths = raw_RNA_anno$tx_length 

#TPM
#divide each value by column's sum (ie the total counts for each sample), and scale
rpk = counts / (tx_lengths / 1000) 
rpk = round(rpk, digits = 5)
head(rpk)
tpm = sweep(rpk, 2, colSums(rpk), "/") * 1e6 
tpm = round(tpm, digits = 5)
tpm$GeneID = rownames(tpm) 

tpm_WT = tpm %>%
  dplyr::select(GeneID,
                mRNA_nt_21,
                mRNA_nt_22,
                mRNA_nt_23,
                mRNA_nt_24,
                mRNA_nt_31,
                mRNA_nt_42)

tpm_WT$WT_mean_tpm = round((as.numeric(tpm_WT$mRNA_nt_21) + as.numeric(tpm_WT$mRNA_nt_22) + as.numeric(tpm_WT$mRNA_nt_23) + as.numeric(tpm_WT$mRNA_nt_24) + as.numeric(tpm_WT$mRNA_nt_31) + as.numeric(tpm_WT$mRNA_nt_42)) / 6, 5)


tpm_KD = tpm %>%
  dplyr::select(GeneID,
                mRNA_c_21,
                mRNA_c_22,
                mRNA_c_23,
                mRNA_c_24)

tpm_KD$KD_mean_tpm = round((as.numeric(tpm_KD$mRNA_c_21) + as.numeric(tpm_KD$mRNA_c_22) + as.numeric(tpm_KD$mRNA_c_23) +  as.numeric(tpm_KD$mRNA_c_24)) / 4, 5)

tpm_all_means = inner_join(x = tpm_WT,
                           y = tpm_KD,
                           by = "GeneID")

tpm_all_means = tpm_all_means %>%
  filter(WT_mean_tpm > 0 & KD_mean_tpm > 0)

tpm_all_means$log2_WT_mean_tpm = log2(as.numeric(tpm_all_means$WT_mean_tpm))
tpm_all_means$log2_KD_mean_tpm = log2(as.numeric(tpm_all_means$KD_mean_tpm))

tpm_all_means$RNA_log2fc = tpm_all_means$log2_KD_mean_tpm - tpm_all_means$log2_WT_mean_tpm

write.csv(tpm_all_means,
          "./tpm_all_means_KD.csv",
          row.names = FALSE)






#make rna corrected----

tpm_all_means = read.csv("tpm_all_means_KD.csv")
KD_dwnsm_filtered_for_plots1 = read.csv("./dwnsm_filtered_for_plots1_KD.csv",
                                        sep = ",",
                                        header = TRUE)

#genes must have rna reads to have riboseq reads
#cant just assign 0, that would mess iwth the fc for rna
#maybe just leave these out?
KD_dwnsm_filtered_for_plots1_rna = inner_join(x = KD_dwnsm_filtered_for_plots1,
                                              y = tpm_all_means,
                                              by = "GeneID")

colnames(tpm_all_means)
colnames(KD_dwnsm_filtered_for_plots1_rna)

foo = KD_dwnsm_filtered_for_plots1_rna[is.na(KD_dwnsm_filtered_for_plots1_rna$log2_WT_initiation_corrected),]

#downsm filtered for plots is a subset of gene anno, so when i join there shouldnt be any NAs, since RNA used gene anno file for normalization


KD_dwnsm_filtered_for_plots1_rna$corrected_init_log2fc_manual_avg = as.numeric(KD_dwnsm_filtered_for_plots1_rna$init_log2fc_manual_avg) - as.numeric(KD_dwnsm_filtered_for_plots1_rna$RNA_log2fc)

KD_dwnsm_filtered_for_plots1_rna$log2_WT_initiation_corrected = as.numeric(KD_dwnsm_filtered_for_plots1_rna$log2_WT_initiation) - as.numeric(KD_dwnsm_filtered_for_plots1_rna$log2_WT_mean_tpm)

KD_dwnsm_filtered_for_plots1_rna$log2_KD_initiation_corrected = as.numeric(KD_dwnsm_filtered_for_plots1_rna$log2_KD_initiation) - as.numeric(KD_dwnsm_filtered_for_plots1_rna$log2_KD_mean_tpm)

colnames(KD_dwnsm_filtered_for_plots1_rna)

write.csv(KD_dwnsm_filtered_for_plots1_rna,
          "./KD_dwnsm_filtered_for_plots1_rna_corrected.csv",
          row.names = FALSE)



#make df for candidate selection----

KD_dwnsm_filtered_for_plots1_rna = read.csv("./KD_dwnsm_filtered_for_plots1_rna_corrected.csv",
                                            sep = ",",
                                            header = TRUE)

gene_anno = read.csv("StSt_and_U9_and_Control_info_with_different_levels_of_cleanness.txt",
                     sep = "\t",
                     header = TRUE)

colnames(gene_anno)

gene_anno = data.frame(gene_anno[,1:20])

KD_dwnsm_filtered_for_plots1_rna_gene_anno = inner_join(x = KD_dwnsm_filtered_for_plots1_rna,
                                                        y = gene_anno,
                                                        by = c("GeneID", "TranscriptID"))


# KD_dwnsm_filtered_for_plots1_rna = read.csv("KD_dwnsm_filtered_for_plots1_rna_corrected.csv")

sample_agg_seq = read.csv("./sample_agg_for_analysis_seq_KD.csv",
                          sep = ",",
                          header = TRUE)

colnames(sample_agg_seq)

KD_dwnsm_filtered_for_candidates = inner_join(x = KD_dwnsm_filtered_for_plots1_rna_gene_anno,
                                              y = sample_agg_seq,
                                              by = c("GeneID", "TranscriptID", "start_ID"))

write.csv(KD_dwnsm_filtered_for_candidates,
          "./KD_dwnsm_filtered_for_candidates.csv",
          row.names = FALSE)




