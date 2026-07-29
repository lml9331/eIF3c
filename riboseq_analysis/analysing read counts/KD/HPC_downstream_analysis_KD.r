#HPC downstream analysis

library(tidyr)
library(dplyr)
library(ggplot2)
library(grid)
library(reshape2)
library(stringr)

#aggregate the downstream reads----
utr5_downstream_path =  "./downstream_counts/"
print("path")
print(utr5_downstream_path)

downstream_file_list = list.files(path = utr5_downstream_path)
#path for total counts recorded after eoxn loop

print(downstream_file_list)

#path total counts recorded before exon loop
path = utr5_downstream_path

downstream_df_list = str_sub(string = downstream_file_list, end = -5)
for (i in 1:length(downstream_df_list)){
  assign(x = downstream_df_list[i],
         value = read.csv( paste0(path, downstream_file_list[i]),
                           sep = ",",
                           header = TRUE))
}

print(downstream_df_list)

downstream_sample_ID = c()
downstream_conditions_list = c()
for(i in 1:length(downstream_df_list)){
  tmp = substr(x = downstream_df_list[i], start = 18, stop = (nchar(downstream_file_list[i]) -4)) #extract ID, remove .csv
  downstream_sample_ID[i] = tmp
  tmp2 = strsplit(downstream_sample_ID[i], "nt") #if nt is in the string, the string gets split into 2 strings.
  if (length(tmp2[[1]]) > 1){
    downstream_conditions_list[i] = "WT"
  }
  if (length(tmp2[[1]]) == 1){
    downstream_conditions_list[i] = "KD"
  }
}



# ##make test list of dfs for faster runs
# for(i in 1:length(downstream_df_list)){
#   df1 = get(downstream_df_list[i])
#   df1 = df1[1:4000,]
#   assign(x = downstream_df_list[i],
#          value = df1)
# }

print("check sample_ID list is same as rpf_list, and conditions list list corresponds")
downstream_file_list
downstream_sample_ID
downstream_conditions_list

file_sample_ID_condition = data.frame(cbind(downstream_file_list,
                                            downstream_sample_ID,
                                            downstream_conditions_list))
colnames(file_sample_ID_condition)[2] = "sample_ID"


gene_anno = read.csv("StSt_and_U9_and_Control_info_with_different_levels_of_cleanness.txt",
                     sep = "\t",
                     header = TRUE)

#5'UTR
start_codons = read.csv("utr5_start_positions.csv",
                        sep =",",
                        header = TRUE)

gene_anno_starts = inner_join(x = gene_anno,
                              y = start_codons,
                              by = "TranscriptID")

gene_anno_starts$txStart = as.numeric(gene_anno_starts$txStart)
gene_anno_starts$txEnd = as.numeric(gene_anno_starts$txEnd)


#transform----
KD_list = downstream_df_list[c(1, 2, 3, 9)]
KD_sample_id = c("FP_c5_R1",
                 "FP_c6_R1",
                 "FP_c7_R1",
                 "KP3_FP_c_4_R1")
WT_list = downstream_df_list[c(4, 5, 6, 7, 8, 10)]
WT_sample_id = c("FP_nt_1_R1",
                 "FP_nt_55_R1",
                 "FP_nt_56_R1",
                 "FP_nt_57_R1",
                 "KP2_FP_nt_2_R1",
                 "KP3_FP_nt_4_R1")
## remove the NA first row and join KDs
KD1 = get(KD_list[[1]])
# KD1[, 3:32][is.na(KD1[,3:32])] = 0 
KD1[, 3:32][KD1[, 3:32] < 0] = 0 #if negative, set to 0
KD1 = KD1[2:nrow(KD1),] #get rid of NA in first row
new_colnames = paste0(colnames(KD1)[3:32], "_", KD_sample_id[1])
colnames(KD1)[3:32] = new_colnames

KD2 = get(KD_list[[2]])
# KD2[, 3:32][is.na(KD2[,3:32])] = 0 
KD2[, 3:32][KD2[, 3:32] < 0] = 0 
KD2 = KD2[2:nrow(KD2),]
new_colnames = paste0(colnames(KD2)[3:32], "_", KD_sample_id[2])
colnames(KD2)[3:32] = new_colnames

KD_join = full_join(x = KD1,
                    y = KD2,
                    by = c("GeneID", "start_ID"))

print("here1")

for(i in 3:length(KD_list)){
  df1 = get(KD_list[[i]])
  # df1[, 3:32][is.na(df1[,3:32])] = 0 
  df1[, 3:32][df1[, 3:32] < 0] = 0 
  df1 = df1[2:nrow(df1),]
  new_colnames = paste0(colnames(df1)[3:32], "_", KD_sample_id[i])
  colnames(df1)[3:32] = new_colnames
  KD_join = full_join(x = KD_join,
                      y = df1,
                      by = c("GeneID", "start_ID"))
}

KD_join_long <- KD_join %>%
  pivot_longer(
    cols = 3:ncol(KD_join),
    names_to = "position_sample_ID",
    values_to = "recorded_RPF"
  )



test_KD_df = KD_join_long

print("here2")

# foo = unique(test_KD_df$position_sample_ID)[1]
# 
# str_array <- strsplit(foo, "_")[[1]]
# length(str_array)
# if(str_array[2] == "negative"){
#   # position_str = paste0(str_array[2], str_array[3])
#   # position = gsub(pattern = "negative", 
#   #                 x = position_str,
#   #                 replacement = "-")
#   position_str = paste0(str_array[3])
#   position = -as.numeric(position_str)
#   sample_ID = paste0(str_array[4:length(str_array)], collapse = "_")
# } else if (str_array[2] != "negative"){
#   position = as.numeric(str_array[2])
#   sample_ID = paste0(str_array[3:length(str_array)], collapse = "_")
# }

position_sample_ID_col = test_KD_df$position_sample_ID

#search for string of any character, underscore, at least one "negative_"
#followed by at most 1 number
#replace the num 
position = as.numeric(sub("^[^_]+_(negative_)?([0-9]+)_(.*)", "\\2", position_sample_ID_col))
sample_ID_extracted = sub("^[^_]+_(negative_)?([0-9]+)_(.*)", "\\3", position_sample_ID_col)

#apply sign
test_KD_df$position = ifelse(grepl("negative", position_sample_ID_col), -position, position)
test_KD_df$sample_ID = sample_ID_extracted

#get table mapping condition to sample ID
sample_ID_condtion = file_sample_ID_condition[,2:3]

KD_df_samples = left_join(x = test_KD_df,
                          y = sample_ID_condtion,
                          by = "sample_ID")

unique(test_KD_df$sample_ID)
unique(KD_join_long$position_sample_ID)


print("here3")

## remove the NA first row and join KDs
WT1 = get(WT_list[[1]])
# KD1[, 3:32][is.na(KD1[,3:32])] = 0 
WT1[, 3:32][WT1[, 3:32] < 0] = 0 #if negative, set to 0
WT1 = WT1[2:nrow(WT1),] #get rif of NA in first row
new_colnames = paste0(colnames(WT1)[3:32], "_", WT_sample_id[1])
colnames(WT1)[3:32] = new_colnames

WT2 = get(WT_list[[2]])
# KD2[, 3:32][is.na(KD2[,3:32])] = 0 
WT2[, 3:32][WT2[, 3:32] < 0] = 0 
WT2 = WT2[2:nrow(WT2),]
new_colnames = paste0(colnames(WT2)[3:32], "_", WT_sample_id[2])
colnames(WT2)[3:32] = new_colnames

WT_join = full_join(x = WT1,
                    y = WT2,
                    by = c("GeneID", "start_ID"))

for(i in 3:length(WT_list)){
  df1 = get(WT_list[[i]])
  # df1[, 3:32][is.na(df1[,3:32])] = 0 
  df1[, 3:32][df1[, 3:32] < 0] = 0 
  df1 = df1[2:nrow(df1),]
  new_colnames = paste0(colnames(df1)[3:32], "_", WT_sample_id[i])
  colnames(df1)[3:32] = new_colnames
  WT_join = full_join(x = WT_join,
                      y = df1,
                      by = c("GeneID", "start_ID"))
}

WT_join_long <- WT_join %>%
  pivot_longer(
    cols = 3:ncol(WT_join),
    names_to = "position_sample_ID",
    values_to = "recorded_RPF"
  )

test_WT_df = WT_join_long

write.csv(WT_join_long, 
          "./WT_join_long_KD.csv",
          row.names = FALSE)

position_sample_ID_col = test_WT_df$position_sample_ID

#search for string of any character, underscore, at least one "negative_"
#followed by at most 1 number
#replace the num 
WT_position = as.numeric(sub("^[^_]+_(negative_)?([0-9]+)_(.*)", "\\2", position_sample_ID_col))
sample_ID_extracted = sub("^[^_]+_(negative_)?([0-9]+)_(.*)", "\\3", position_sample_ID_col)

print("here4")

#apply sign
#test_WT_df = test_WT_df %>% #remove NA to make table smaller, NAs are missing values anyway
#  filter(!(is.na(recorded_RPF)))

print("here5")

test_WT_df$position = ifelse(grepl("negative", position_sample_ID_col), -WT_position, WT_position)
test_WT_df$sample_ID = sample_ID_extracted

#get table mapping condition to sample ID
sample_ID_condtion = file_sample_ID_condition[,2:3]

WT_df_samples = left_join(x = test_WT_df,
                          y = sample_ID_condtion,
                          by = "sample_ID")

unique(WT_df_samples$sample_ID)
unique(WT_join_long$position_sample_ID)

write.csv(WT_df_samples,
          "./WT_df_samples_KD.csv",
          row.names = FALSE)

write.csv(KD_df_samples,
          "./KD_df_samples_KD.csv",
          row.names = FALSE)

print("here6")


#i/e ratios----

nts_keep = c(-9:-1)

WT_df_downstream = WT_df_samples
# WT_df_downstream = WT_df_downstream[1:100000,]

KD_df_downstream = KD_df_samples
# KD_df_downstream = KD_df_downstream[1:100000,]

WT_df_downstream = WT_df_downstream %>% 
  filter(position %in% nts_keep)

KD_df_downstream = KD_df_downstream %>% 
  filter(position %in% nts_keep)

colnames(WT_df_downstream)[7] = "condition"
colnames(KD_df_downstream)[7] = "condition"


WT_df_downstream = WT_df_downstream %>%
  group_by(GeneID, start_ID, position) %>%
  mutate(avg_read = round(sum(recorded_RPF, na.rm = TRUE)/6, 9),
         med_read = median(recorded_RPF)) %>%
  ungroup()

KD_df_downstream = KD_df_downstream %>%
  group_by(GeneID, start_ID, position) %>%
  mutate(avg_read = round(sum(recorded_RPF, na.rm = TRUE)/4, 9),
         med_read = median(recorded_RPF)) %>%
  ungroup() 


WT_avg_pos_read = WT_df_downstream %>% 
  dplyr::select(GeneID, start_ID, position, avg_read) %>% 
  distinct()
colnames(WT_avg_pos_read)[4] = "WT_avg_position_read"


KD_avg_pos_read = KD_df_downstream %>% 
  dplyr::select(GeneID, start_ID, position, avg_read) %>% 
  distinct()
colnames(KD_avg_pos_read)[4] = "KD_avg_position_read"


WT_avg_pos_read_wide = WT_avg_pos_read %>% 
  pivot_wider(names_from = position,
              values_from = WT_avg_position_read)
colnames(WT_avg_pos_read_wide)[3:12] = paste0(colnames(WT_avg_pos_read_wide)[3:12], "_WT")
WT_avg_pos_read_wide = distinct(WT_avg_pos_read_wide)

KD_avg_pos_read_wide = KD_avg_pos_read %>% 
  pivot_wider(names_from = position,
              values_from = KD_avg_position_read)
colnames(KD_avg_pos_read_wide)[3:12] = paste0(colnames(KD_avg_pos_read_wide)[3:12], "_KD")
KD_avg_pos_read_wide = distinct(KD_avg_pos_read_wide)

avg_pos_counts = full_join(x = WT_avg_pos_read_wide,
                           y = KD_avg_pos_read_wide,
                           by = c("GeneID", "start_ID")) %>%
  distinct()

# avg_pos_counts = full_join(x = WT_avg_pos_read,
#                            y = KD_avg_pos_read,
#                            by = c("GeneID", "start_ID", "position")) %>% 
#   distinct()

# avg_pos_counts_wide = avg_pos_counts %>% 
#   pivot_wider(names_from = c(position, condition.x, condition.y),
#               values_from = c(WT_avg_position_read,KD_avg_position_read )) %>% 
#   distinct()

WT_raw_counts_9 = WT_df_downstream %>% 
  select(GeneID, start_ID, position_sample_ID, recorded_RPF) %>% 
  pivot_wider(names_from = position_sample_ID,
              values_from = recorded_RPF)

KD_raw_counts_9 = KD_df_downstream %>% 
  select(GeneID, start_ID, position_sample_ID, recorded_RPF) %>% 
  pivot_wider(names_from = position_sample_ID,
              values_from = recorded_RPF)

position_counts = full_join(x = WT_raw_counts_9,
                            y = KD_raw_counts_9,
                            by = c("GeneID", "start_ID"))
position_counts = distinct(position_counts)
#use this to get ratios
WT_df_downstream_agg = WT_df_downstream %>% 
  select(GeneID, start_ID, position, condition, avg_read) %>% 
  distinct()

#join the sample_agg p site to get i
#e = avg(avg -9 to avg -4)
#get i+pc / e + pc

sample_agg_for_analysis = read.csv("./sample_agg_for_analysis_KD.csv",
                                   sep = ",",
                                   header = TRUE)

psite_WT = sample_agg_for_analysis %>% 
  select(GeneID, start_ID, WT_manual_avg)

psite_KD = sample_agg_for_analysis %>% 
  select(GeneID, start_ID, KD_manual_avg)

#ratios for WT
#left join with p site on the lhs: we want ratios for teh occupied starts only
#if the start has elongation but no initiation then are we interested? for now i ruled them out
WT_ratios = left_join(x = psite_WT,
                      y = WT_df_downstream_agg,
                      by = c("GeneID", "start_ID"))

WT_min1 = WT_ratios %>% 
  select(avg_read, WT_manual_avg) %>% 
  filter(avg_read > 0) %>% 
  filter(WT_manual_avg> 0)
WT_min2 = min(WT_min1)
# pc = 0.5*min2


KD_df_downstream_agg = KD_df_downstream %>% 
  select(GeneID, start_ID, position, condition, avg_read) %>% 
  distinct()

KD_ratios = left_join(x = psite_KD,
                      y = KD_df_downstream_agg,
                      by = c("GeneID", "start_ID"))

KD_min1 = KD_ratios %>% 
  select(avg_read, KD_manual_avg) %>% 
  filter(avg_read > 0) %>% 
  filter(KD_manual_avg> 0)
KD_min2 = min(KD_min1)
# pc = 0.5*min2
pc = (min(WT_min2, KD_min2))*0.5

print("pseudocount")
print(pc) #0.0008333335

next_2_codons = c(-9:-4)

WT_ratios$initiation = WT_ratios$WT_manual_avg + pc

#get only the nts that count for elongation, get avg of those avg reads
WT_ratios_calc = WT_ratios %>% 
  filter(position %in% next_2_codons) %>% 
  group_by(GeneID, start_ID) %>% 
  mutate(avg_next_2_codons = round(sum(avg_read, na.rm = TRUE)/6, 9)) %>% #this counts the 0's
  ungroup() %>% 
  select(GeneID, start_ID, initiation, avg_next_2_codons) %>% 
  distinct()



WT_ratios_calc$elongation = WT_ratios_calc$avg_next_2_codons + pc


WT_ratios_calc$i_to_e_ratio = round((WT_ratios_calc$initiation / WT_ratios_calc$elongation), 9)


head(WT_ratios_calc)

colnames(WT_ratios_calc)[3:6] = paste0("WT_", colnames(WT_ratios_calc)[3:6])

#ratios for KD


next_2_codons = c(-9:-4)

KD_ratios$initiation = KD_ratios$KD_manual_avg + pc

#get only the nts that count for elongation, get avg of those avg reads
KD_ratios_calc = KD_ratios %>% 
  filter(position %in% next_2_codons) %>% 
  group_by(GeneID, start_ID) %>% 
  mutate(avg_next_2_codons = round(sum(avg_read, na.rm = TRUE)/6, 9)) %>% #this counts the 0's
  ungroup() %>% 
  select(GeneID, start_ID, initiation, avg_next_2_codons) %>% 
  distinct()



KD_ratios_calc$elongation = KD_ratios_calc$avg_next_2_codons + pc


KD_ratios_calc$i_to_e_ratio = round((KD_ratios_calc$initiation / KD_ratios_calc$elongation), 9)


head(KD_ratios_calc)

print("here7")

colnames(KD_ratios_calc)[3:6] = paste0("KD_", colnames(KD_ratios_calc)[3:6])

#join the ratios on gene id and start id
ratios_joined = full_join(x = WT_ratios_calc,
                          y = KD_ratios_calc,
                          by = c("GeneID", "start_ID"))

ratios_joined = distinct(ratios_joined)

ratios_joined$WT_lg_i_to_e_ratio = round(log2(ratios_joined$WT_i_to_e_ratio), 9)
ratios_joined$KD_lg_i_to_e_ratio = round(log2(ratios_joined$KD_i_to_e_ratio), 9)
ratios_joined$log_KD_ratio_WT_ratio = round((ratios_joined$KD_lg_i_to_e_ratio - ratios_joined$WT_lg_i_to_e_ratio), 9)

# dwnsm other metrics----
sample_ID = c("FP_c5_R1",
              "FP_c6_R1",
              "FP_c7_R1",
              "KP3_FP_c_4_R1",
              "FP_nt_1_R1",
              "FP_nt_55_R1",
              "FP_nt_56_R1",
              "FP_nt_57_R1",
              "KP2_FP_nt_2_R1",
              "KP3_FP_nt_4_R1")
condition = c(rep("KD", 4), rep("WT", 6))

conditions_df = data.frame(cbind(sample_ID, condition))

WT_df_downstream = WT_df_samples
KD_df_downstream = KD_df_samples

# WT_df_downstream = read.csv("./WT_df_samples_KD.csv",
#                             sep = ",",
#                             header = TRUE)
# 
# KD_df_downstream = read.csv("./KD_df_samples_KD.csv",
#                             sep = ",",
#                             header = TRUE)

#per position
# WT_df_downstream_non0 = WT_df_downstream %>% 
#   filter(recorded_RPF > 0) %>% 
#   group_by(GeneID, start_ID, position) %>% 
#   mutate(WT_downstream_non0_count_per_position = n(),
#          WT_downstream_max_non0_per_position = max(recorded_RPF),
#          WT_downstream_min_non0_per_position = min(recorded_RPF)) %>% 
#   select(GeneID, 
#          start_ID,
#          position,
#          position_sample_ID,
#          sample_ID,
#          WT_downstream_non0_count_per_position, 
#          WT_downstream_max_non0_per_position,
#          WT_downstream_min_non0_per_position, 
#          recorded_RPF) %>%
#   distinct()
# 
# WT_df_downstream = WT_df_downstream %>% 
#   select(-recorded_RPF) %>% 
#   mutate(WT_frame = position %% 3)
# 
# WT_df_downstream_metrics = left_join(x = WT_df_downstream,
#                                      y = WT_df_downstream_non0,
#                                      by = c("GeneID", "start_ID", "sample_ID", "position", "position_sample_ID")) %>% 
#   distinct()
# 
# #per start codon (i and e)
# #if position is NA, then it means there was no downstream count for it, only the p site avg
# # WT_df_downstream_metrics_all = left_join(x = ratios_joined,
# #                                      y = WT_df_downstream_metrics,
# #                                      by = c("GeneID", "start_ID")) %>% 
# # distinct()
# 
# minus9_to_minus1 = c(-9:-1)
# minus9_to_minus4 = c(-9:-4)#this one reflects the avg for elongation
# #how many of the 9 nts in elongation have a non0?
# #metrics from initiation are in sample agg
# WT_df_downstream_non0_start_9 = WT_df_downstream_metrics %>% 
#   filter(position %in% minus9_to_minus1) %>%
#   filter(recorded_RPF > 0) %>% 
#   group_by(GeneID, start_ID) %>% 
#   mutate(WT_downstream_non0_count_9to1_per_start = n(),
#          WT_downstream_max_9to1_per_start = round(max(recorded_RPF), 2),
#          WT_downstream_min_9to1_per_start = round(min(recorded_RPF), 2)) %>%
#   ungroup() %>% 
#   select(GeneID,
#          start_ID,
#          position,
#          position_sample_ID,
#          sample_ID,
#          WT_downstream_non0_count_9to1_per_start, 
#          WT_downstream_max_9to1_per_start,
#          WT_downstream_min_9to1_per_start,
#          recorded_RPF)
# 
# WT_df_downstream_non0_start_6 = WT_df_downstream_metrics %>% 
#   filter(position %in% minus9_to_minus4) %>%
#   filter(recorded_RPF > 0) %>% 
#   group_by(GeneID, start_ID) %>% 
#   mutate(WT_downstream_non0_9to4_count_per_start = n(),
#          WT_downstream_max_9to4_per_start = round(max(recorded_RPF), 2),
#          WT_downstream_min_9to4_per_start = round(min(recorded_RPF), 2)) %>%
#   group_by(GeneID, start_ID) %>% 
#   select(GeneID,
#          start_ID,
#          position,
#          position_sample_ID,
#          sample_ID,
#          WT_downstream_non0_9to4_count_per_start,
#          WT_downstream_max_9to4_per_start,
#          WT_downstream_min_9to4_per_start) %>% 
#   distinct()
# 
# 
# WT_df_downstream_non0_start_9 %>% 
#   filter(GeneID == "ENSG00000000003")
# 
# WT_per_start_metrics = left_join(x = WT_df_downstream_non0_start_9,
#                                  y = WT_df_downstream_non0_start_6,
#                                  by = c("GeneID", "start_ID", "position", "position_sample_ID", "sample_ID"))
# 
# WT_df_downstream_metrics_to_join = WT_df_downstream_metrics %>% 
#   filter(position %in% minus9_to_minus1)
# 
# WT_metrics = left_join(x = WT_df_downstream_metrics_to_join,
#                        y = WT_per_start_metrics,
#                        by = c("GeneID", "start_ID", "position", "position_sample_ID", "sample_ID")) %>%
#   distinct()
# 
# 
# #get metrics on KD counts
# 
# KD_df_downstream_non0 = KD_df_downstream %>% 
#   filter(recorded_RPF > 0) %>% 
#   group_by(GeneID, start_ID, position) %>% 
#   mutate(KD_downstream_non0_count_per_position = n(),
#          KD_downstream_max_non0_per_position = round(max(recorded_RPF), 2),
#          KD_downstream_min_non0_per_position = round(min(recorded_RPF), 2)) %>% 
#   select(GeneID, 
#          start_ID,
#          position,
#          position_sample_ID,
#          sample_ID,
#          KD_downstream_non0_count_per_position, 
#          KD_downstream_max_non0_per_position,
#          KD_downstream_min_non0_per_position, 
#          recorded_RPF) %>%
#   distinct()
# 
# KD_df_downstream = KD_df_downstream %>% 
#   select(-recorded_RPF) %>% 
#   mutate(KD_frame = position %% 3)
# 
# KD_df_downstream_metrics = left_join(x = KD_df_downstream,
#                                      y = KD_df_downstream_non0,
#                                      by = c("GeneID", "start_ID", "sample_ID", "position", "position_sample_ID")) %>% 
#   distinct()
# 
# #per start codon (i and e)
# #if position is NA, then it means there was no downstream count for it, only the p site avg
# # KD_df_downstream_metrics_all = left_join(x = ratios_joined,
# #                                      y = KD_df_downstream_metrics,
# #                                      by = c("GeneID", "start_ID"))
# minus9_to_minus1 = c(-9:-1)
# minus9_to_minus4 = c(-9:-4)#this one reflects the avg for elongation
# #how many of the 9 nts in elongation have a non0?
# #metrics from initiation are in sample agg
# KD_df_downstream_non0_start_9 = KD_df_downstream_metrics %>% 
#   filter(position %in% minus9_to_minus1) %>%
#   filter(recorded_RPF > 0) %>% 
#   group_by(GeneID, start_ID) %>% 
#   mutate(KD_downstream_non0_9to1_count_per_start = n(),
#          KD_downstream_max_9to1_per_start = round(max(recorded_RPF), 2),
#          KD_downstream_min_9to1_per_start = round(min(recorded_RPF), 2)) %>%
#   ungroup() %>% 
#   select(GeneID,
#          start_ID,
#          position,
#          position_sample_ID,
#          sample_ID,
#          KD_downstream_non0_9to1_count_per_start, 
#          KD_downstream_max_9to1_per_start,
#          KD_downstream_min_9to1_per_start,
#          recorded_RPF)
# 
# KD_df_downstream_non0_start_6 = KD_df_downstream_metrics %>% 
#   filter(position %in% minus9_to_minus4) %>%
#   filter(recorded_RPF > 0) %>% 
#   group_by(GeneID, start_ID) %>% 
#   mutate(KD_downstream_non0_9to4_count_per_start = n(),
#          KD_downstream_max_9to4_per_start = round(max(recorded_RPF), 2),
#          KD_downstream_min_9to4_per_start = round(min(recorded_RPF), 2)) %>%
#   group_by(GeneID, start_ID) %>% 
#   select(GeneID,
#          start_ID,
#          position,
#          position_sample_ID,
#          sample_ID,
#          KD_downstream_non0_9to4_count_per_start,
#          KD_downstream_max_9to4_per_start,
#          KD_downstream_min_9to4_per_start) %>% 
#   distinct()
# 
# 
# KD_df_downstream_non0_start_9 %>% 
#   filter(GeneID == "ENSG00000000003")
# 
# print("here8")
# 
# #join each KD
# 
# KD_per_start_metrics = left_join(x = KD_df_downstream_non0_start_9,
#                                  y = KD_df_downstream_non0_start_6,
#                                  by = c("GeneID", "start_ID", "position", "position_sample_ID", "sample_ID"))
# 
# KD_df_downstream_metrics_to_join = KD_df_downstream_metrics %>% 
#   filter(position %in% minus9_to_minus1)
# 
# KD_metrics = left_join(x = KD_df_downstream_metrics_to_join,
#                        y = KD_per_start_metrics,
#                        by = c("GeneID", "start_ID", "position", "position_sample_ID", "sample_ID")) %>%
#   distinct()
# 
# ###join wt and kd
# colnames(WT_metrics)
# WT_metrics = WT_metrics %>% 
#   select(-recorded_RPF.y)
# colnames(WT_metrics)[11] = "WT_recorded_RPF"
# 
# colnames(KD_metrics)
# KD_metrics = KD_metrics %>% 
#   select(-recorded_RPF.y)
# colnames(KD_metrics)[11] = "KD_recorded_RPF"

print("here10")

# tables to make:
# 1. table with everything:
# - sample_agg_for_analysis
# - ratios_joined (ratios)
# - WT_raw_counts_9 (convert to wide)
# - KD_raw_counts_9 (convert to wide)
# neg9_to_neg1_counts = full_join(x = WT_raw_counts_9,
#                                 y = KD_raw_counts_9,
#                                 by = c("GeneID", "start_ID"))
# 
# print("here11")

WT_KD_ratios_psite_all = left_join(x = sample_agg_for_analysis,
                                   y = ratios_joined,
                                   by = c("GeneID", "start_ID"))
print("here12")
downsm_ratios_psite_all = left_join(x = WT_KD_ratios_psite_all,
                                    y = avg_pos_counts,
                                    by = c("GeneID", "start_ID"))
print("here13")

write.csv(downsm_ratios_psite_all,
          "./downsm_ratios_psite_all_KD.csv",
          row.names = FALSE)

# 2. table with only occupied starts, joined to downstream metrics
# - sample_agg_for_analysis_occupied
# - ratios_joined
# - WT_raw_counts_9 (convert to wide)
# - KD_raw_counts_9 (convert to wide)

sample_agg_for_analysis_occupied = sample_agg_for_analysis %>% 
  filter(KD_non0_count >= 3 | WT_non0_count >= 3)

print("nrow(sample_agg_for_analysis_occupied)")
nrow(sample_agg_for_analysis_occupied)
print("here14")
# neg9_to_neg1_counts = full_join(x = WT_raw_counts_9,
#                                 y = KD_raw_counts_9,
#                                 by = c("GeneID", "start_ID"))
WT_KD_ratios_psite_occupied = left_join(x = sample_agg_for_analysis_occupied,
                                        y = ratios_joined,
                                        by = c("GeneID", "start_ID"))

print("here15")
downsm_ratios_psite_occupied = left_join(x = WT_KD_ratios_psite_occupied,
                                         y = avg_pos_counts,
                                         by = c("GeneID", "start_ID"))

print("here16")
write.csv(downsm_ratios_psite_occupied,
          "./downsm_ratios_psite_occupied_KD.csv",
          row.names = FALSE)

print("here17")
# #3. metrics table for each position
# 
# WT_KD_metrics = full_join(x = WT_metrics,
#                           y = KD_metrics,
#                           by = c("GeneID", "start_ID", "position", "position_sample_ID", "sample_ID")) %>% 
#   distinct()
# 
print("here18")
# 
# write.csv(WT_KD_metrics,
#           "./WT_KD_metrics_KD.csv",
#           row.names = FALSE)

print("here19")
print("end of script")


# #test
# 
# pc = 0.000833333333333335
# foo = downsm_ratios_psite_occupied %>% 
#   filter(GeneID == "ENSG00000004139")
# 
# KD_ratios_calc$i_to_e_ratio = round((KD_ratios_calc$KD_initiation[9] / KD_ratios_calc$KD_elongation[9]), 9)
