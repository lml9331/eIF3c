#HPC downstream analysis

library(tidyr)
library(dplyr)
library(ggplot2)
library(grid)
library(reshape2)
library(stringr)

#aggregate the downstream reads----
utr5_downstream_path =  "./downstream_counts/"

#test on KD, mut data too big
print("path")
print(utr5_downstream_path)

downstream_file_list = list.files(path = utr5_downstream_path)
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




# 
# downstream_sample_ID = c()
# downstream_conditions_list = c()
# for(i in 1:length(downstream_df_list)){
#   tmp = substr(x = downstream_df_list[i], start = 22, stop = (nchar(downstream_df_list[i]) -4)) #extract ID, remove .csv
#   downstream_sample_ID[i] = tmp
#   tmp2 = strsplit(downstream_sample_ID[i], "WT") #if nt is in the string, the string gets split into 2 strings. 
#   if (length(tmp2[[1]]) > 1){
#     downstream_conditions_list[i] = "WT"
#   }
#   if (length(tmp2[[1]]) == 1){
#     downstream_conditions_list[i] = "mut"
#   }
# }

print("the file name assumes a input file pattern of downstream_reads_5G81_S699.csv, if its different, will need to change the start parameter in subtsr below")

downstream_sample_ID = c()
downstream_conditions_list = c()
for(i in 1:length(downstream_df_list)){
  tmp = substr(x = downstream_df_list[i], start = 17, stop = (nchar(downstream_df_list[i]) -4)) #extract ID, remove .csv
  # sample_ID[i] = tmp
  tmp2 = strsplit(tmp, "WT") #if nt is in the string, the string gets split into 2 strings.
  if (length(tmp2[[1]]) > 1){
    downstream_conditions_list[i] = "WT"
    downstream_sample_ID[i] = substr(tmp, start = 1, stop = 3)
  }
  if (length(tmp2[[1]]) == 1){
    downstream_conditions_list[i] = "mut"
    downstream_sample_ID[i] = substr(tmp, start = 1, stop = 4)
  }
}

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

start_codons = read.csv("utr5_start_positions.csv",
                        sep =",",
                        header = TRUE)

gene_anno_starts = inner_join(x = gene_anno,
                              y = start_codons,
                              by = "TranscriptID")

gene_anno_starts$txStart = as.numeric(gene_anno_starts$txStart)
gene_anno_starts$txEnd = as.numeric(gene_anno_starts$txEnd)


#transform----
mut_list = downstream_df_list[c(1, 2, 3)]
mut_sample_id = c("mut_5G81",
                 "mut_5G82",
                 "mut_5G83")
WT_list = downstream_df_list[c(4, 5, 6)]
WT_sample_id = c("WT1",
                 "WT2",
                 "WT3")
## remove the NA first row and join muts
mut1 = get(mut_list[[1]])
# mut1[, 3:32][is.na(mut1[,3:32])] = 0 
mut1[, 3:32][mut1[, 3:32] < 0] = 0 #if negative, set to 0
mut1 = mut1[2:nrow(mut1),] #get rif of NA in first row
new_colnames = paste0(colnames(mut1)[3:32], "_", mut_sample_id[1])
colnames(mut1)[3:32] = new_colnames

mut2 = get(mut_list[[2]])
# mut2[, 3:32][is.na(mut2[,3:32])] = 0 
mut2[, 3:32][mut2[, 3:32] < 0] = 0 
mut2 = mut2[2:nrow(mut2),]
new_colnames = paste0(colnames(mut2)[3:32], "_", mut_sample_id[2])
colnames(mut2)[3:32] = new_colnames

mut_join = full_join(x = mut1,
                    y = mut2,
                    by = c("GeneID", "start_ID"))

print("here1")

for(i in 3:length(mut_list)){
  df1 = get(mut_list[[i]])
  # df1[, 3:32][is.na(df1[,3:32])] = 0 
  df1[, 3:32][df1[, 3:32] < 0] = 0 
  df1 = df1[2:nrow(df1),]
  new_colnames = paste0(colnames(df1)[3:32], "_", mut_sample_id[i])
  colnames(df1)[3:32] = new_colnames
  mut_join = full_join(x = mut_join,
                      y = df1,
                      by = c("GeneID", "start_ID"))
}

mut_join_long <- mut_join %>%
  pivot_longer(
    cols = 3:ncol(mut_join),
    names_to = "position_sample_ID",
    values_to = "recorded_RPF"
  )



test_mut_df = mut_join_long

print("here2")

# foo = unique(test_mut_df$position_sample_ID)[1]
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


position_sample_ID_col = test_mut_df$position_sample_ID

#search for string of any character, underscore, at least one "negative_"
#followed by at most 1 number
#replace the num 
position = as.numeric(sub("^[^_]+_(negative_)?([0-9]+)_(.*)", "\\2", position_sample_ID_col))
sample_ID_extracted = sub("^[^_]+_(negative_)?([0-9]+)_(.*)", "\\3", position_sample_ID_col)

#apply sign
test_mut_df$position = ifelse(grepl("negative", position_sample_ID_col), -position, position)
test_mut_df$sample_ID = sample_ID_extracted

#get table mapping condition to sample ID
sample_ID_condtion = file_sample_ID_condition[,2:3]

mut_df_samples = left_join(x = test_mut_df,
                          y = sample_ID_condtion,
                          by = "sample_ID")

unique(test_mut_df$sample_ID)
unique(mut_join_long$position_sample_ID)


print("here3")

## remove the NA first row and join muts
WT1 = get(WT_list[[1]])
# mut1[, 3:32][is.na(mut1[,3:32])] = 0 
WT1[, 3:32][WT1[, 3:32] < 0] = 0 #if negative, set to 0
WT1 = WT1[2:nrow(WT1),] #get rif of NA in first row
new_colnames = paste0(colnames(WT1)[3:32], "_", WT_sample_id[1])
colnames(WT1)[3:32] = new_colnames

WT2 = get(WT_list[[2]])
# mut2[, 3:32][is.na(mut2[,3:32])] = 0 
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
          "./WT_join_long_mut.csv",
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
          "./WT_df_samples_mutant.csv",
          row.names = FALSE)

write.csv(mut_df_samples,
          "./mut_df_samples_mutant.csv",
          row.names = FALSE)

print("here6")


#i/e ratios----

WT_df_samples = read.csv("WT_df_samples_mutant.csv")
mut_df_samples = read.csv("mut_df_samples_mutant.csv")

nts_keep = c(-9:-1)

WT_df_downstream = WT_df_samples
# WT_df_downstream = WT_df_downstream[1:100000,]

mut_df_downstream = mut_df_samples
# mut_df_downstream = mut_df_downstream[1:100000,]

WT_df_downstream = WT_df_downstream %>% 
  filter(position %in% nts_keep)

mut_df_downstream = mut_df_downstream %>% 
  filter(position %in% nts_keep)

colnames(WT_df_downstream)[7] = "condition"
colnames(mut_df_downstream)[7] = "condition"


WT_df_downstream = WT_df_downstream %>%
  group_by(GeneID, start_ID, position) %>%
  mutate(avg_read = round(sum(recorded_RPF, na.rm = TRUE)/3, 9),
         med_read = median(recorded_RPF)) %>%
  ungroup()

mut_df_downstream = mut_df_downstream %>%
  group_by(GeneID, start_ID, position) %>%
  mutate(avg_read = round(sum(recorded_RPF, na.rm = TRUE)/3, 9),
         med_read = median(recorded_RPF)) %>%
  ungroup() 


WT_avg_pos_read = WT_df_downstream %>% 
  dplyr::select(GeneID, start_ID, position, avg_read) %>% 
  distinct()
colnames(WT_avg_pos_read)[4] = "WT_avg_position_read"


mut_avg_pos_read = mut_df_downstream %>% 
  dplyr::select(GeneID, start_ID, position, avg_read) %>% 
  distinct()
colnames(mut_avg_pos_read)[4] = "mut_avg_position_read"


WT_avg_pos_read_wide = WT_avg_pos_read %>% 
  pivot_wider(names_from = position,
              values_from = WT_avg_position_read)
colnames(WT_avg_pos_read_wide)[3:12] = paste0(colnames(WT_avg_pos_read_wide)[3:12], "_WT")
WT_avg_pos_read_wide = distinct(WT_avg_pos_read_wide)

mut_avg_pos_read_wide = mut_avg_pos_read %>% 
  pivot_wider(names_from = position,
              values_from = mut_avg_position_read)
colnames(mut_avg_pos_read_wide)[3:12] = paste0(colnames(mut_avg_pos_read_wide)[3:12], "_mut")
mut_avg_pos_read_wide = distinct(mut_avg_pos_read_wide)

avg_pos_counts = full_join(x = WT_avg_pos_read_wide,
                           y = mut_avg_pos_read_wide,
                           by = c("GeneID", "start_ID")) %>%
  distinct()

# avg_pos_counts = full_join(x = WT_avg_pos_read,
#                            y = mut_avg_pos_read,
#                            by = c("GeneID", "start_ID", "position")) %>% 
#   distinct()

# avg_pos_counts_wide = avg_pos_counts %>% 
#   pivot_wider(names_from = c(position, condition.x, condition.y),
#               values_from = c(WT_avg_position_read,mut_avg_position_read )) %>% 
#   distinct()

WT_raw_counts_9 = WT_df_downstream %>% 
  dplyr::select(GeneID, start_ID, position_sample_ID, recorded_RPF) %>% 
  pivot_wider(names_from = position_sample_ID,
              values_from = recorded_RPF)

mut_raw_counts_9 = mut_df_downstream %>% 
  dplyr::select(GeneID, start_ID, position_sample_ID, recorded_RPF) %>% 
  pivot_wider(names_from = position_sample_ID,
              values_from = recorded_RPF)

position_counts = full_join(x = WT_raw_counts_9,
                            y = mut_raw_counts_9,
                            by = c("GeneID", "start_ID"))
position_counts = distinct(position_counts)
#use this to get ratios
WT_df_downstream_agg = WT_df_downstream %>% 
  dplyr::select(GeneID, start_ID, position, condition, avg_read) %>% 
  distinct()

#join the sample_agg p site to get i
#e = avg(avg -9 to avg -4)
#get i+pc / e + pc


sample_agg_for_analysis = read.csv("./sample_agg_for_analysis_mutant_1555.csv",
                                   sep = ",",
                                   header = TRUE)


psite_WT = sample_agg_for_analysis %>% 
  dplyr::select(GeneID, start_ID, WT_manual_avg)

psite_mut = sample_agg_for_analysis %>% 
  dplyr::select(GeneID, start_ID, mut_manual_avg)

#ratios for WT
#left join with p site on the lhs: we want ratios for teh occupied starts only
#if the start has elongation but no initiation then are we interested? for now i ruled them out
WT_ratios = left_join(x = psite_WT,
                      y = WT_df_downstream_agg,
                      by = c("GeneID", "start_ID"))

WT_min1 = WT_ratios %>% 
  dplyr::select(avg_read, WT_manual_avg) %>% 
  filter(avg_read > 0) %>% 
  filter(WT_manual_avg> 0)
WT_min2 = min(WT_min1)
# pc = 0.5*min2


mut_df_downstream_agg = mut_df_downstream %>% 
  dplyr::select(GeneID, start_ID, position, condition, avg_read) %>% 
  distinct()

mut_ratios = left_join(x = psite_mut,
                      y = mut_df_downstream_agg,
                      by = c("GeneID", "start_ID"))

mut_min1 = mut_ratios %>% 
  dplyr::select(avg_read, mut_manual_avg) %>% 
  filter(avg_read > 0) %>% 
  filter(mut_manual_avg> 0)
mut_min2 = min(mut_min1)
# pc = 0.5*min2
pc = (min(WT_min2, mut_min2))*0.5

print("pseudocount before override")
print(pc)
pc = 0.0008333333 #overriding to have same pc

next_2_codons = c(-9:-4)

WT_ratios$initiation = WT_ratios$WT_manual_avg + pc

#get only the nts that count for elongation, get avg of those avg reads
WT_ratios_calc = WT_ratios %>% 
  filter(position %in% next_2_codons) %>% 
  group_by(GeneID, start_ID) %>% 
  mutate(avg_next_2_codons = round(sum(avg_read, na.rm = TRUE)/6, 9)) %>% #this counts the 0's
  ungroup() %>% 
  dplyr::select(GeneID, start_ID, initiation, avg_next_2_codons) %>% 
  distinct()



WT_ratios_calc$elongation = WT_ratios_calc$avg_next_2_codons + pc


WT_ratios_calc$i_to_e_ratio = round((WT_ratios_calc$initiation / WT_ratios_calc$elongation), 9)


head(WT_ratios_calc)

colnames(WT_ratios_calc)[3:6] = paste0("WT_", colnames(WT_ratios_calc)[3:6])

#ratios for mut


next_2_codons = c(-9:-4)

mut_ratios$initiation = mut_ratios$mut_manual_avg + pc

#get only the nts that count for elongation, get avg of those avg reads
mut_ratios_calc = mut_ratios %>% 
  filter(position %in% next_2_codons) %>% 
  group_by(GeneID, start_ID) %>% 
  mutate(avg_next_2_codons = round(sum(avg_read, na.rm = TRUE)/6, 9)) %>% #this counts the 0's
  ungroup() %>% 
  dplyr::select(GeneID, start_ID, initiation, avg_next_2_codons) %>% 
  distinct()



mut_ratios_calc$elongation = mut_ratios_calc$avg_next_2_codons + pc


mut_ratios_calc$i_to_e_ratio = round((mut_ratios_calc$initiation / mut_ratios_calc$elongation), 9)


head(mut_ratios_calc)

print("here7")

colnames(mut_ratios_calc)[3:6] = paste0("mut_", colnames(mut_ratios_calc)[3:6])

#join the ratios on gene id and start id
ratios_joined = full_join(x = WT_ratios_calc,
                          y = mut_ratios_calc,
                          by = c("GeneID", "start_ID"))

ratios_joined = distinct(ratios_joined)

ratios_joined$WT_lg_i_to_e_ratio = round(log2(ratios_joined$WT_i_to_e_ratio), 9)
ratios_joined$mut_lg_i_to_e_ratio = round(log2(ratios_joined$mut_i_to_e_ratio), 9)
ratios_joined$log_mut_ratio_WT_ratio = round((ratios_joined$mut_lg_i_to_e_ratio - ratios_joined$WT_lg_i_to_e_ratio), 9)

# dwnsm other metrics----
sample_ID = c("mut_5G81",
              "mut_5G82",
              "mut_5G83",
              "WT1",
              "WT2",
              "WT3")
condition = c(rep("mut", 3), rep("WT", 3))

conditions_df = data.frame(cbind(sample_ID, condition))

WT_df_downstream = WT_df_samples
  mut_df_downstream = mut_df_samples



WT_mut_ratios_psite_all = left_join(x = sample_agg_for_analysis_seq,
                                   y = ratios_joined,
                                   by = c("GeneID", "start_ID"))
print("here12")
downsm_ratios_psite_all = left_join(x = WT_mut_ratios_psite_all,
                                    y = avg_pos_counts,
                                    by = c("GeneID", "start_ID"))
print("here13")

write.csv(downsm_ratios_psite_all,
          "./downsm_ratios_psite_all.csv",
          row.names = FALSE)

# 2. table with only occupied starts, joined to downstream metrics
# - sample_agg_for_analysis_occupied
# - ratios_joined
# - WT_raw_counts_9 (convert to wide)
# - mut_raw_counts_9 (convert to wide)

sample_agg_for_analysis_occupied = sample_agg_for_analysis_seq %>% 
  filter(mut_non0NA_count >= 3 | WT_non0NA_count >= 3)

print("nrow(sample_agg_for_analysis_occupied)")
nrow(sample_agg_for_analysis_occupied)
print("here14")
# neg9_to_neg1_counts = full_join(x = WT_raw_counts_9,
#                                 y = mut_raw_counts_9,
#                                 by = c("GeneID", "start_ID"))
WT_mut_ratios_psite_occupied = left_join(x = sample_agg_for_analysis_occupied,
                                        y = ratios_joined,
                                        by = c("GeneID", "start_ID"))

print("here15")
downsm_ratios_psite_occupied = left_join(x = WT_mut_ratios_psite_occupied,
                                         y = avg_pos_counts,
                                         by = c("GeneID", "start_ID"))

print("here16")
write.csv(downsm_ratios_psite_occupied,
          "./downsm_ratios_psite_occupied.csv",
          row.names = FALSE)

print("here17")
# #3. metrics table for each position
# 
# WT_mut_metrics = full_join(x = WT_metrics,
#                           y = mut_metrics,
#                           by = c("GeneID", "start_ID", "position", "position_sample_ID", "sample_ID")) %>% 
#   distinct()
# 
print("here18")
# 
# write.csv(WT_mut_metrics,
#           "./WT_mut_metrics.csv",
#           row.names = FALSE)

print("here19")
print("end of script")

