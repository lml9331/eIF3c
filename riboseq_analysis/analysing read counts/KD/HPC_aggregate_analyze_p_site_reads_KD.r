#LLY
#analyze p site counts

# before this script: 
#   process raw files 
#   get p site counts with HPC... range join.r

# input:
#   - join corrected reads (p site tables) 10 for KD

#KD----

#libraries----
library(dplyr)
library(stringr)
library(reshape2)
library(ggplot2)
library(tidyr)
library(forcats)


#run from here for aggregated----
#read in corrected reads and helper files----


##(un)comment for HPC run:
### test files, made with: head -n 500 join_cor___.csv >test_join_cor/join_cor___.csv
##(un)comment for HPC run:
utr5_path = "./join_corrected_reads_1555/"
rpf_list = list.files(path = utr5_path)
path = utr5_path

df_list = str_sub(string = rpf_list, end = -5)
for (i in 1:length(rpf_list)){
  assign(x = df_list[i],
         value = read.csv( paste0(path, rpf_list[i]),
                           sep = ",",
                           header = TRUE))
}

#for KD data:
sample_ID = c()
conditions_list = c()
for(i in 1:length(rpf_list)){
  tmp = substr(x = rpf_list[i], start = 22, stop = (nchar(rpf_list[i]) -4)) #extract ID, remove .csv
  sample_ID[i] = tmp
  tmp2 = strsplit(sample_ID[i], "nt") #if nt is in the string, the string gets split into 2 strings. 
  if (length(tmp2[[1]]) > 1){
    conditions_list[i] = "WT"
  }
  if (length(tmp2[[1]]) == 1){
    conditions_list[i] = "KD"
  }
}

print("check sample_ID list is same as rpf_list, and conditions list list corresponds")
rpf_list
sample_ID
conditions_list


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


#transform for candidate selection----
#make vector of columns iwth corrected reads
corrected_cols = c()
corrected_cols = seq(5, 35, by = 3)#all utr starts corrected reads

#make vector for rel positions
rel_positions = c(58:67)

#Gene and start IDs, tx id, UTR length, cds start type
ids = c(1, 2, 36, 49, 57)
#colnames(join_corrected_reads_FP_c5_R1)


# Function to extract start position information from start_ID
extract_start_info <- function(start_ID) {
  if(start_ID == "distance_to_CDSStart_1"){
    start_type = "CDS_start"
    start_index = 1
  } else{
    start_split <- unlist(strsplit(start_ID, "_"))
    start_type <- start_split[1]
    start_index <- as.numeric(start_split[2])
  }
  return(list(start_type, start_index))
}

sample_agg = list()

#iterate through each sample table
for(x in 1:10) {
  #get join_corrected for one sample
  df1 = get(df_list[[x]])
  #colnames(df1)
  curr_sample_ID = sample_ID[x]
  curr_sample_type = conditions_list[x]
  
  #select only ids, corrected background cols and rel positions
  df1 = df1[,c(ids, corrected_cols, rel_positions)]
  #clean the df table, no negative values
  df1[, 6:16][df1[, 6:16] < 0] <- 0 #all utr starts, cds atg and non atg
  
  #get each row in the store table (each row is a start (type and index))
  for(i in 1:nrow(df1)) {
    row = df1[i,]
    curr_GeneID = df1$GeneID[i]
    curr_TrasncriptID = df1$TranscriptID[i]
    curr_start_ID = df1$start_ID[i]
    curr_cds_type = df1$cds_start_type[i]
    #extract start type and index from subtypeID
    curr_start_info = extract_start_info(curr_start_ID)
    curr_start_type = curr_start_info[[1]]
    curr_start_index = curr_start_info[[2]]
    
    #get the predicted start position for this start and start index
    #once the rel pos isnt empty, get either the cds or utr rel pos
    if(is.na(curr_start_index) || curr_start_index == "") {
      rel_pos_list = NA
      curr_rel_pos = NA
      corrected_colname = NA
      curr_CDS_type = NA
    }
    else if(curr_start_type == "CDS_start"){
      curr_rel_pos = (as.numeric(df1$X5.UTRLength.x[i]) + 1) #gives rel pos of CDS start (1 indexed, length of utr + 1)
      corrected_colname = "corrected_distance_to_CDSStart"
      # if (!(is.na(row$corrected_distance_to_CDSStart))){
      #   corrected_colname = "corrected_distance_to_CDSStart" #changed from corrected_cds_atg_start
      # }
    }
    else if (!(is.na(curr_start_index)) && curr_start_type != "CDS_start"){
      predicted_col_name = paste0(toupper(curr_start_type), "_rel_positions") #make start match colnames for predicted positions
      corrected_colname = paste0("corrected_", curr_start_type)
      rel_pos_list = unlist(strsplit(as.character(row[[predicted_col_name]]), ","))#gives predicted positions for a start as a list
      if(length(rel_pos_list) >= curr_start_index)
        curr_rel_pos = rel_pos_list[curr_start_index]
    } else {
      curr_rel_pos = NA
    }
    
    curr_rpf = ifelse(corrected_colname %in% colnames(row), #if the start column name for the corrected reads is in the colname
                      row[[corrected_colname]], #then the read is the cell for this column in the single ith row
                      0)#else gives read of 0
    
    sample_agg_row <- data.frame(
      GeneID = curr_GeneID,
      TranscriptID = curr_TrasncriptID,
      cds_start_type = curr_cds_type,
      start_ID = curr_start_ID,
      start_codon_type = curr_start_type,
      start_index = curr_start_index,
      sample_ID = curr_sample_ID,
      sample_type = curr_sample_type,
      rel_pos = curr_rel_pos,
      sampleID = curr_sample_ID,
      recorded_rpf = curr_rpf)
    #add to appnend data
    sample_agg[[length(sample_agg) + 1]] =  sample_agg_row
  }
}


#combine rows into table
if(length(sample_agg) > 0) {
  sample_agg_df = do.call(rbind, sample_agg)
  rownames(sample_agg_df) = NULL
} else {
  sample_agg = NULL
}

sample_agg_df$rel_pos = as.numeric(sample_agg_df$rel_pos)
sample_agg_df$recorded_rpf = as.numeric(sample_agg_df$recorded_rpf)

sample_agg_df_dis = distinct(sample_agg_df)


write.csv(sample_agg_df_dis,
          "./sample_agg_df_KD.csv",
          row.names = FALSE)

#scale rpf for KD----

sample_agg_df_dis_scaled = sample_agg_df_dis %>% 
  mutate(recorded_rpf = case_when(
    (sample_type == "KD" ) ~ recorded_rpf*0.39,
    (sample_type == "WT" ) ~ recorded_rpf,
    TRUE ~ NA
  ))

write.csv(sample_agg_df_dis_scaled,
          "./sample_agg_df_dis_scaled_KD.csv",
          row.names = FALSE)
                      
                            
#make max filter----
#max(KD,WT)>5 filter, add non atg

non_atg_cds_df = data.frame(matrix(ncol = 1, nrow = 0))

for(i in 1:length(df_list)){
  df1 = get(df_list[[i]])
  df1 = df1 %>%
    select(GeneID, TranscriptID, cds_start_type) %>%
    filter(cds_start_type != "ATG") %>%
    select(GeneID)
  non_atg_cds_df = rbind(non_atg_cds_df, df1)
}

non_atg = unique(non_atg_cds_df$GeneID)
num_non_atg = length(non_atg)

# non_atg_df = data.frame(cbind(non_atg, rep("non_atg", times = length(non_atg))))
# colnames(non_atg_df) = c("GeneID", "cds_type")

# sample_agg_df_cdsType = left_join(x = sample_agg_df, #sample agg has no fc, but also has no min filter
#                                   y = non_atg_df,
#                                   by = "GeneID")
# sample_agg_df_cdsType$recorded_rpf = as.numeric(sample_agg_df_cdsType$recorded_rpf)
# 
# sample_agg_df_cdsType = sample_agg_df_cdsType %>%
#   mutate(start_codon_type_new = case_when(
#      (cds_type == "non_atg" & start_codon_type == "CDS_start") ~ "CDS_non_atg",
#      TRUE ~ start_codon_type))

sample_agg_df_cdsType = sample_agg_df_dis_scaled

sample_agg_df_cdsType = sample_agg_df_cdsType %>% 
  group_by(GeneID, start_ID) %>% 
  mutate(passed_max_filter = case_when(
    max(recorded_rpf) > 5 ~  1,
    TRUE ~ 0)) %>% 
  ungroup()

write.csv(sample_agg_df_cdsType,
          "./sample_agg_df_cdsType_KD.csv",
          row.names = FALSE)

# sample_agg_df_cdsType = read.csv("sample_agg_df_cdsType_KD.csv",
#          sep = ",",
#          header = TRUE)
                            

#add fc in to sample_agg_df_cds_type----
# make fc for zeros, using median
# make fc for non zeros, using median
# make fc wtih log2((KD/4) / (WT/6) ): remove NA, takes 0s into account

#check there are no NAs
sample_agg_df_cdsType %>% 
  dplyr::filter(is.na(recorded_rpf))

min_rpf = sample_agg_df_cdsType %>% 
  dplyr::filter(recorded_rpf > 0)
min_rpf_num =min(min_rpf$recorded_rpf)
pc = 0.5*min_rpf_num # 0.005

pc = 0.0008333333 #overriding to use the same for KD and MT

gene_start_all_join = sample_agg_df_cdsType
gene_start_all_join %>% 
  filter(GeneID == "ENSG00000164588") %>% 
  filter(start_ID == "atg_7")

gene_start_all_join_fc = gene_start_all_join %>% 
  group_by(GeneID, start_ID , sample_type) %>% 
  summarise(median_rpf = median(recorded_rpf, na.rm = TRUE),
            .groups = "drop")

WT_med = gene_start_all_join_fc %>% 
  filter(sample_type == "WT")
colnames(WT_med)[4] = "WT_med_rpf"
WT_med$WT_med_rpf_pc = as.numeric(WT_med$WT_med_rpf) + pc

KD_med = gene_start_all_join_fc %>% 
  filter(sample_type == "KD")
colnames(KD_med)[4] = "KD_med_rpf"
KD_med$KD_med_rpf_pc = as.numeric(KD_med$KD_med_rpf) + pc


sample_agg_df_cdsType_fc = full_join(x = WT_med,
                                     y = KD_med,
                                     by = c("GeneID", "start_ID"))

sample_agg_df_cdsType_fc$log2fc_meds = log2(sample_agg_df_cdsType_fc$KD_med_rpf_pc / sample_agg_df_cdsType_fc$WT_med_rpf_pc)


#start edits for log2fc_non_zeros

gene_start_all_join_fc_non_zero = gene_start_all_join %>% 
  filter(recorded_rpf > 0) %>% 
  group_by(GeneID, start_ID , sample_type) %>% 
  summarise(median_rpf = median(recorded_rpf, na.rm = TRUE),
            .groups = "drop")


gene_start_all_join_fc_non_zero = gene_start_all_join %>% 
  filter(recorded_rpf > 0) %>% 
  group_by(GeneID, start_ID , sample_type) %>% 
  summarise(median_rpf = median(recorded_rpf, na.rm = TRUE),
            .groups = "drop")

WT_med_non0 = gene_start_all_join_fc_non_zero %>% 
  filter(sample_type == "WT")
colnames(WT_med_non0)[4] = "WT_med_rpf_non0"
WT_med_non0$WT_med_rpf_pc_non0 = as.numeric(WT_med_non0$WT_med_rpf_non0) + pc

KD_med_non0 = gene_start_all_join_fc_non_zero %>% 
  filter(sample_type == "KD")
colnames(KD_med_non0)[4] = "KD_med_rpf_non0"
KD_med_non0$KD_med_rpf_pc_non0 = as.numeric(KD_med_non0$KD_med_rpf_non0) + pc

#gives NA if med for either KD or WT is 0
#gives NA for sample type if all the reads for a sample were 0
non0_fc = full_join(x = WT_med_non0,
                    y = KD_med_non0,
                    by = c("GeneID", "start_ID"))
#replace all NAs with 0 for median, and pc for median + pc
non0_fc$WT_med_rpf_pc_non0 = replace(non0_fc$WT_med_rpf_pc_non0, 
                                     is.na(non0_fc$WT_med_rpf_pc_non0),
                                     pc)
non0_fc$KD_med_rpf_pc_non0 = replace(non0_fc$KD_med_rpf_pc_non0, 
                                     is.na(non0_fc$KD_med_rpf_pc_non0),
                                     pc)
##replace all NAs for sample type x and y
non0_fc$sample_type.x = replace(non0_fc$sample_type.x, 
                                is.na(non0_fc$sample_type.x),
                                "WT")
non0_fc$sample_type.y = replace(non0_fc$sample_type.y, 
                                is.na(non0_fc$sample_type.y),
                                "KD")

##if all values in both sample types were 0 then there is no log2fc calculated for non 0

non0_fc$log2fc_non0 = log2(non0_fc$KD_med_rpf_pc_non0 / non0_fc$WT_med_rpf_pc_non0)
non0_fc = non0_fc %>% 
  select(GeneID,
         start_ID,
         WT_med_rpf_non0,
         WT_med_rpf_pc_non0,
         KD_med_rpf_non0,
         KD_med_rpf_pc_non0,
         log2fc_non0)

sample_agg_df_cdsType_fc = full_join(x = sample_agg_df_cdsType_fc,
                                     y = non0_fc,
                                     by = c("GeneID", "start_ID")) #keep the ones with zeros, NA added for non0fc for these rows

#sample_agg_df_cdsType_fc = distinct(sample_agg_df_cdsType_fc)

#inner join to sample_agg unfiltered table
#to get start codon types
# inner instead of full join because some genes were removed in filtering
cols_to_join = sample_agg_df_cdsType %>% 
  select(GeneID,
         start_ID,
         start_codon_type,
         start_index,
         rel_pos, 
         passed_max_filter)
cols_to_join_dis = distinct(cols_to_join)

#check they are unique
# foo = cols_to_join_dis %>%
#   count(GeneID, start_ID) %>%
#   filter(n > 1)
# foo = fc_sample_agg %>%
#   count(GeneID, start_ID) %>%
#   filter(n > 1)

sample_agg_df_cdsType_fc_join = left_join(x = sample_agg_df_cdsType_fc,
                                          y = cols_to_join_dis,
                                          by = c("GeneID", "start_ID"))

sample_agg_df_cdsType_fc_join_dis = distinct(sample_agg_df_cdsType_fc_join)

sample_agg_df_cdsType_fc_gene_anno = left_join(x = sample_agg_df_cdsType_fc_join_dis,
                                               y = gene_anno_starts,
                                               by = "GeneID")

sample_agg_df_cdsType_fc_gene_anno_cols = sample_agg_df_cdsType_fc_gene_anno %>% 
  select("GeneID",
         "start_ID" ,
         "rel_pos",
         "sample_type.x",
         "WT_med_rpf",
         "WT_med_rpf_pc",
         "WT_med_rpf_non0",
         "WT_med_rpf_pc_non0",
         "sample_type.y",
         "KD_med_rpf",
         "KD_med_rpf_pc",
         "KD_med_rpf_non0",
         "KD_med_rpf_pc_non0",
         "log2fc_meds" ,
         "log2fc_non0",
         # "start_codon_type_new",
         "start_index" ,
         "passed_max_filter",
         "TranscriptID",
         "GeneName",
         "GeneDescription",
         "chrom",
         "strand.x",
         "txStart",
         "txEnd" ,
         "cdsStart",
         "X5.UTRLength.x",
         # "CDSLength.x")#changed CDSLength to CDSLength.x for CDS run
         "CDSLength") #for 5'utr

write.csv(sample_agg_df_cdsType_fc_gene_anno_cols,
          "./sample_agg_df_cdsType_fc_gene_anno_KD.csv",
          row.names = FALSE)

#keep each sample read in table----
                          
# goal layout: 
#   - 1 row per startID per GeneID
# - instead of just 1 row with the fc, have 10 cols withthe recorded rpf for each sample per row
# - keep all other annotation info for that gene and startID
# 
# - add in column for what frame it's in (pos from CDS mod 3)


##read in table with fc, 1 row per startID per GeneID
# sample_agg_df_cdsType_fc_copy = read.csv("./sample_agg_df_cdsType_fc_gene_anno_KD.csv",
#                                                    sep = ",",
#                                                    header = TRUE)

sample_agg_df_cdsType_fc_copy = sample_agg_df_cdsType_fc_gene_anno_cols

##might need to change the cols here for CDS, drop the sample type.x and sample type .y cols!!!!
sample_agg_df_cdsType_fc_colsToJoin = sample_agg_df_cdsType_fc_copy[,c(1:3, 5:8, 10:ncol(sample_agg_df_cdsType_fc_copy))]

#read in table with 1 row per startID per GeneID per sampleID
# sample_agg_df_dis_scaled = read.csv("./sample_agg_df_dis_scaled_KD.csv",
#                          sep = ",",
#                          header = TRUE)

sample_reads_scaled = sample_agg_df_dis_scaled %>% 
  select(GeneID,
         start_ID,
         sampleID,
         recorded_rpf)

sample_reads_scaled = sample_reads_scaled %>%
  pivot_wider(
    id_cols = c(GeneID, start_ID,),
    names_from = sampleID, #sampleIDs become new columns
    values_from = recorded_rpf, #values from this col
  )

#rejoin to annotation file with fold changes
sample_agg_all_sample_reads_scaled_fc = full_join(x = sample_reads_scaled,
                                       y = sample_agg_df_cdsType_fc_colsToJoin,
                                       by = c("GeneID", "start_ID"))

write.csv(sample_agg_all_sample_reads_scaled_fc,
          "./sample_agg_all_sample_reads_scaled_fc_KD.csv",
          row.names = FALSE)


#other metrics----
# sample_agg_all_sample_reads_scaled_fc = read.csv("sample_agg_all_sample_reads_scaled_fc_KD.csv",
#                                           sep = ",",
#                                           header = TRUE)

#get number of KD and WT samples with non 0 reads. dont count NA reads
sample_agg_all_sample_reads_scaled_fc$KD_non0_count = rowSums(sample_agg_all_sample_reads_scaled_fc[,c(3:6)] != 0, na.rm = TRUE)
sample_agg_all_sample_reads_scaled_fc$WT_non0_count = rowSums(sample_agg_all_sample_reads_scaled_fc[,c(7:12)] != 0, na.rm = TRUE)
sample_agg_all_sample_reads_scaled_fc$overall_non0_count = rowSums(sample_agg_all_sample_reads_scaled_fc[,c(3:12)] != 0, na.rm = TRUE)

#get teh frame: (CDS pos - start pos ) mode 3
#CDS pos = UTR length + 1
#rel pos is the distance of the start form 5'utr
# 0 = in frame with CDS start
sample_agg_all_sample_reads_scaled_fc$frame = (((sample_agg_all_sample_reads_scaled_fc$X5.UTRLength.x)+1) - sample_agg_all_sample_reads_scaled_fc$rel_pos) %% 3

#add the max in WT and KD
sample_agg_all_sample_reads_scaled_fc$max_KD = apply(X = sample_agg_all_sample_reads_scaled_fc[,c(3:6)],
                                              MARGIN = 1,#go row wise
                                              FUN = max, 
                                              na.rm = TRUE)

sample_agg_all_sample_reads_scaled_fc$max_WT = apply(X = sample_agg_all_sample_reads_scaled_fc[,c(7:12)],
                                              MARGIN = 1,#go row wise
                                              FUN = max, 
                                              na.rm = TRUE)

sample_agg_all_sample_reads_scaled_fc$max_overall = apply(X = sample_agg_all_sample_reads_scaled_fc[,c(3:12)],
                                                   MARGIN = 1,#go row wise
                                                   FUN = max, 
                                                   na.rm = TRUE)

sample_agg_all_sample_reads_scaled_fc$min_KD = apply(X = sample_agg_all_sample_reads_scaled_fc[,c(3:6)],
                                              MARGIN = 1,#go row wise
                                              FUN = min, 
                                              na.rm = TRUE)

sample_agg_all_sample_reads_scaled_fc$min_WT = apply(X = sample_agg_all_sample_reads_scaled_fc[,c(7:12)],
                                              MARGIN = 1,#go row wise
                                              FUN = min, 
                                              na.rm = TRUE)

sample_agg_all_sample_reads_scaled_fc$min_overall = apply(X = sample_agg_all_sample_reads_scaled_fc[,c(3:12)],
                                                   MARGIN = 1,#go row wise
                                                   FUN = min, 
                                                   na.rm = TRUE)

for (i in 1:nrow(sample_agg_all_sample_reads_scaled_fc)){
  if (sample_agg_all_sample_reads_scaled_fc$max_KD[i] == -Inf){ #max(NA) gives -Inf
    sample_agg_all_sample_reads_scaled_fc$max_KD[i] = 0
  }
  if (sample_agg_all_sample_reads_scaled_fc$max_WT[i] == -Inf){
    sample_agg_all_sample_reads_scaled_fc$max_WT[i] = 0
  }
  if (sample_agg_all_sample_reads_scaled_fc$min_KD[i] == Inf){ #min(NA) gives Inf
    sample_agg_all_sample_reads_scaled_fc$min_KD[i] = 0
  }
  if (sample_agg_all_sample_reads_scaled_fc$min_WT[i] == Inf){
    sample_agg_all_sample_reads_scaled_fc$min_WT[i] = 0
  }
  if (sample_agg_all_sample_reads_scaled_fc$max_overall[i] == -Inf){
    sample_agg_all_sample_reads_scaled_fc$max_overall[i] = 0
  }
  if (sample_agg_all_sample_reads_scaled_fc$min_overall[i] == Inf){
    sample_agg_all_sample_reads_scaled_fc$min_overall[i] = 0
  }
}


# uncomment for KD run:
sample_agg_for_analysis = sample_agg_all_sample_reads_scaled_fc %>%
  select("GeneID",
         "TranscriptID",
         "start_ID",
         # "start_codon_type_new",
         "start_index",
         "cdsStart",
         "passed_max_filter",
         "rel_pos",
         "frame",
         "FP_c5_R1",
         "FP_c6_R1",
         "FP_c7_R1",
         "KP3_FP_c_4_R1",
         "FP_nt_1_R1",
         "FP_nt_55_R1",
         "FP_nt_56_R1" ,
         "FP_nt_57_R1",
         "KP2_FP_nt_2_R1",
         "KP3_FP_nt_4_R1",
         "KD_non0_count",
         "WT_non0_count",
         "overall_non0_count",
         "max_KD",
         "max_WT",
         "max_overall",
         "min_KD",
         "min_WT",
         "min_overall",
         "WT_med_rpf",
         "WT_med_rpf_non0",
         "KD_med_rpf",
         "KD_med_rpf_non0",
         "log2fc_meds",
         "log2fc_non0",
         "GeneName",
         "GeneDescription",
         "chrom",
         "strand.x",
         "txStart",
         "txEnd",
         "cdsStart",
         "X5.UTRLength.x",
         # "CDSLength.x" , #for CDS change
         "CDSLength", #for 5UTR
         "WT_med_rpf_pc",
         "WT_med_rpf_pc_non0",
         "KD_med_rpf_pc",
         "KD_med_rpf_pc_non0")

get_min = sample_agg_for_analysis[,9:18]
min = c()
get_min[,1:10][is.na(get_min[,1:10])] = 0

for(i in 1:ncol(get_min)){
  tmp = get_min[i][get_min[i] > 0]
  min[i] = min(tmp)
}
min_rpf = min(min)
pc = 0.5*min_rpf

sample_agg_for_analysis_fc_edit = sample_agg_for_analysis %>%
  rowwise() %>%
  mutate(KD_sum = sum(FP_c5_R1,
                         FP_c6_R1,
                         FP_c7_R1,
                         KP3_FP_c_4_R1,
                      na.rm = TRUE),
            WT_sum = sum(FP_nt_1_R1,
                         FP_nt_55_R1,
                         FP_nt_56_R1,
                         FP_nt_57_R1,
                         KP2_FP_nt_2_R1,
                         KP3_FP_nt_4_R1,
                         na.rm = TRUE))
sample_agg_for_analysis_fc_edit$KD_manual_avg = as.numeric(sample_agg_for_analysis_fc_edit$KD_sum)/4
sample_agg_for_analysis_fc_edit$WT_manual_avg = as.numeric(sample_agg_for_analysis_fc_edit$WT_sum)/6
sample_agg_for_analysis_fc_edit$log2fc_manual_avg = log2((as.numeric(sample_agg_for_analysis_fc_edit$KD_manual_avg) + pc)/ as.numeric(sample_agg_for_analysis_fc_edit$WT_manual_avg + pc))

write.csv(sample_agg_for_analysis_fc_edit,
          "./sample_agg_for_analysis_KD.csv",
          row.names = FALSE)


#get sequence around start----
# 1. sample_agg is by GeneID and start_ID. get the sequences for each GeneID in sample_agg
# 2. get the relative position from sample agg, and add 20 to get the start pos, then minus 20 to get teh end pos
# 3. using these start and end pos, apply those indexes to the utr sequence


# sample_agg_for_analysis = read.csv("./sample_agg_for_analysis_KD.csv",
#                                    sep = ",",
#                                    header = TRUE)


tx_sequences = gene_anno_starts %>%
  dplyr::select(GeneID,
                TranscriptID,
                seq)

sample_agg_for_analysis_seq = left_join(x = sample_agg_for_analysis,
                                        y = tx_sequences,
                                        by = c("GeneID", "TranscriptID"))
tmp = sample_agg_for_analysis_seq

foo = sample_agg_for_analysis_seq$seq[1]
foo1 = substr(x = foo,
              start = (sample_agg_for_analysis_seq$rel_pos[1])-20,
              stop = (sample_agg_for_analysis_seq$rel_pos[1])+20)

sample_agg_for_analysis_seq$surrounding_20nt = substr(x = sample_agg_for_analysis_seq$seq,
                                                      start = (sample_agg_for_analysis_seq$rel_pos)-20,
                                                      stop = (sample_agg_for_analysis_seq$rel_pos)+20)

sample_agg_for_analysis_seq = sample_agg_for_analysis_seq %>% 
  dplyr::select(-seq)


write.csv(sample_agg_for_analysis_seq,
          "./sample_agg_for_analysis_seq_KD.csv",
          row.names = FALSE)

#plots----
#sum rpf per sample post scaling----

sample_agg_df_cdsType_for_plot = sample_agg_df_cdsType %>%
  mutate(start_codon_type_new = case_when(
    (start_codon_type == "CDS_start" & cds_start_type == "ATG") ~ "CDS",
    (start_codon_type == "CDS_start" & cds_start_type != "ATG") ~ "CDS_nc",
    TRUE ~ start_codon_type
  ))


sum_df = sample_agg_df_cdsType_for_plot %>% 
  filter(start_codon_type_new != "CDS_nc") %>% 
  select(start_codon_type_new, sample_type, sample_ID, recorded_rpf) %>% 
  group_by(start_codon_type_new, sample_type, sample_ID) %>%
  summarise(sum_rpf_per_sample = sum(recorded_rpf))

sum_per_sample_plot = ggplot(sum_df, 
                             mapping = aes(x = start_codon_type_new, 
                                           y = sum_rpf_per_sample, 
                                           fill = sample_type, 
                                           group = sample_ID)) +
  geom_bar(stat = "identity", position = position_dodge(width = 1.0)) +
  labs(title = "RPF Scaled Counts by Start Codon Type",
       x = "Start Codon Type",
       y = "RPF Sum Per Sample",
       fill = "Sample Type") +
  theme_classic()



jpeg("./sum_rpf_per_sample_KD.jpeg", width = 2000, height = 1600)
sum_per_sample_plot
dev.off()

