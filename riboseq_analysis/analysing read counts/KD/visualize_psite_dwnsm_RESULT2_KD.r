#Use the downsm_ratios_psite_occupied.csv
#make a high confidence set of elongating start coodns, and get graphs based off of that

#KD----
#load libraries----
library(dplyr)
library(ggplot2)
library(ggExtra)
library(tidyr)


# #analyzing downstream counts pt2
# Goal: show that KD initiation is inversely correlated with WT initiation, and that for these, periodicity in teh WT and KD is maintained 

#prep adn initial graphs----
downsm_ratios_psite_occupied = read.csv("./downsm_ratios_psite_occupied_KD.csv",
                                        sep = ",",
                                        header = TRUE)
df_with_nas_initiation = downsm_ratios_psite_occupied %>%
  filter(if_any(c(WT_initiation, KD_initiation), is.na))



pc = 0.0008333333 #overriding to have same pc
downsm_ratios_psite_occupied$WT_initiation = downsm_ratios_psite_occupied$WT_manual_avg + pc
downsm_ratios_psite_occupied$KD_initiation = downsm_ratios_psite_occupied$KD_manual_avg + pc

#there should be no NAs, NAs were counted as 0s
df_with_nas_initiation = downsm_ratios_psite_occupied %>%
  filter(if_any(c(WT_initiation, KD_initiation), is.na))
print(paste("number of rows with NA in the initiation columns should be 0: ", nrow(df_with_nas_initiation)))

filtered = downsm_ratios_psite_occupied
###
# "WT_manual_avg" and "log2fc_manual_avg" have init at the start
colnames(filtered)[49:50] = paste0("init_", colnames(filtered)[49:50])


filtered$WT_initiation = as.numeric(filtered$WT_initiation)
filtered$KD_initiation = as.numeric(filtered$KD_initiation)

filtered$log2_WT_initiation = log2(filtered$WT_initiation)
filtered$log2_KD_initiation = log2(filtered$KD_initiation)
filtered$log2_WT_elongation = log2(filtered$WT_elongation)
filtered$log2_KD_elongation = log2(filtered$KD_elongation)

#remove for RESULT 2:
#want to filter these out, meant there were no -9 to -4 with reads to make an elongation avg (ie avg next 2 codons)
# filtered = filtered %>%
#   filter(!if_any(c(WT_elongation, KD_elongation), is.na))

filtered$init_log2fc_manual_avg = filtered$log2_KD_initiation - filtered$log2_WT_initiation

#need to update columns names for these
WT_i_vs_e = ggplot(data = filtered,
                   mapping = aes(x = init_WT_manual_avg,
                                 y = WT_elongation)) +
  geom_point()+
  labs(title = "WT vs KD Initiation",
       x = "init_WT_manual_avg",
       y = "WT_elongation")+
  theme_bw()+
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
WT_i_vs_e

KD_i_vs_e = ggplot(data = filtered,
                   mapping = aes(x = KD_manual_avg,
                                 y = KD_elongation)) +
  geom_point()+
  labs(title = "WT vs KD Initiation",
       x = "init_KD_manual_avg",
       y = "log2_init_WT_manual_avg")+
  theme_bw()+
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
KD_i_vs_e

WT_i_vs_e = ggplot(data = filtered,
                   mapping = aes(x = log2_WT_initiation,
                                 y = log2_WT_elongation)) +
  geom_point()+
  labs(title = "WT vs KD Initiation",
       x = "log2_WT_initiation",
       y = "log2_WT_elongation")+
  theme_bw()+
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
WT_i_vs_e

KD_i_vs_e = ggplot(data = filtered,
                   mapping = aes(x = log2_KD_initiation,
                                 y = log2_KD_elongation)) +
  geom_point()+
  labs(title = "KD vs KD Initiation",
       x = "log2_KD_initiation",
       y = "log2_KD_elongation")+
  theme_bw()+
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
KD_i_vs_e

#set filers----
#get max elongation count -9 to -4
filtered = filtered %>% 
  mutate(max_elongation_pos = do.call(pmax, c(across(c(X.9_WT,
                                                       X.8_WT,
                                                       X.7_WT,
                                                       X.6_WT,
                                                       X.5_WT,
                                                       X.4_WT,
                                                       X.9_KD,
                                                       X.8_KD,
                                                       X.7_KD,
                                                       X.6_KD,
                                                       X.5_KD,
                                                       X.4_KD)), na.rm = TRUE)))

#get na count for elongation -9 to -4
filtered = filtered %>% 
  mutate(num_NA = rowSums(is.na(across(c(X.9_WT,
                                         X.8_WT,
                                         X.7_WT,
                                         X.6_WT,
                                         X.5_WT,
                                         X.4_WT,
                                         X.9_KD,
                                         X.8_KD,
                                         X.7_KD,
                                         X.6_KD,
                                         X.5_KD,
                                         X.4_KD)))))


#filter out i and e, check graph, get correlation
#i should use WT_initiation and WT_elongation with the pc because i don't filter
#directly for a max KD elongation, so there may be a 0 in the KD elongation
#and that may cause a problem wtih log later

min(filtered$WT_initiation)
min(filtered$KD_initiation)
min(filtered$WT_elongation)
min(filtered$KD_elongation)

min(filtered$WT_initiation)
filtered_ie = filtered %>%
  filter(WT_initiation >= 0.001666667) 
  # # filter(KD_initiation >= 0.001) %>% 
  # filter(WT_elongation >= 0.001666667) %>% #REMOVE FOR RESULT 2
  # filter(max_elongation_pos >= 1) %>%#REMOVE FOR RESULT 2
  # filter(num_NA <=3)#REMOVE FOR RESULT 2

WT_i_vs_e2 = ggplot(data = filtered_ie, 
                    mapping = aes(x = log2_WT_initiation,
                                  y = log2_WT_elongation)) +
  geom_point()+
  labs(title = "WT vs KD Initiation",
       x = "WT_initiation",
       y = "WT_elongation")+
  theme_bw()+
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  ) 
WT_i_vs_e2
cor_r = cor(filtered_ie$log2_WT_initiation, filtered_ie$log2_WT_elongation, method = "pearson")
r_squared_WT_i_e = cor_r^2 

WT_i_vs_e2_freq = ggMarginal(WT_i_vs_e2,
                             type = "density",
                             fill = "darkgreen")
WT_i_vs_e2_freq

#this is for periodicity
filtered_pc = filtered_ie

filtered_pc = filtered_pc %>% 
  mutate(across(c(X.9_WT,
                  X.8_WT,
                  X.7_WT,
                  X.6_WT,
                  X.5_WT,
                  X.4_WT,
                  X.2_WT,
                  X.1_WT,
                  X.9_KD,
                  X.8_KD,
                  X.7_KD,
                  X.6_KD,
                  X.5_KD,
                  X.4_KD,
                  X.3_KD,
                  X.2_KD,
                  X.1_KD),
                ~ if_else(. == 0, NA, .)))


filtered_pc = filtered_pc %>% 
  mutate(across(c(X.9_WT,
                  X.8_WT,
                  X.7_WT,
                  X.6_WT,
                  X.5_WT,
                  X.4_WT,
                  X.3_WT,
                  X.2_WT,
                  X.1_WT,
                  X.9_KD,
                  X.8_KD,
                  X.7_KD,
                  X.6_KD,
                  X.5_KD,
                  X.4_KD,
                  X.3_KD,
                  X.2_KD,
                  X.1_KD),
                ~ if_else(is.na(.), 0.001, .)))

colnames(filtered_pc)[62:79] = paste0("na_pc_", colnames(filtered_pc)[62:79]  )


filtered2 = cbind(filtered_ie, 
                  filtered_pc[62:79])

#diagnostic plots
WT_i_vs_e = ggplot(data = filtered2, 
                   mapping = aes(x = log2_WT_initiation,
                                 y = log2_WT_elongation)) +
  geom_point()+
  labs(title = "WT_i_vs_e",
       x = "WT_initiation",
       y = "WT_elongation")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
WT_i_vs_e

KD_i_vs_e = ggplot(data = filtered2, 
                   mapping = aes(x = log2_KD_initiation,
                                 y = log2_KD_elongation)) +
  geom_point()+
  labs(title = "KD_i_vs_e",
       x = "KD_initiation",
       y = "KD_elongation")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
KD_i_vs_e

#make periodicity metric----
#rank positions within each codon in WT and KD 
#going to rank the pc columns: 83:85, 86:88, 89:91, 92:94, 95:97, 98:100
filtered2_per = filtered2

#the frame 0 is to 3, the better. highest value is ranked last so rank(x = c(10, 4, 5), ties.method = "min")[[1]] is 3
filtered2_per = filtered2_per %>% 
  rowwise() %>% 
  mutate(ranks_WT_987 = list(rank(across(c(na_pc_X.9_WT, na_pc_X.8_WT, na_pc_X.7_WT)), ties.method = "max")),
         rank_WT_9 = ranks_WT_987[[1]],
         rank_WT_8 = ranks_WT_987[[2]],
         rank_WT_7 = ranks_WT_987[[3]],
         ranks_WT_654 = list(rank(across(c(na_pc_X.6_WT, na_pc_X.5_WT, na_pc_X.4_WT)), ties.method = "max")),
         rank_WT_6 = ranks_WT_654[[1]],
         rank_WT_5 = ranks_WT_654[[2]],
         rank_WT_4 = ranks_WT_654[[3]],
         ranks_WT_321 = list(rank(across(c(na_pc_X.3_WT, na_pc_X.2_WT, na_pc_X.1_WT)), ties.method = "max")),
         rank_WT_3 = ranks_WT_321[[1]],
         rank_WT_2 = ranks_WT_321[[2]],
         rank_WT_1 = ranks_WT_321[[3]],
         ranks_KD_987 = list(rank(across(c(na_pc_X.9_KD, na_pc_X.8_KD, na_pc_X.7_KD)), ties.method = "max")),
         rank_KD_9 = ranks_KD_987[[1]],
         rank_KD_8 = ranks_KD_987[[2]],
         rank_KD_7 = ranks_KD_987[[3]],
         ranks_KD_654 = list(rank(across(c(na_pc_X.6_KD, na_pc_X.5_KD, na_pc_X.4_KD)), ties.method = "max")),
         rank_KD_6 = ranks_KD_654[[1]],
         rank_KD_5 = ranks_KD_654[[2]],
         rank_KD_4 = ranks_KD_654[[3]],
         ranks_KD_321 = list(rank(across(c(na_pc_X.3_KD, na_pc_X.2_KD, na_pc_X.1_KD)), ties.method = "max")),
         rank_KD_3 = ranks_KD_321[[1]],
         rank_KD_2 = ranks_KD_321[[2]],
         rank_KD_1 = ranks_KD_321[[3]])

filtered2_per = filtered2_per %>% 
  mutate(avg_WT_f0 = sum(rank_WT_9, rank_WT_6, rank_WT_3)/3,
         avg_WT_f1 = sum(rank_WT_8, rank_WT_5,rank_WT_2)/3,
         avg_WT_f2 = sum(rank_WT_7, rank_WT_4, rank_WT_1)/3,
         avg_KD_f0 = sum(rank_KD_9, rank_KD_6, rank_KD_3)/3,
         avg_KD_f1 = sum(rank_KD_8, rank_KD_5,rank_KD_2)/3,
         avg_KD_f2 = sum(rank_KD_7, rank_KD_4, rank_KD_1)/3)

#make a flag for those that have a tied rank
filtered2_per = filtered2_per %>% 
  mutate(flag_ranks_WT_987 = (rank_WT_9 == rank_WT_6) & (rank_WT_9 == rank_WT_7),
         flag_ranks_WT_654 = (rank_WT_6 == rank_WT_5) & (rank_WT_6 == rank_WT_4),
         flag_ranks_WT_321 = (rank_WT_3 == rank_WT_2) & (rank_WT_3 == rank_WT_1),
         flag_ranks_KD_987 = (rank_KD_9 == rank_KD_6) & (rank_KD_9 == rank_KD_7),
         flag_ranks_KD_654 = (rank_KD_6 == rank_KD_5) & (rank_KD_6 == rank_KD_4),
         flag_ranks_KD_321 = (rank_KD_3 == rank_KD_2) & (rank_KD_3 == rank_KD_1))


# sum(filtered2_per$rank_WT_9, filtered2_per$rank_WT_6, filtered2_per$rank_WT_3)/3

filtered2_per$e_log2_manual_avg = log2(as.numeric(filtered2_per$KD_elongation) / as.numeric(filtered2_per$WT_elongation))
#cols for final table and plots
#init_WT_manual_avg (WT initiation), WT_avg_next_2_codons (WT elongation), 
#init_KD_manual_avg (KD initiation), KD_avg_next_2_codons (KD elongation) (these all dont! pcs)
#avg_WT_f0, avg_KD_f0, init_log2fc_manual_avg (this is KD/WT initiation), flag_ranks_WT_987(and other flags), 
#cols to make: e_init_log2fc_manual_avg (log2(KD_elongation / WT_elongation))


dwnsm_filtered_for_plots = filtered2_per %>% 
  dplyr::select(GeneID,
                TranscriptID,
                GeneName,
                GeneDescription,
                start_ID,
                init_WT_manual_avg,
                WT_initiation,
                KD_manual_avg,
                KD_initiation,
                WT_avg_next_2_codons,
                WT_elongation,
                KD_avg_next_2_codons,
                KD_elongation,
                avg_WT_f0,
                avg_KD_f0,
                log2_WT_initiation,
                log2_WT_elongation,
                log2_KD_initiation,
                log2_KD_elongation,
                init_log2fc_manual_avg,
                e_log2_manual_avg,
                rank_WT_9,
                rank_WT_8,
                rank_WT_7,
                rank_WT_6,
                rank_WT_5,
                rank_WT_4,
                rank_WT_3,
                rank_WT_2,
                rank_WT_1,
                rank_KD_9,
                rank_KD_8,
                rank_KD_7,
                rank_KD_6,
                rank_KD_5,
                rank_KD_4,
                rank_KD_3,
                rank_KD_2,
                rank_KD_1,
                X.9_WT,
                X.8_WT,
                X.7_WT,
                X.6_WT,
                X.5_WT,
                X.4_WT,
                X.3_WT,
                X.2_WT,
                X.1_WT,
                X.9_KD,
                X.8_KD,
                X.7_KD,
                X.6_KD,
                X.5_KD,
                X.4_KD,
                X.3_KD,
                X.2_KD,
                X.1_KD,
                flag_ranks_WT_987,
                flag_ranks_WT_654,
                flag_ranks_WT_321,
                flag_ranks_KD_987,
                flag_ranks_KD_654,
                flag_ranks_KD_321)

#WT_i vs e
WT_i_vs_e = ggplot(data = dwnsm_filtered_for_plots, 
                   mapping = aes(x = log2_WT_initiation,
                                 y = log2_WT_elongation)) +
  geom_point()+
  labs(title = "WT_KD_i_vs_e",
       x = "log2_WT_initiation",
       y = "log2_WT_elongation")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
WT_i_vs_e
cor_r = cor(dwnsm_filtered_for_plots$log2_WT_initiation, dwnsm_filtered_for_plots$log2_WT_elongation, method = "pearson")
r_squared_WT_i_e = cor_r^2 


#KD i vs e: to get those that are actually elongating
KD_i_vs_e = ggplot(data = dwnsm_filtered_for_plots, 
                   mapping = aes(x = log2_KD_initiation,
                                 y = log2_KD_elongation)) +
  geom_point()+
  labs(title = "KD_i_vs_e",
       x = "log2_KD_initiation",
       y = "log2_KD_elongation")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
KD_i_vs_e
cor_r = cor(dwnsm_filtered_for_plots$log2_KD_initiation, dwnsm_filtered_for_plots$log2_KD_elongation, method = "pearson")
min(dwnsm_filtered_for_plots$KD_elongation)
dwnsm_filtered_for_plots1 = dwnsm_filtered_for_plots %>%
  filter(KD_initiation >= 0.001666667 )
  # filter(KD_elongation >= 0.001666667 ) #REMOVE FOR RESULT 2

KD_i_vs_e = ggplot(data = dwnsm_filtered_for_plots1, 
                   mapping = aes(x = log2_KD_initiation,
                                 y = log2_KD_elongation)) +
  geom_point()+
  labs(title = "KD_i_vs_e",
       x = "log2_KD_initiation",
       y = "log2_KD_elongation")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
KD_i_vs_e

write.csv(dwnsm_filtered_for_plots1, "./dwnsm_filtered_for_plots1_KD_RESULT2.csv", row.names = FALSE)

#cleaned plots----
#downstream plots

dwnsm_filtered_for_plots1 = read.csv("./dwnsm_filtered_for_plots1_KD_RESULT2.csv",
                                     sep = ",",
                                     header = TRUE)

KD_i_vs_e = ggplot(data = dwnsm_filtered_for_plots1, 
                   mapping = aes(x = log2_KD_initiation,
                                 y = log2_KD_elongation)) +
  geom_point()+
  labs(title = "KD Initiation vs Elongation",
       x = "log2 KD Initiation",
       y = "log2 KD Elongation")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
KD_i_vs_e
cor_r = cor(dwnsm_filtered_for_plots1$log2_KD_initiation, dwnsm_filtered_for_plots1$log2_KD_elongation, method = "pearson")
r_squared_KD_i_e = cor_r^2 

KD_i_vs_e_freq = ggMarginal(KD_i_vs_e,
                            type = "density",
                            fill = "darkgreen")
jpeg("./KD_i_vs_e_freq_R2.jpeg", width = 2000, height = 1600)
KD_i_vs_e_freq
dev.off()
KD_i_vs_e_freq

WT_i_vs_e2 = ggplot(data = dwnsm_filtered_for_plots1, 
                    mapping = aes(x = log2_WT_initiation,
                                  y = log2_WT_elongation)) +
  geom_point()+
  labs(title = "WT Initiation vs Elongation",
       x = "log2 WT Initiation",
       y = "log2 WT Elongation")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
WT_i_vs_e2
cor_r = cor(dwnsm_filtered_for_plots1$log2_WT_initiation, dwnsm_filtered_for_plots1$log2_WT_elongation, method = "pearson")
r_squared_WT_i_e = cor_r^2 

WT_i_vs_e2_freq = ggMarginal(WT_i_vs_e2,
                             type = "density",
                             fill = "darkgreen")
jpeg("./WT_i_vs_e2_freq_R2.jpeg", width = 2000, height = 1600)
WT_i_vs_e2_freq
dev.off()
WT_i_vs_e2_freq

#initiation KD vs WT    vs    elongation KD vs WT

i_KD_vs_WT_VS_e_KD_vs_WT = ggplot(data = dwnsm_filtered_for_plots1, 
                                  mapping = aes(x = init_log2fc_manual_avg,
                                                y = e_log2_manual_avg)) +
  geom_point()+
  labs(title = "i_KD_vs_WT_VS_e_KD_vs_WT",
       x = "log2(KD initiation / WT initiation)",
       y = "log2(KD elongation / WT elongation)")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
i_KD_vs_WT_VS_e_KD_vs_WT
cor_r = cor(dwnsm_filtered_for_plots1$init_log2fc_manual_avg, dwnsm_filtered_for_plots1$e_log2_manual_avg, method = "pearson")
r_squared = cor_r^2 

i_KD_vs_WT_VS_e_KD_vs_WT_freq = ggMarginal(i_KD_vs_WT_VS_e_KD_vs_WT,
                                           type = "density",
                                           fill = "darkgreen")
jpeg("./i_KD_vs_WT_VS_e_KD_vs_WT_freq_R2.jpeg", width = 2000, height = 1600)
i_KD_vs_WT_VS_e_KD_vs_WT_freq
dev.off()
i_KD_vs_WT_VS_e_KD_vs_WT_freq

#i vs fc
i_VS_i_KD_i_WT = ggplot(data = dwnsm_filtered_for_plots1, 
                        mapping = aes(x = log2_WT_initiation,
                                      y = init_log2fc_manual_avg)) +
  geom_point()+
  labs(title = "WT Initiation vs Fold Change",
       x = "log2 WTInitiation",
       y = "log2 Fold Change")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
i_VS_i_KD_i_WT
cor_r = cor(dwnsm_filtered_for_plots1$log2_WT_initiation, dwnsm_filtered_for_plots1$init_log2fc_manual_avg, method = "pearson")
r_squared = cor_r^2 

i_VS_i_KD_i_WT_freq = ggMarginal(i_VS_i_KD_i_WT,
                                 type = "density",
                                 fill = "darkgreen")
jpeg("./i_VS_i_KD_i_WT_freq_R2.jpeg", width = 2000, height = 1600)
i_VS_i_KD_i_WT_freq
dev.off()
i_VS_i_KD_i_WT_freq

#elongation vs periodicity
e_vs_per_WT = ggplot(data = dwnsm_filtered_for_plots1, 
                     mapping = aes(x = log2_WT_elongation,
                                   y = avg_WT_f0)) +
  geom_point()+
  labs(title = "WT Elongation vs Periodicity",
       x = "log2 WT elongation",
       y = "Periodicity")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
e_vs_per_WT
cor_r = cor(dwnsm_filtered_for_plots1$log2_WT_elongation, dwnsm_filtered_for_plots1$avg_WT_f0, method = "pearson")
r_squared = cor_r^2 

e_vs_per_WT_freq = ggMarginal(e_vs_per_WT,
                              type = "density",
                              fill = "darkgreen")
jpeg("./e_vs_per_WT_freq_R2.jpeg", width = 2000, height = 1600)
e_vs_per_WT_freq
dev.off()
e_vs_per_WT_freq

#elongation vs periodicity
e_vs_per_KD = ggplot(data = dwnsm_filtered_for_plots1, 
                     mapping = aes(x = log2_KD_elongation,
                                   y = avg_KD_f0)) +
  geom_point()+
  labs(title = "KD Elongation vs Periodicity",
       x = "log2 KD elongation",
       y = "Periodicity")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
e_vs_per_KD
cor_r = cor(dwnsm_filtered_for_plots1$log2_KD_elongation, dwnsm_filtered_for_plots1$avg_KD_f0, method = "pearson")
r_squared = cor_r^2 

e_vs_per_KD_freq = ggMarginal(e_vs_per_KD,
                              type = "density",
                              fill = "darkgreen")
jpeg("./e_vs_per_KD_freq_R2.jpeg", width = 2000, height = 1600)
e_vs_per_KD_freq
dev.off()
e_vs_per_KD_freq


#plots by group----
#subset by start codon

#this grouping is based off of fold change in initiation
dwnsm_filtered_for_plots1$start_type = sub("_.*$", "", dwnsm_filtered_for_plots1$start_ID)
group1 = c("distance", "atg")
group2 = c("ctg", "gtg", "ttg", "acg", "att", "ata")
group3 = c("atc", "aag", "agg")


group1_dwnsm_filtered = dwnsm_filtered_for_plots1 %>% 
  filter(start_type %in% group1)

group2_dwnsm_filtered = dwnsm_filtered_for_plots1 %>% 
  filter(start_type %in% group2)

group3_dwnsm_filtered = dwnsm_filtered_for_plots1 %>% 
  filter(start_type %in% group3)


#goup1----
#WT_i vs e
g1_WT_i_vs_e = ggplot(data = group1_dwnsm_filtered, 
                      mapping = aes(x = log2_WT_initiation,
                                    y = log2_WT_elongation)) +
  geom_point()+
  labs(title = "g1_WT_i_vs_e",
       x = "log2_WT_initiation",
       y = "log2_WT_elongation")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
g1_WT_i_vs_e
cor_r = cor(group1_dwnsm_filtered$log2_WT_initiation, group1_dwnsm_filtered$log2_WT_elongation, method = "pearson")
r_squared_WT_i_e = cor_r^2 

g1_WT_i_vs_e_freq = ggMarginal(g1_WT_i_vs_e,
                               type = "density",
                               fill = "darkgreen")
jpeg("./g1_WT_i_vs_e_freq_R2.jpeg", width = 2000, height = 1600)
g1_WT_i_vs_e_freq
dev.off()
g1_WT_i_vs_e_freq

#KD i vs e:
g1_KD_i_vs_e = ggplot(data = group1_dwnsm_filtered, 
                      mapping = aes(x = log2_KD_initiation,
                                    y = log2_KD_elongation)) +
  geom_point()+
  labs(title = "g1_KD_i_vs_e",
       x = "log2_KD_initiation",
       y = "log2_KD_elongation")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
g1_KD_i_vs_e
cor_r = cor(group1_dwnsm_filtered$log2_KD_initiation, group1_dwnsm_filtered$log2_KD_elongation, method = "pearson")
r_squared_KD_i_e = cor_r^2 

g1_KD_i_vs_e_freq = ggMarginal(g1_KD_i_vs_e,
                               type = "density",
                               fill = "darkgreen")
jpeg("./g1_KD_i_vs_e_freq_R2.jpeg", width = 2000, height = 1600)
g1_KD_i_vs_e_freq
dev.off()
g1_KD_i_vs_e_freq

#initiation KD vs WT    vs    elongation KD vs WT

g1_i_KD_vs_WT_VS_e_KD_vs_WT = ggplot(data = group1_dwnsm_filtered, 
                                     mapping = aes(x = init_log2fc_manual_avg,
                                                   y = e_log2_manual_avg)) +
  geom_point()+
  labs(title = "g1_i_KD_vs_WT_VS_e_KD_vs_WT",
       x = "log2(KD initiation / WT initiation)",
       y = "log2(KD elongation / WT elongation)")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
g1_i_KD_vs_WT_VS_e_KD_vs_WT
cor_r = cor(group1_dwnsm_filtered$init_log2fc_manual_avg, group1_dwnsm_filtered$e_log2_manual_avg, method = "pearson")
r_squared = cor_r^2 


g1_i_KD_vs_WT_VS_e_KD_vs_WT_freq = ggMarginal(g1_i_KD_vs_WT_VS_e_KD_vs_WT,
                                              type = "density",
                                              fill = "darkgreen")
jpeg("./g1_i_KD_vs_WT_VS_e_KD_vs_WT_freq_R2.jpeg", width = 2000, height = 1600)
g1_i_KD_vs_WT_VS_e_KD_vs_WT_freq
dev.off()
g1_i_KD_vs_WT_VS_e_KD_vs_WT_freq

#i vs fc
g1_i_VS_i_KD_i_WT = ggplot(data = group1_dwnsm_filtered, 
                           mapping = aes(x = log2_WT_initiation,
                                         y = init_log2fc_manual_avg)) +
  geom_point()+
  labs(title = "g1_i_VS_i_KD_i_WT",
       x = "log2_WT_initiation",
       y = "log2(KD i / WT i)")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
g1_i_VS_i_KD_i_WT
cor_r_g1_i_VS_i_KD_i_WT = cor(group1_dwnsm_filtered$log2_WT_initiation, group1_dwnsm_filtered$init_log2fc_manual_avg, method = "pearson")
r_squared_g1_i_VS_i_KD_i_WT = cor_r_g1_i_VS_i_KD_i_WT^2 

g1_i_VS_i_KD_i_WT_freq = ggMarginal(g1_i_VS_i_KD_i_WT,
                                    type = "density",
                                    fill = "darkgreen")
jpeg("./g1_i_VS_i_KD_i_WT_freq_R2.jpeg", width = 2000, height = 1600)
g1_i_VS_i_KD_i_WT_freq
dev.off()
g1_i_VS_i_KD_i_WT_freq

#group2----
#WT_i vs e
g2_WT_i_vs_e = ggplot(data = group2_dwnsm_filtered, 
                      mapping = aes(x = log2_WT_initiation,
                                    y = log2_WT_elongation)) +
  geom_point()+
  labs(title = "g2_WT_i_vs_e",
       x = "log2_WT_initiation",
       y = "log2_WT_elongation")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
g2_WT_i_vs_e
cor_r = cor(group2_dwnsm_filtered$log2_WT_initiation, group2_dwnsm_filtered$log2_WT_elongation, method = "pearson")
r_squared_WT_i_e = cor_r^2 

g2_WT_i_vs_e_freq = ggMarginal(g2_WT_i_vs_e,
                               type = "density",
                               fill = "darkgreen")
jpeg("./g2_WT_i_vs_e_freq_R2.jpeg", width = 2000, height = 1600)
g2_WT_i_vs_e_freq
dev.off()
g2_WT_i_vs_e_freq


#KD i vs e:
g2_KD_i_vs_e = ggplot(data = group2_dwnsm_filtered, 
                      mapping = aes(x = log2_KD_initiation,
                                    y = log2_KD_elongation)) +
  geom_point()+
  labs(title = "g2_KD_i_vs_e",
       x = "log2_KD_initiation",
       y = "log2_KD_elongation")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
g2_KD_i_vs_e
cor_r = cor(group2_dwnsm_filtered$log2_KD_initiation, group2_dwnsm_filtered$log2_KD_elongation, method = "pearson")
r_squared_KD_i_e = cor_r^2 

g2_KD_i_vs_e_freq = ggMarginal(g2_KD_i_vs_e,
                               type = "density",
                               fill = "darkgreen")
jpeg("./g2_KD_i_vs_e_freq_R2.jpeg", width = 2000, height = 1600)
g2_KD_i_vs_e_freq
dev.off()
g2_KD_i_vs_e_freq

#initiation KD vs WT    vs    elongation KD vs WT

g2_i_KD_vs_WT_VS_e_KD_vs_WT = ggplot(data = group2_dwnsm_filtered, 
                                     mapping = aes(x = init_log2fc_manual_avg,
                                                   y = e_log2_manual_avg)) +
  geom_point()+
  labs(title = "g2_i_KD_vs_WT_VS_e_KD_vs_WT",
       x = "log2(KD initiation / WT initiation)",
       y = "log2(KD elongation / WT elongation)")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
g2_i_KD_vs_WT_VS_e_KD_vs_WT
cor_r = cor(group2_dwnsm_filtered$init_log2fc_manual_avg, group2_dwnsm_filtered$e_log2_manual_avg, method = "pearson")
r_squared = cor_r^2 

g2_i_KD_vs_WT_VS_e_KD_vs_WT_freq = ggMarginal(g2_i_KD_vs_WT_VS_e_KD_vs_WT,
                                              type = "density",
                                              fill = "darkgreen")
jpeg("./g2_i_KD_vs_WT_VS_e_KD_vs_WT_freq_R2.jpeg", width = 2000, height = 1600)
g2_i_KD_vs_WT_VS_e_KD_vs_WT_freq
dev.off()
g2_i_KD_vs_WT_VS_e_KD_vs_WT_freq

g2_i_VS_i_KD_i_WT = ggplot(data = group2_dwnsm_filtered, 
                           mapping = aes(x = log2_WT_initiation,
                                         y = init_log2fc_manual_avg)) +
  geom_point()+
  labs(title = "g2_i_VS_i_KD_i_WT",
       x = "log2_WT_initiation",
       y = "log2(KD i / WT i)")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
g2_i_VS_i_KD_i_WT
cor_r_g2_i_VS_i_KD_i_WT = cor(group2_dwnsm_filtered$log2_WT_initiation, group2_dwnsm_filtered$init_log2fc_manual_avg, method = "pearson")
r_squared_g2_i_VS_i_KD_i_WT = cor_r_g2_i_VS_i_KD_i_WT^2 


g2_i_VS_i_KD_i_WT_freq = ggMarginal(g2_i_VS_i_KD_i_WT,
                                    type = "density",
                                    fill = "darkgreen")
jpeg("./g2_i_VS_i_KD_i_WT_freq_R2.jpeg", width = 2000, height = 1600)
g2_i_VS_i_KD_i_WT_freq
dev.off()
g2_i_VS_i_KD_i_WT_freq

#group3----
#WT_i vs e
g3_WT_i_vs_e = ggplot(data = group3_dwnsm_filtered, 
                      mapping = aes(x = log2_WT_initiation,
                                    y = log2_WT_elongation)) +
  geom_point()+
  labs(title = "g3_WT_i_vs_e",
       x = "log2_WT_initiation",
       y = "log2_WT_elongation")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
g3_WT_i_vs_e
cor_r = cor(group3_dwnsm_filtered$log2_WT_initiation, group3_dwnsm_filtered$log2_WT_elongation, method = "pearson")
r_squared_WT_i_e = cor_r^2 

g3_WT_i_vs_e_freq = ggMarginal(g3_WT_i_vs_e,
                               type = "density",
                               fill = "darkgreen")
jpeg("./g3_WT_i_vs_e_freq_R2.jpeg", width = 2000, height = 1600)
g3_WT_i_vs_e_freq
dev.off()
g3_WT_i_vs_e_freq

#KD i vs e:
g3_KD_i_vs_e = ggplot(data = group3_dwnsm_filtered, 
                      mapping = aes(x = log2_KD_initiation,
                                    y = log2_KD_elongation)) +
  geom_point()+
  labs(title = "g3_KD_i_vs_e",
       x = "log2_KD_initiation",
       y = "log2_KD_elongation")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
g3_KD_i_vs_e
cor_r = cor(group3_dwnsm_filtered$log2_KD_initiation, group3_dwnsm_filtered$log2_KD_elongation, method = "pearson")
r_squared_KD_i_e = cor_r^2 

g3_KD_i_vs_e_freq = ggMarginal(g3_KD_i_vs_e,
                               type = "density",
                               fill = "darkgreen")
jpeg("./g3_KD_i_vs_e_freq_R2.jpeg", width = 2000, height = 1600)
g3_KD_i_vs_e_freq
dev.off()
g3_KD_i_vs_e_freq

#initiation KD vs WT    vs    elongation KD vs WT

g3_i_KD_vs_WT_VS_e_KD_vs_WT = ggplot(data = group3_dwnsm_filtered, 
                                     mapping = aes(x = init_log2fc_manual_avg,
                                                   y = e_log2_manual_avg)) +
  geom_point()+
  labs(title = "g3_i_KD_vs_WT_VS_e_KD_vs_WT",
       x = "log2(KD initiation / WT initiation)",
       y = "log2(KD elongation / WT elongation)")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
g3_i_KD_vs_WT_VS_e_KD_vs_WT
cor_r = cor(group3_dwnsm_filtered$init_log2fc_manual_avg, group3_dwnsm_filtered$e_log2_manual_avg, method = "pearson")
r_squared = cor_r^2 

g3_i_KD_vs_WT_VS_e_KD_vs_WT_freq = ggMarginal(g3_i_KD_vs_WT_VS_e_KD_vs_WT,
                                              type = "density",
                                              fill = "darkgreen")
jpeg("./g3_i_KD_vs_WT_VS_e_KD_vs_WT_freq_R2.jpeg", width = 2000, height = 1600)
g3_i_KD_vs_WT_VS_e_KD_vs_WT_freq
dev.off()
g3_i_KD_vs_WT_VS_e_KD_vs_WT_freq


#i vs fc
g3_i_VS_i_KD_i_WT = ggplot(data = group3_dwnsm_filtered, 
                           mapping = aes(x = log2_WT_initiation,
                                         y = init_log2fc_manual_avg)) +
  geom_point()+
  labs(title = "g3_i_VS_i_KD_i_WT",
       x = "log2_WT_initiation",
       y = "log2(KD i / WT i)")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
g3_i_VS_i_KD_i_WT
cor_r_g3_i_VS_i_KD_i_WT = cor(group3_dwnsm_filtered$log2_WT_initiation, group3_dwnsm_filtered$init_log2fc_manual_avg, method = "pearson")
r_squared_g3_i_VS_i_KD_i_WT = cor_r_g3_i_VS_i_KD_i_WT^2 

g3_i_VS_i_KD_i_WT_freq = ggMarginal(g3_i_VS_i_KD_i_WT,
                                    type = "density",
                                    fill = "darkgreen")
jpeg("./g3_i_VS_i_KD_i_WT_freq_R2.jpeg", width = 2000, height = 1600)
g3_i_VS_i_KD_i_WT_freq
dev.off()
g3_i_VS_i_KD_i_WT_freq

dwnsm_summarised = dwnsm_filtered_for_plots1 %>% 
  group_by(start_type) %>% 
  summarise(avg_log2_WT_initiation = mean(log2_WT_initiation),
            avg_log2_KD_initiation = mean(log2_KD_initiation),
            avg_init_log2fc_manual_avg = mean(init_log2fc_manual_avg),
            avg_e_log2_manual_avg = mean(e_log2_manual_avg),
            overall_avg_WT_f0 = mean(avg_WT_f0),
            overall_avg_KD_f0 = mean(avg_KD_f0))
dwnsm_summarised

write.csv(dwnsm_summarised,
          "./dwnsm_summarised_KD_result2.csv",
          row.names = FALSE)



#colour coded groups----

dwnsm_filtered_for_plots1_groups = dwnsm_filtered_for_plots1 %>% 
  mutate(codon_group = case_when(start_type %in% group1 ~ 1,
                                 start_type %in% group2 ~ 2,
                                 start_type %in% group3 ~ 3,
                                 TRUE ~ NA_real_))

#i vs fc
g1_i_VS_i_KD_i_WT1 = ggplot(data = dwnsm_filtered_for_plots1_groups, 
                            mapping = aes(x = log2_WT_initiation,
                                          y =init_log2fc_manual_avg)) +
  geom_point(color = "black")+
  geom_point(data = dwnsm_filtered_for_plots1_groups %>% filter(codon_group == 1),
             colour = "green")+
  # scale_color_manual(values = c("1" = "black", "2" = "black", "3" = "green"))+
  labs(title = "Group 1 WT Initiation vs Fold Change",
       x = "log2 WT initiation",
       y = "log2 Fold Change")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
g1_i_VS_i_KD_i_WT1
cor_r_g1_i_VS_i_KD_i_WT = cor(dwnsm_filtered_for_plots1_groups$log2_WT_initiation, dwnsm_filtered_for_plots1_groups$init_log2fc_manual_avg, method = "pearson")
r_squared_g1_i_VS_i_KD_i_WT = cor_r_g1_i_VS_i_KD_i_WT^2 

g1_i_VS_i_KD_i_WT1_freq = ggMarginal(p = g1_i_VS_i_KD_i_WT1,
                                     data = dwnsm_filtered_for_plots1_groups %>% filter(codon_group == 1),
                                     type = "density",
                                     fill = "darkgreen")
jpeg("./g1_i_VS_i_KD_i_WT1_freq_R2.jpeg", width = 2000, height = 1600)
g1_i_VS_i_KD_i_WT1_freq
dev.off()
g1_i_VS_i_KD_i_WT1_freq


#group2
g2_i_VS_i_KD_i_WT1 = ggplot(data = dwnsm_filtered_for_plots1_groups, 
                            mapping = aes(x = log2_WT_initiation,
                                          y =init_log2fc_manual_avg)) +
  geom_point(color = "black")+
  geom_point(data = dwnsm_filtered_for_plots1_groups %>% filter(codon_group == 2),
             colour = "green")+
  # scale_color_manual(values = c("1" = "black", "2" = "black", "3" = "green"))+
  labs(title = "Group 2 WT Initiation vs Fold Change",
       x = "log2 WT initiation",
       y = "log2 Fold Change")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
g2_i_VS_i_KD_i_WT1
# cor_r_g2_i_VS_i_KD_i_WT = cor(dwnsm_filtered_for_plots1_groups$log2_WT_initiation, dwnsm_filtered_for_plots1_groups$log2fc_manual_avg, method = "pearson")
# r_squared_g1_i_VS_i_KD_i_WT = cor_r_g1_i_VS_i_KD_i_WT^2

g2_i_VS_i_KD_i_WT1_freq = ggMarginal(p = g2_i_VS_i_KD_i_WT1,
                                     data = dwnsm_filtered_for_plots1_groups %>% filter(codon_group == 2),
                                     type = "density",
                                     fill = "darkgreen")
jpeg("./g2_i_VS_i_KD_i_WT1_freq_R2.jpeg", width = 2000, height = 1600)
g2_i_VS_i_KD_i_WT1_freq
dev.off()
g2_i_VS_i_KD_i_WT1_freq

#group3
g3_i_VS_i_KD_i_WT1 = ggplot(data = dwnsm_filtered_for_plots1_groups, 
                            mapping = aes(x = log2_WT_initiation,
                                          y = init_log2fc_manual_avg)) +
  geom_point(color = "black")+
  geom_point(data = dwnsm_filtered_for_plots1_groups %>% filter(codon_group == 3),
             colour = "green")+
  # scale_color_manual(values = c("1" = "black", "2" = "black", "3" = "green"))+
  labs(title = "Group 3 WT Initiation vs Fold Change",
       x = "log2 WT initiation",
       y = "log2 Fold Change")+
  theme_bw() +
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
g3_i_VS_i_KD_i_WT1
# cor_r_g2_i_VS_i_KD_i_WT = cor(dwnsm_filtered_for_plots1_groups$log2_WT_initiation, dwnsm_filtered_for_plots1_groups$init_log2fc_manual_avg, method = "pearson")
# r_squared_g1_i_VS_i_KD_i_WT = cor_r_g1_i_VS_i_KD_i_WT^2

g3_i_VS_i_KD_i_WT1_freq = ggMarginal(p = g3_i_VS_i_KD_i_WT1,
                                     data = dwnsm_filtered_for_plots1_groups %>% filter(codon_group == 3),
                                     type = "density",
                                     fill = "darkgreen")
jpeg("./g3_i_VS_i_KD_i_WT1_freq_R2.jpeg", width = 2000, height = 1600)
g3_i_VS_i_KD_i_WT1_freq
dev.off()
g3_i_VS_i_KD_i_WT1_freq


#median plots----
#using dwnsm_filtered_for_plots1


#1. make bins in x axis for the below number
nrow(dwnsm_filtered_for_plots1)/19
#by: ranking in increasing order on the x axis in groups of 3.6k
#get the median x and median y value in each of those groups
#plot these medians
#2. get teh quartiles as boxes


#i_vs_fc_bins----
dwnsm_filtered_for_plots1 = read.csv("./dwnsm_filtered_for_plots1_KD_RESULT2.csv",
                                     sep = ",",
                                     header = TRUE)
groups = seq(from = 1, to = nrow(dwnsm_filtered_for_plots1), by = nrow(dwnsm_filtered_for_plots1)/19)
starts = groups[1:18]
ends = groups[2:19]
bin = 1:18
bins_df = data.frame(cbind(starts, ends, bin))

dwnsm_filtered_bins = dwnsm_filtered_for_plots1
i_vs_fc_bins = dwnsm_filtered_bins %>% 
  select(GeneID, start_ID, log2_WT_initiation, init_log2fc_manual_avg ) %>% 
  arrange(log2_WT_initiation)
index = 1:nrow(i_vs_fc_bins)
i_vs_fc_bins = cbind(i_vs_fc_bins, index)
i_vs_fc_bins = inner_join(x = i_vs_fc_bins,
                          y = bins_df,
                          by = join_by(index >= starts, index < ends))

i_vs_fc_bins = i_vs_fc_bins %>%
  group_by(bin) %>%
  summarise(median_WT_initiation = median(log2_WT_initiation),
            median_fc = median(init_log2fc_manual_avg),
            WT_initiation_q1 = quantile(log2_WT_initiation, 0.25, na.rm = TRUE),
            WT_initiation_q3 = quantile(log2_WT_initiation, 0.75, na.rm = TRUE),
            init_log2fc_manual_avg_q1 = quantile(init_log2fc_manual_avg, 0.25, na.rm = TRUE),
            init_log2fc_manual_avg_q3 = quantile(init_log2fc_manual_avg, 0.75, na.rm = TRUE))


med_WTi_vs_fc = ggplot(data = i_vs_fc_bins,
                       mapping = aes(x = median_WT_initiation,
                                     y = median_fc)) +
  geom_point()+
  labs(title = "Bin Median WT Initiation vs Fold Change",
       x = "median WT Initiation",
       y = "median WT Elongation")+
  theme_bw() +
  geom_errorbarh(aes(xmin = WT_initiation_q1, xmax = WT_initiation_q3),
                 height = 0.1) +
  geom_errorbar(aes(ymin = init_log2fc_manual_avg_q1, ymax = init_log2fc_manual_avg_q3),
                width = 0.1)+
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
med_WTi_vs_fc
cor_r = cor(i_vs_fc_bins$median_WT_initiation, i_vs_fc_bins$median_fc, method = "pearson")
r_squared = cor_r^2

jpeg("./med_WTi_vs_fc_bins_freq_R2.jpeg", width = 2000, height = 1600)
med_WTi_vs_fc
dev.off()


#KD i vs e bins----
KD_i_vs_e_bins = dwnsm_filtered_bins %>% 
  select(GeneID, start_ID, log2_KD_initiation, log2_KD_elongation ) %>% 
  arrange(log2_KD_initiation)
index = 1:nrow(KD_i_vs_e_bins)
KD_i_vs_e_bins = cbind(KD_i_vs_e_bins, index)
KD_i_vs_e_bins = inner_join(x = KD_i_vs_e_bins,
                            y = bins_df,
                            by = join_by(index >= starts, index < ends))

KD_i_vs_e_bins = KD_i_vs_e_bins %>%
  group_by(bin) %>%
  summarise(median_KD_initiation = median(log2_KD_initiation),
            median_elongation = median(log2_KD_elongation),
            KD_initiation_q1 = quantile(log2_KD_initiation, 0.25, na.rm = TRUE),
            KD_initiation_q3 = quantile(log2_KD_initiation, 0.75, na.rm = TRUE),
            log2_KD_elongation_q1 = quantile(log2_KD_elongation, 0.25, na.rm = TRUE),
            log2_KD_elongation_q3 = quantile(log2_KD_elongation, 0.75, na.rm = TRUE))


KD_i_vs_e_bins_plot = ggplot(data = KD_i_vs_e_bins,
                             mapping = aes(x = median_KD_initiation,
                                           y = median_elongation)) +
  geom_point()+
  labs(title = "Bin Median KD Initiation vs Fold Change",
       x = "median KD Initiation",
       y = "median KD Elongation")+
  theme_bw() +
  geom_errorbarh(aes(xmin = KD_initiation_q1, xmax = KD_initiation_q3),
                 height = 0.1) +
  geom_errorbar(aes(ymin = log2_KD_elongation_q1, ymax = log2_KD_elongation_q3),
                width = 0.1)+
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
KD_i_vs_e_bins_plot

# df_for_marginals = dwnsm_filtered_for_plots1
# colnames(df_for_marginals)[16:17] = c("median_WT_initiation", "median_elongation")
# 
# KD_i_vs_e_bins_plot_freq = ggMarginal(KD_i_vs_e_bins_plot,
#                                        data = dwnsm_filtered_for_plots1,
#                              type = "density",
#                              fill = "darkgreen")

jpeg("./KD_i_vs_e_bins_plot_R2.jpeg", width = 2000, height = 1600)
KD_i_vs_e_bins_plot
dev.off()

#WT_i_vs_e_bins----

WT_i_vs_e_bins = dwnsm_filtered_bins %>% 
  select(GeneID, start_ID, log2_WT_initiation, log2_WT_elongation ) %>% 
  arrange(log2_WT_initiation)
index = 1:nrow(WT_i_vs_e_bins)
WT_i_vs_e_bins = cbind(WT_i_vs_e_bins, index)
WT_i_vs_e_bins = inner_join(x = WT_i_vs_e_bins,
                            y = bins_df,
                            by = join_by(index >= starts, index < ends))

WT_i_vs_e_bins = WT_i_vs_e_bins %>%
  group_by(bin) %>%
  summarise(median_WT_initiation = median(log2_WT_initiation),
            median_elongation = median(log2_WT_elongation),
            WT_initiation_q1 = quantile(log2_WT_initiation, 0.25, na.rm = TRUE),
            WT_initiation_q3 = quantile(log2_WT_initiation, 0.75, na.rm = TRUE),
            log2_WT_elongation_q1 = quantile(log2_WT_elongation, 0.25, na.rm = TRUE),
            log2_WT_elongation_q3 = quantile(log2_WT_elongation, 0.75, na.rm = TRUE))


WT_i_vs_e_bins_plot = ggplot(data = WT_i_vs_e_bins,
                             mapping = aes(x = median_WT_initiation,
                                           y = median_elongation)) +
  geom_point()+
  labs(title = "Bin Median WT Initiation vs Fold Change",
       x = "median WT Initiation",
       y = "median WT Elongation")+
  theme_bw() +
  geom_errorbarh(aes(xmin = WT_initiation_q1, xmax = WT_initiation_q3),
                 height = 0.1) +
  geom_errorbar(aes(ymin = log2_WT_elongation_q1, ymax = log2_WT_elongation_q3),
                width = 0.1)+
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
WT_i_vs_e_bins_plot

jpeg("./WT_i_vs_e_bins_plot_R2.jpeg", width = 2000, height = 1600)
WT_i_vs_e_bins_plot
dev.off()



#groups with medians----
dwnsm_filtered_for_plots1$start_type = sub("_.*$", "", dwnsm_filtered_for_plots1$start_ID)
group1 = c("distance", "atg")
group2 = c("ctg", "gtg", "ttg", "acg", "att", "ata")
group3 = c("atc", "aag", "agg")


group1_dwnsm_filtered = dwnsm_filtered_for_plots1 %>% 
  filter(start_type %in% group1)

group2_dwnsm_filtered = dwnsm_filtered_for_plots1 %>% 
  filter(start_type %in% group2)

group3_dwnsm_filtered = dwnsm_filtered_for_plots1 %>% 
  filter(start_type %in% group3)

#get median of g1, g2 and g3
#plot separately first


#g1 i vs fc----
groups_g1 = seq(from = 1, to = nrow(group1_dwnsm_filtered), by = nrow(group1_dwnsm_filtered)/11)
starts_g1 = groups_g1[1:10]
ends_g1 = groups_g1[2:11]
bin_g1 = 1:10
bins_df_g1 = data.frame(cbind(starts_g1, ends_g1, bin_g1))

dwnsm_filtered_bins_g1 = group1_dwnsm_filtered
i_vs_fc_bins_g1 = dwnsm_filtered_bins_g1 %>% 
  select(GeneID, start_ID, log2_WT_initiation, init_log2fc_manual_avg ) %>% 
  arrange(log2_WT_initiation)
index = 1:nrow(i_vs_fc_bins_g1)
i_vs_fc_bins_g1 = cbind(i_vs_fc_bins_g1, index)
i_vs_fc_bins_g1 = inner_join(x = i_vs_fc_bins_g1,
                             y = bins_df_g1,
                             by = join_by(index >= starts_g1, index < ends_g1))
# colnames(i_vs_fc_bins_g1)
i_vs_fc_bins_g1 = i_vs_fc_bins_g1 %>%
  group_by(bin_g1) %>%
  summarise(median_WT_initiation = median(log2_WT_initiation),
            median_fc = median(init_log2fc_manual_avg),
            WT_initiation_q1 = quantile(log2_WT_initiation, 0.25, na.rm = TRUE),
            WT_initiation_q3 = quantile(log2_WT_initiation, 0.75, na.rm = TRUE),
            fc_q1 = quantile(init_log2fc_manual_avg, 0.25, na.rm = TRUE),
            fc_q3 = quantile(init_log2fc_manual_avg, 0.75, na.rm = TRUE))


i_vs_fc_bins_g1_plot = ggplot(data = i_vs_fc_bins_g1,
                              mapping = aes(x = median_WT_initiation,
                                            y = median_fc)) +
  geom_point()+
  labs(title = "Group 1 WT Initiation vs Fold Change",
       x = "Median WT Initiation",
       y = "Median Fold Change")+
  theme_bw() +
  geom_errorbarh(aes(xmin = WT_initiation_q1, xmax = WT_initiation_q3),
                 height = 0.1) +
  geom_errorbar(aes(ymin = fc_q1, ymax = fc_q3),
                width = 0.1)+
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
i_vs_fc_bins_g1_plot

jpeg("./i_vs_fc_bins_g1_R2.jpeg", width = 2000, height = 1600)
i_vs_fc_bins_g1_plot
dev.off()



#g2 i vs fc----
groups_g2 = seq(from = 1, to = nrow(group2_dwnsm_filtered), by = nrow(group2_dwnsm_filtered)/11)
starts_g2 = groups_g2[1:10]
ends_g2 = groups_g2[2:11]
bin_g2 = 1:10
bins_df_g2 = data.frame(cbind(starts_g2, ends_g2, bin_g2))

dwnsm_filtered_bins_g2 = group2_dwnsm_filtered
i_vs_fc_bins_g2 = dwnsm_filtered_bins_g2 %>% 
  select(GeneID, start_ID, log2_WT_initiation, init_log2fc_manual_avg ) %>% 
  arrange(log2_WT_initiation)
index = 1:nrow(i_vs_fc_bins_g2)
i_vs_fc_bins_g2 = cbind(i_vs_fc_bins_g2, index)
i_vs_fc_bins_g2 = inner_join(x = i_vs_fc_bins_g2,
                             y = bins_df_g2,
                             by = join_by(index >= starts_g2, index < ends_g2))
# colnames(i_vs_fc_bins_g2)
i_vs_fc_bins_g2 = i_vs_fc_bins_g2 %>%
  group_by(bin_g2) %>%
  summarise(median_WT_initiation = median(log2_WT_initiation),
            median_fc = median(init_log2fc_manual_avg),
            WT_initiation_q1 = quantile(log2_WT_initiation, 0.25, na.rm = TRUE),
            WT_initiation_q3 = quantile(log2_WT_initiation, 0.75, na.rm = TRUE),
            fc_q1 = quantile(init_log2fc_manual_avg, 0.25, na.rm = TRUE),
            fc_q3 = quantile(init_log2fc_manual_avg, 0.75, na.rm = TRUE))


i_vs_fc_bins_g2_plot = ggplot(data = i_vs_fc_bins_g2,
                              mapping = aes(x = median_WT_initiation,
                                            y = median_fc)) +
  geom_point()+
  labs(title = "Group 2 WT Initiation vs Fold Change",
       x = "Median WT Initiation",
       y = "Median Fold Change")+
  theme_bw() +
  geom_errorbarh(aes(xmin = WT_initiation_q1, xmax = WT_initiation_q3),
                 height = 0.1) +
  geom_errorbar(aes(ymin = fc_q1, ymax = fc_q3),
                width = 0.1)+
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
i_vs_fc_bins_g2_plot

jpeg("./i_vs_fc_bins_g2_R2.jpeg", width = 2000, height = 1600)
i_vs_fc_bins_g2_plot
dev.off()





#g3 i vs fc----
groups_g3 = seq(from = 1, to = nrow(group3_dwnsm_filtered), by = nrow(group3_dwnsm_filtered)/11)
starts_g3 = groups_g3[1:10]
ends_g3 = groups_g3[2:11]
bin_g3 = 1:10
bins_df_g3 = data.frame(cbind(starts_g3, ends_g3, bin_g3))

dwnsm_filtered_bins_g3 = group3_dwnsm_filtered
i_vs_fc_bins_g3 = dwnsm_filtered_bins_g3 %>% 
  select(GeneID, start_ID, log2_WT_initiation, init_log2fc_manual_avg ) %>% 
  arrange(log2_WT_initiation)
index = 1:nrow(i_vs_fc_bins_g3)
i_vs_fc_bins_g3 = cbind(i_vs_fc_bins_g3, index)
i_vs_fc_bins_g3 = inner_join(x = i_vs_fc_bins_g3,
                             y = bins_df_g3,
                             by = join_by(index >= starts_g3, index < ends_g3))
# colnames(i_vs_fc_bins_g3)
i_vs_fc_bins_g3 = i_vs_fc_bins_g3 %>%
  group_by(bin_g3) %>%
  summarise(median_WT_initiation = median(log2_WT_initiation),
            median_fc = median(init_log2fc_manual_avg),
            WT_initiation_q1 = quantile(log2_WT_initiation, 0.25, na.rm = TRUE),
            WT_initiation_q3 = quantile(log2_WT_initiation, 0.75, na.rm = TRUE),
            fc_q1 = quantile(init_log2fc_manual_avg, 0.25, na.rm = TRUE),
            fc_q3 = quantile(init_log2fc_manual_avg, 0.75, na.rm = TRUE))


i_vs_fc_bins_g3_plot = ggplot(data = i_vs_fc_bins_g3,
                              mapping = aes(x = median_WT_initiation,
                                            y = median_fc)) +
  geom_point()+
  labs(title = "Group 3 WT Initiation vs Fold Change",
       x = "Median WT Initiation",
       y = "Median Fold Change")+
  theme_bw() +
  geom_errorbarh(aes(xmin = WT_initiation_q1, xmax = WT_initiation_q3),
                 height = 0.1) +
  geom_errorbar(aes(ymin = fc_q1, ymax = fc_q3),
                width = 0.1)+
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )
i_vs_fc_bins_g3_plot

jpeg("./i_vs_fc_bins_g3_R2.jpeg", width = 2000, height = 1600)
i_vs_fc_bins_g3_plot
dev.off()

summary_info = dwnsm_filtered_for_plots1 %>% 
  select(GeneID, start_ID, WT_initiation, init_log2fc_manual_avg) %>% 
  distinct()

summary_info1 = summary_info %>% 
  summarise(mean_WT_initiation = mean(WT_initiation, na.rm = TRUE ),
            median_WT_initiation = median(WT_initiation, na.rm = TRUE ),
            mean_init_log2fc_manual_avg = mean(init_log2fc_manual_avg, na.rm = TRUE ),
            median_init_log2fc_manual_avg = median(init_log2fc_manual_avg, na.rm = TRUE ))
write.csv(summary_info1,
          "./summary_info1_KD_result2.csv",
          row.names = FALSE)

# mean(dwnsm_filtered_for_plots1$WT_initiation)
# median(dwnsm_filtered_for_plots1$WT_initiation)
# 
# mean(dwnsm_filtered_for_plots1$init_log2fc_manual_avg)
# median(dwnsm_filtered_for_plots1$init_log2fc_manual_avg)






#CM*: average of avg occupancies----
#get sum of all the manual avgs (not in log space)
#include error bars
#(log space)
sample_agg_df_cdsType = read.csv("./sample_agg_df_cdsType_KD.csv",
                                 sep = ",",
                                 header = TRUE)
sample_agg_df_for_plots = sample_agg_df_cdsType %>%
  mutate(start_codon_type_new = case_when(
    (start_codon_type == "CDS_start" & cds_start_type == "ATG") ~ "CDS",
    (start_codon_type == "CDS_start" & cds_start_type != "ATG") ~ "CDS_nc",
    TRUE ~ start_codon_type
  ))
colnames(sample_agg_df_cdsType)
colnames(sample_agg_df_for_plots)

dwnsm_filtered_for_plots1 = read.csv("./dwnsm_filtered_for_plots1_KD_RESULT2.csv",
                                     sep = ",",
                                     header = TRUE)

dwnsm_filtered_for_plots1_start_type = left_join(x = dwnsm_filtered_for_plots1,
                                                 y = sample_agg_df_for_plots,
                                                 by = c("GeneID", "TranscriptID", "start_ID"))
dwnsm_filtered_for_plots1_start_type = distinct(dwnsm_filtered_for_plots1_start_type)

dwnsm_filtered_for_plots1_start_type =   distinct(dwnsm_filtered_for_plots1_start_type)

colnames(dwnsm_filtered_for_plots1_start_type)

downsm_ratios_psite_occupied = read.csv("./downsm_ratios_psite_occupied_KD.csv",
                                        sep = ",",
                                        header = TRUE)

dwnsm_filtered_for_plots1_start_type_manAvg = left_join(x = dwnsm_filtered_for_plots1_start_type,
                                                        y = downsm_ratios_psite_occupied,
                                                        by = c("GeneID", "TranscriptID", "start_ID"))

write.csv(dwnsm_filtered_for_plots1_start_type,
          "./dwnsm_filtered_for_plots1_start_type_KD_result2.csv",
          row.names = FALSE)

colnames(dwnsm_filtered_for_plots1_start_type_manAvg)

sum_plot_sample_agg_df = dwnsm_filtered_for_plots1_start_type_manAvg %>%
  select(GeneID,
         TranscriptID,
         start_ID,
         start_codon_type_new,
         WT_manual_avg, #from downsm occupied, to avoid pc
         KD_manual_avg.y, #from downsm occupied, to avoid pc
         sample_type)
sum_plot_sample_agg_df = distinct(sum_plot_sample_agg_df)

write.csv(sum_plot_sample_agg_df,
          "./non_log_manual_avg_per_start_result2.csv",
          row.names = FALSE)



sum_df = sum_plot_sample_agg_df %>%
  filter(start_codon_type_new != "CDS_nc") %>%
  dplyr::select(start_codon_type_new, WT_manual_avg, KD_manual_avg.y)

colnames(sum_df)[2:3] = c("WT", "KD")

sum_df = sum_df %>%
  pivot_longer(cols = c(WT, KD),
               names_to = "condition",
               values_to = "avg")
sum_df = sum_df %>%
  group_by(start_codon_type_new, condition) %>%
  summarise(average_initiation = mean(avg, na.rm = TRUE),
            sem = sd(avg, na.rm = TRUE) / sqrt(sum(!is.na(avg))))

sum_df$start_codon_type_new = toupper(gsub("t", "u", sum_df$start_codon_type_new ))

sum_df_avg1 = sum_df %>%
  dplyr::select(start_codon_type_new,
                condition,
                average_initiation,
                sem) %>%
  distinct() %>%
  mutate(start_codon_type_new = factor(start_codon_type_new,
                                       levels = c("CDS",
                                                  "AUG",
                                                  "CUG",
                                                  "GUG",
                                                  "UUG",
                                                  "ACG",
                                                  "AUU",
                                                  "AUC",
                                                  "AUA",
                                                  "AGG",
                                                  "AAG"))) %>%
  mutate(condition = factor(condition,
                            levels = c("WT", "KD")))

manual_avg_avgerages_KD = ggplot(data = sum_df_avg1,
                                 mapping = aes(x = start_codon_type_new,
                                               y = average_initiation,
                                               fill = condition)) +
  geom_bar(
    stat = "identity",
    position = position_dodge(width = 0.6),
    width = 0.6,
    linewidth = 1.5
  )+
  geom_errorbar(
    aes(ymin = average_initiation - sem,
        ymax = average_initiation + sem),
    position = position_dodge(width = 0.6),
    width = 0.2,   
    linewidth = 0.9
  ) +
  scale_fill_manual(values=c("WT" = "darkturquoise",
                             "KD" = "red"))+
  labs(title = "Average occupancy in WT and KD for each start",
       x = "Start codon",
       y = "Average Occupancy")+
  theme_bw()+
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45) ,                        
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )+
  scale_y_continuous(labels = scales::label_number())



#KD
jpeg("./avg_occ_KD_R2.jpeg", width = 2000, height = 1600)
manual_avg_avgerages_KD
dev.off()


# #CM: scatter median per start----
# sum_plot_sample_agg_df = read.csv("./non_log_manual_avg_per_start.csv",
#                                   sep = ",",
#                                   header = TRUE)
# 
# fc_df_for_scatter = sum_plot_sample_agg_df %>%
#   filter(start_codon_type_new != "CDS_nc") %>%
#   dplyr::select(start_codon_type_new, WT_manual_avg, KD_manual_avg.y)
# 
# colnames(fc_df_for_scatter)[2:3] = c("WT", "KD")
# 
# fc_df_for_scatter = fc_df_for_scatter %>%
#   pivot_longer(cols = c(WT, KD),
#                names_to = "condition",
#                values_to = "manual_avg")
# 
# fc_df_for_scatter = fc_df_for_scatter %>%
#   mutate(start_codon_type_new = toupper(gsub("t", "u", start_codon_type_new)),
#          start_codon_type_new = factor(start_codon_type_new,
#                                        levels = c("CDS",
#                                                   "AUG",
#                                                   "CUG",
#                                                   "UUG",
#                                                   "GUG",
#                                                   "AUU",
#                                                   "ACG",
#                                                   "AUC",
#                                                   "AUA",
#                                                   "AAG",
#                                                   "AGG")))%>%
#   mutate(condition = factor(condition,
#                             levels = c("WT", "KD")))
# 
# 
# 
# occupancy_scatter = ggplot(data = fc_df_for_scatter,
#                            mapping = aes(x = start_codon_type_new,
#                                          y = manual_avg,
#                                          fill = condition,
#                                          color = condition)) +
#   geom_point(
#     position = position_jitterdodge(
#       jitter.width = 0.15,
#       dodge.width = 0.6
#     ),
#     alpha = 0.25,
#     size = 20,
#     shape = 21,
#     stroke = 1
#   ) +
#   scale_fill_manual(values = c("WT" = "darkturquoise", "KD" = "red")) +
#   scale_color_manual(values = c("WT" = "darkturquoise", "KD" = "red"))+
#   theme(
#     plot.title = element_text(size = 50, face = "bold"),
#     axis.text.y = element_text(size = 45),                         
#     axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
#     axis.title = element_text(size = 45),                  
#     legend.title = element_text(size = 45),
#     legend.text = element_text(size = 35,)
#   )
# 
# 
# jpeg("./scatter_occupancy_KD_R2.jpeg", width = 2000, height = 1600)
# occupancy_scatter
# dev.off()


# #CM: overlay the two graphs----
# combined_plot = ggplot() +
#   # Bars (from summary data)
#   geom_bar(
#     data = sum_df_avg1,
#     aes(x = start_codon_type_new,
#         y = average_initiation,
#         fill = condition),
#     stat = "identity",
#     position = position_dodge(width = 0.6),
#     width = 0.6,
#     linewidth = 1.5,
#     alpha = 0.6   # make bars semi-transparent so points show up on top
#   ) +
#   # Error bars (from summary data)
#   geom_errorbar(
#     data = sum_df_avg1,
#     aes(x = start_codon_type_new,
#         ymin = average_initiation - sem,
#         ymax = average_initiation + sem,
#         group = condition),
#     position = position_dodge(width = 0.6),
#     width = 0.2,
#     linewidth = 0.9
#   ) +
#   # Individual data points (from raw data)
#   geom_point(
#     data = fc_df_for_scatter,
#     aes(x = start_codon_type_new,
#         y = manual_avg,
#         fill = condition,
#         color = condition),
#     position = position_jitterdodge(
#       jitter.width = 0.15,
#       dodge.width = 0.6
#     ),
#     alpha = 0.5,
#     size = 8,         # I'd reduce this from 20 — points were huge
#     shape = 21,
#     stroke = 1
#   ) +
#   scale_fill_manual(values = c("WT" = "darkturquoise", "KD" = "red")) +
#   scale_color_manual(values = c("WT" = "darkturquoise", "KD" = "red")) +
#   labs(title = "Average occupancy in WT and KD for each start",
#        x = "Start codon",
#        y = "Average Occupancy") +
#   theme_bw() +
#   theme(
#     plot.title = element_text(size = 50, face = "bold"),
#     axis.text.y = element_text(size = 45),
#     axis.text.x = element_text(size = 45, angle = 45, hjust = 1),
#     axis.title = element_text(size = 45),
#     legend.title = element_text(size = 45),
#     legend.text = element_text(size = 35)
#   ) +
#   scale_y_continuous(labels = scales::label_number())
# 
# jpeg("./combined_bars_scatter_KD_R2.jpeg", width = 2000, height = 1600)
# combined_plot
# dev.off()


#CM*: avg log2fc----

dwnsm_filtered_for_plots1_start_type_KD = read.csv("dwnsm_filtered_for_plots1_start_type_KD_result2.csv")

fc_df_for_plot = dwnsm_filtered_for_plots1_start_type_KD %>%
  filter(start_codon_type_new != "CDS_nc")

fc_df_avgs = fc_df_for_plot %>%
  dplyr::select(start_codon_type_new,
                init_log2fc_manual_avg) %>%
  group_by(start_codon_type_new) %>%
  summarise(
    avg_fc = median(init_log2fc_manual_avg, na.rm = TRUE ),
    sd = sd(init_log2fc_manual_avg, na.rm = TRUE),
    n = n(),
    se = sd/sqrt(n))

fc_df_avgs$start_codon_type_new = toupper(gsub("t", "u", fc_df_avgs$start_codon_type_new ))

#using order of WT occupancy on start
fc_df_avgs = fc_df_avgs %>%
  dplyr::select(start_codon_type_new,
                avg_fc,
                se) %>%
  distinct() %>%
  mutate(start_codon_type_new = factor(start_codon_type_new,
                                       levels = c("CDS",
                                                  "AUG",
                                                  "CUG",
                                                  "GUG",
                                                  "UUG",
                                                  "ACG",
                                                  "AUU",
                                                  "AUC",
                                                  "AUA",
                                                  "AGG",
                                                  "AAG")))

fc_manual_avg_plot = ggplot(data = fc_df_avgs,
                            mapping = aes(x = start_codon_type_new,
                                          y = avg_fc)) +
  geom_bar(
    stat = "identity",
    position = position_dodge2(padding = 0, preserve = "single"), 
    width = 0.6,   
    color = "black", 
    fill = "white",  
    linewidth = 1.5 
  )+
  geom_errorbar(aes(ymin = avg_fc - se,
                    ymax = avg_fc + se),
                width = 0.2)+
  labs(title = "Average Fold Change For Each Start",
       x = "Start Codon Type",
       y = "Average Fold Change")+
  theme_bw()+
  scale_y_continuous(limits = c(-2, 0.15))+
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45),                         
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
    axis.title = element_text(size = 45),                  
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35,)
  )


jpeg("./avg_fc_KD_R2.jpeg", width = 2000, height = 1600)
fc_manual_avg_plot
dev.off()

#CM*: scatter plot log values----
KD_dwnsm_filtered_for_plots1 = read.csv("dwnsm_filtered_for_plots1_start_type_KD_result2.csv")

sample_agg_df_cdsType = read.csv("./sample_agg_df_cdsType_KD.csv",
                                 sep = ",",
                                 header = TRUE)
sample_agg_df_for_plots = sample_agg_df_cdsType %>% 
  mutate(start_codon_type_new = case_when(
    (start_codon_type == "CDS_start" & cds_start_type == "ATG") ~ "CDS",
    (start_codon_type == "CDS_start" & cds_start_type != "ATG") ~ "CDS_nc",
    TRUE ~ start_codon_type
  ))


gene_start_type = sample_agg_df_for_plots %>%
  dplyr::select(GeneID, TranscriptID, start_ID, start_codon_type_new) %>% 
  distinct()

KD_dwnsm_filtered_for_plots1_start_type = inner_join(x = KD_dwnsm_filtered_for_plots1,
                                                     y = gene_start_type,
                                                     by = c("GeneID", "TranscriptID", "start_ID"))

colnames(KD_dwnsm_filtered_for_plots1)

fc_df_for_scatter = KD_dwnsm_filtered_for_plots1_start_type %>% 
  filter(start_codon_type_new.x != "CDS_nc") %>% 
  dplyr::select(start_codon_type_new.x, log2_WT_initiation, log2_KD_initiation) %>% 
  mutate(start_codon_type_new = toupper(gsub("t", "u", start_codon_type_new.x)),
         start_codon_type_new = factor(start_codon_type_new,
                                       levels = c("CDS",
                                                  "AUG",
                                                  "CUG",
                                                  "GUG",
                                                  "UUG",
                                                  "ACG",
                                                  "AUU",
                                                  "AUC",
                                                  "AUA",
                                                  "AGG",
                                                  "AAG"))) %>% 
  dplyr::select(start_codon_type_new, log2_WT_initiation, log2_KD_initiation)


colnames(fc_df_for_scatter)[2:3] = c("WT", "KD")

fc_df_for_scatter = fc_df_for_scatter %>%
  pivot_longer(cols = c(WT, KD),
               names_to = "condition",
               values_to = "manual_avg")

fc_df_for_scatter$condition = factor(fc_df_for_scatter$condition,
                                     levels = c("WT", "KD"))


occupancy_scatter = ggplot(data = fc_df_for_scatter,
                           mapping = aes(x = start_codon_type_new,
                                         y = manual_avg,
                                         fill = condition,
                                         color = condition)) +
  geom_point(
    position = position_jitterdodge(
      jitter.width = 0.45,
      dodge.width = 0.6
    ),
    alpha = 0.15,
    size = 5,
    shape = 21,
    stroke = 1
  ) +
  geom_boxplot(
    aes(group = interaction(start_codon_type_new, condition)),
    fill = NA,
    outlier.shape = NA,
    width = 0.5,
    position = position_dodge(width = 0.6), 
    linewidth = 1,
    color = "black"
  )+
  scale_fill_manual(values = c("WT" = "darkturquoise", "KD" = "red")) +
  scale_color_manual(values = c("WT" = "darkturquoise", "KD" = "red"))+
  labs(title = "Log WT and KD Initiation At Each Start Codon Type",
       x = "Start Codon Type",
       y = "Log WT and KD Initiation")+
  theme_bw()+
  theme(
    plot.title = element_text(size = 50, face = "bold"),
    axis.text.y = element_text(size = 45),
    axis.text.x = element_text(size = 45, angle = 45, hjust = 1),
    axis.title = element_text(size = 45),
    legend.title = element_text(size = 45),
    legend.text = element_text(size = 35)
  )

jpeg("./scatter_log_occupancy_KD_R2.jpeg", width = 2000, height = 1600)
occupancy_scatter
dev.off()


# 
# # CM: med of avgs----
# dwnsm_filtered_for_plots1 = read.csv("./dwnsm_filtered_for_plots1_KD_RESULT2.csv",
#                                      sep = ",",
#                                      header = TRUE)
# 
# sample_agg_df_cdsType = read.csv("./sample_agg_df_cdsType_KD.csv",
#                                  sep = ",",
#                                  header = TRUE)
# sample_agg_df_for_plots = sample_agg_df_cdsType %>%
#   mutate(start_codon_type_new = case_when(
#     (start_codon_type == "CDS_start" & cds_start_type == "ATG") ~ "CDS",
#     (start_codon_type == "CDS_start" & cds_start_type != "ATG") ~ "CDS_nc",
#     TRUE ~ start_codon_type
#   ))
# colnames(sample_agg_df_for_plots)
# 
# sample_agg_df_for_plots = sample_agg_df_for_plots %>%
#   select(GeneID,
#          TranscriptID,
#          start_ID,
#          start_codon_type_new) %>%
#   distinct()
# 
# # filtered_starts = dwnsm_filtered_for_plots1 %>%
# #   select(GeneID, TranscriptID, start_ID)
# 
# dwnsm_filtered_for_plots1_start_type = left_join(x = dwnsm_filtered_for_plots1,
#                                                  y = sample_agg_df_for_plots,
#                                                  by = c("GeneID", "TranscriptID", "start_ID"))
# dwnsm_filtered_for_plots1_start_type = distinct(dwnsm_filtered_for_plots1_start_type)
# 
# filtered_starts = dwnsm_filtered_for_plots1_start_type %>%
#   select(GeneID,
#          TranscriptID,
#          start_ID,
#          start_codon_type_new,
#          log2_WT_initiation,#manual avg + pc
#          log2_KD_initiation) #manual avg + pc
# filtered_starts = distinct(filtered_starts)
# 
# med_plot_sample_agg_df = filtered_starts
# 
# med_df = med_plot_sample_agg_df %>%
#   filter(start_codon_type_new != "CDS_nc") %>%
#   dplyr::select(start_codon_type_new,
#                 log2_WT_initiation,
#                 log2_KD_initiation) %>%
#   group_by(start_codon_type_new) %>%
#   summarise(
#     med_WT = median(log2_WT_initiation, na.rm = TRUE ),
#     med_KD = median(log2_KD_initiation, na.rm = TRUE ),
#     Q1_WT = quantile(log2_WT_initiation, 0.25, na.rm = TRUE),
#     Q3_WT = quantile(log2_WT_initiation, 0.75, na.rm = TRUE),
#     Q1_KD = quantile(log2_KD_initiation, 0.25, na.rm = TRUE),
#     Q3_KD = quantile(log2_KD_initiation, 0.75, na.rm = TRUE))
# 
# 
# library(tidyr)
# 
# med_df_long = med_df %>%
#   pivot_longer(
#     cols = -start_codon_type_new,
#     names_to = c(".value", "condition"),
#     names_sep = "_"
#   )
# 
# med_df_long$start_codon_type_new = toupper(gsub("t", "u", med_df_long$start_codon_type_new ))
# 
# med_df_long = med_df_long %>%
#   distinct() %>%
#   mutate(start_codon_type_new = factor(start_codon_type_new,
#                                        levels = c("CDS",
#                                                   "CUG",
#                                                   "GUG",
#                                                   "AUG",
#                                                   "UUG",
#                                                   "ACG",
#                                                   "AUU",
#                                                   "AUC",
#                                                   "AGG",
#                                                   "AUA",
#                                                   "AAG"))) %>%
#   mutate(condition = factor(condition,
#                               levels = c("WT", "KD")))
# 
# rpf_med_ofAvg_WT_KD = ggplot(data = med_df_long,
#                               mapping = aes(x = start_codon_type_new,
#                                             y = med,
#                                             fill = condition)) +
#   geom_bar(
#     stat = "identity",
#     position = position_dodge(width = 0.6),
#     width = 0.6,
#     linewidth = 1.5 
#   )+
#   geom_errorbar(
#     aes(ymin = Q1,
#         ymax = Q3,
#         group = condition),
#     position = position_dodge(width = 0.6),
#     width = 0.2,
#     # linewidth = 0.8
#   )+
#   scale_fill_manual(values=c("WT" = "darkturquoise",
#                              "KD" = "red"))+
#   labs(title = "Median occupancy in WT and KD for each start",
#        x = "Start codon",
#        y = "Median Occupancy")+
#   theme_bw()+
#   scale_y_continuous(labels = scales::label_number())+
#   theme(
#     plot.title = element_text(size = 50, face = "bold"),
#     axis.text.y = element_text(size = 45),                         
#     axis.text.x = element_text(size = 45, angle = 45, hjust = 1),                 
#     axis.title = element_text(size = 45),                  
#     legend.title = element_text(size = 45),
#     legend.text = element_text(size = 35,)
#   )
# 
# #mut
# jpeg("./median_of_avgs_barGraph_WT_KD_R2.jpeg", width = 2000, height = 1600)
# rpf_med_ofAvg_WT_KD
# dev.off()



