#LLY
#get reads for sam file

if (!requireNamespace("dplyr", quietly = TRUE)) {
  install.packages("dplyr", repos = "https://cloud.r-project.org")
}

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2", repos = "https://cloud.r-project.org")
}


library(dplyr)
library(ggplot2)

#plot read length distribution from cleaned sam file
#arg1 should be the sam file
#arg 2 is a string, file ID


print("start")
com_args = commandArgs(trailingOnly = TRUE)
print(com_args)
input_sam = read.table(com_args[1],
                       sep = "\t",
                       header = FALSE,
                       comment.char = "@",
                       stringsAsFactors = FALSE)
colnames(input_sam) = c("QNAME", "strand", "chrom", "POS", "MAPQ", "CIGAR", "sequence")

print("here1")

#input_sam = input_sam %>% 
#  filter(MAPQ == 255)

input_sam$read_length = nchar(input_sam$sequence)

print("here2")


#read length distribution plots:----
# input_sam = data.frame(input_sam[,8])
# 
# print("here3")
# colnames(input_sam) = "read_length"
# 
# title = paste0("read_length_distribution_",
#                com_args[2],
#                ".pdf")
# 
# print("here4")

# pdf(title)
# ggplot(data = input_sam,
#        mapping = aes(x = read_length))+
#   geom_histogram(binwidth = 1) +
#   theme_bw() +
#   labs(title = "Read Length Distribution",
#        x = "Read Length",
#        y = "Frequency")+
#   scale_x_continuous(breaks = seq(0, 150, by = 5))
# dev.off()
# 
# print("here5")

#read length distribution table:----
title1 = paste0("table_read_length_distribution_",
                com_args[2],
                ".csv")

input_sam_lengths = input_sam %>% 
  select(read_length) %>% 
  group_by(read_length) %>% 
  mutate(count = n())

write.csv(input_sam_lengths,
          title1,
          row.names = FALSE)  

