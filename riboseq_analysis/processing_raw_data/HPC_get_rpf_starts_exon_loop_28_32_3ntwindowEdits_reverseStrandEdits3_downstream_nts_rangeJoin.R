#LLY
#HPC 

library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)
library(reshape2)
library(stringr)
library(purrr) #checked
library(data.table) #checked

#see get_read_counts_v2.Rmd for tests and fully commented code

#helper files in directory:
##StSt_and_U9_and_Control_info_with_different_levels_of_cleanness.txt
##all sam files, cleaned OR all RPF_distributions if running after exon intervals
##utr5_start_positions.csv with cds_start_type (after may 11th)
##rna_gene_names.csv
##remove previous RPF reads distribution outputs if running exon intervals


#for HPC run, uncomment from here:
##read in and prep samfile ----

com_args = commandArgs(trailingOnly = TRUE)
# input_sam = read.table(com_args[1],
#                        sep = " ",
#                        header = FALSE,
#                        comment.char = "@",
#                        stringsAsFactors = FALSE)
input_sam = read.csv(com_args[1],
                     sep = "\t",
                     header = FALSE,
                     stringsAsFactors = FALSE)
file_ID = com_args[2]
print("file_ID")
print(file_ID)


##clean/checks for input file
colnames(input_sam) <- c("QNAME", "strand", "chrom", "POS", "MAPQ", "CIGAR", "sequence")

non_unique <- input_sam %>%
  filter(MAPQ != 255)
print("number of non unique reads: ")
print (nrow(non_unique))


input_sam$strand <- ifelse(bitwAnd(input_sam$strand, 16) == 16, "-", "+")
input_sam_strandCheck = input_sam %>%
  filter(strand != "-" ) %>%
  filter(strand != "+")
print("number of strand not assigned to a strand:")
print(nrow(input_sam_strandCheck))
input_sam$chrom <- paste0("chr", input_sam$chrom)

#read length filtering check----

input_sam$read_length <- nchar(input_sam$sequence)
input_sam$read_length <- as.numeric(input_sam$read_length)

print("num reads before read length filtering")
print(nrow(input_sam))

#get the normalization denominator
input_sam_1555 <- input_sam %>%
  filter(read_length <= 55 & read_length >= 15)
total_counts_for_normalization = as.numeric(nrow(input_sam_1555))

#get based on these reads
input_sam <- input_sam_1555 %>%
  filter(read_length <= 40 & read_length >= 15)
num_reads_15_to_40 <- as.numeric(nrow(input_sam))

# write.csv(input_sam,
#           "./input_sam_all.csv",
#           row.names = FALSE)

print("total counts 15 to 55 nts:")
print(total_counts_for_normalization)
print("number of reads from 15 to 40 nts")
print(num_reads_15_to_40)

##sum up cigar strand----
##add M, I, N, X, = (shortened to minxe for me) to the POS to get the minus strand's 5' POS
##make sure this is 1-indexed
##33M9I2345=098X7S9N

##regex: take any entire number that is followed by any one of these characters
##regex: [0-9] means any whole number
##letters like M and I require exact match, but putting them in [ ] means it can match to any one of these

##POS position is in the read. need the 5' pos to also be in the read. 
##AAACTGTAGTTT
##in this read: if pos is at 4 (1-based) and cigar length is 6 , then the 5' end is 4+6 = 10, but -1 since we want it to be inside the read, ie one less than the length of the read
##but it's on teh minus strand, nts increase 5 to 3, so instead of 4+6-1, it's 4-6+1

print("number of rows before splitting by strand")
print(nrow(input_sam))

input_sam_plus = input_sam %>%
  filter(strand == '+')
input_sam_plus$minxe_total = NA
input_sam_plus$five_prime_POS = input_sam_plus$POS

print(colnames(input_sam_plus))

input_sam_minus = input_sam %>%
  filter(strand == '-')
print(colnames(input_sam_minus))

##start edits
##output is list of matrices, second col in each matrix is the length for that letter
##each row is the letter and its length for that read
##each matrix is a read

#get the list of matrices
minxe_matrix_all = stringr::str_match_all(string = input_sam_minus$CIGAR,
                                          pattern = "([0-9]+)([MI=XN])")
#convert to table, each row is a matrix
minxe_matrix_df = data.table(minxe_matrix_all)
colnames(minxe_matrix_df) = "minxe_matrix"

#access each matrix wtih double sq, then get second col
##minxe_matrix_df$minxe_matrix[[31]][,2]

#use rowwise instead of iterating to get the sum
minxe_matrix_df = minxe_matrix_df %>%
  rowwise() %>% #gets each matrix by row
  mutate(minxe_total = sum(as.numeric(minxe_matrix[,2])))

input_sam_minus = cbind(input_sam_minus, minxe_matrix_df)

input_sam_minus$five_prime_POS = (input_sam_minus$POS + input_sam_minus$minxe_total) - 1

print(colnames(input_sam_minus))
input_sam_minus = input_sam_minus[,c(1:8, 10, 11)] #drop the minxe matrix col
print(colnames(input_sam_minus))
print(colnames(input_sam_plus))
input_sam_all = rbind(input_sam_plus, input_sam_minus)
print("number of rows after recombining")
print(nrow(input_sam_all))
print(nrow(input_sam_plus) + nrow(input_sam_minus))

# write.csv(input_sam_all,
#           "./input_sam_all.csv",
#           row.names = FALSE)

#read and prep helper files----
gene_anno = read.csv("StSt_and_U9_and_Control_info_with_different_levels_of_cleanness.txt",
                     sep = "\t",
                     header = TRUE)
gene_anno = gene_anno[,c(1:17)]#drop the Stst and TE info

print(gene_anno$TranscriptID[1])

start_codons = read.csv("utr5_start_positions.csv",
                        sep =",",
                        header = TRUE)
print(start_codons$TranscriptID[1])

gene_anno_starts = inner_join(x = gene_anno,
                              y = start_codons,
                              by = "TranscriptID")
print("num rows gene anno starts")
print(nrow(gene_anno))
print(gene_anno_starts$TranscriptID[1])
print("here")

gene_anno_starts$txStart = as.numeric(gene_anno_starts$txStart)
gene_anno_starts$txEnd = as.numeric(gene_anno_starts$txEnd)




#rpf and distances----
#in exon intervals
# table_title = paste0("RPF_distributions_on_genes_readLength2832_picard",
#                      file_ID,
#                      ".txt")

table_title = paste0("RPF_distribution_mutant_",
                     file_ID,
                     ".txt")

############################################ start edits for range join----
#1. expand gene_anno_starts based on exon ranges

##merge exon start list and exon end list into pairs
##separate_rows, into 2 rows

#make sure strand is the same, then drop one of them
print("number of rows below should be 0")
gene_anno_starts %>% 
  filter(strand.x != strand.y)
print(nrow(gene_anno_starts))
gene_anno_starts = gene_anno_starts %>% 
  dplyr::select(-strand.y)
colnames(gene_anno_starts)[7] = "strand"

#clean trailing commas
gene_anno_starts0 = gene_anno_starts %>% 
  mutate(exonStarts2 = str_replace_all(exonStarts, ",+$", "")) %>% 
  mutate(exonEnds2 = str_replace_all(exonEnds, ",+$", ""))
# 
# write.csv(gene_anno_starts0,
#           "./gene_anno_starts0.csv",
#           row.names = FALSE)

#collapse exon pairs
gene_anno_starts1 = gene_anno_starts0 %>% 
  mutate(
    exon_starts_and_ends = map2_chr(exonStarts, exonEnds, ~ {
      a <- str_split(.x, ",")[[1]]
      b <- str_split(.y, ",")[[1]]
      paste(paste0(a, "-", b), collapse = ",")
    })
  )

# write.csv(gene_anno_starts1,
#           "./gene_anno_starts1.csv",
#           row.names = FALSE)

#expand and get exon ID
gene_anno_starts_exon_expanded = gene_anno_starts1 %>%
  separate_rows(exon_starts_and_ends, sep = ",") %>%
  separate(exon_starts_and_ends, into = c("exon_start_paired", "exon_end_paired"), sep = "-") %>%
  filter(exon_start_paired != "") %>% 
  group_by(GeneID, TranscriptID) %>% 
  mutate(exon_index = row_number()) %>% 
  ungroup()

# write.csv(gene_anno_starts_exon_expanded,
#           "./gene_anno_starts_exon_expanded_1.csv",
#           row.names = FALSE)

gene_anno_starts_exon_expanded = data.table(gene_anno_starts_exon_expanded)
gene_anno_starts_exon_expanded$exon_start_paired = as.numeric(gene_anno_starts_exon_expanded$exon_start_paired)
gene_anno_starts_exon_expanded$exon_end_paired = as.numeric(gene_anno_starts_exon_expanded$exon_end_paired)

# write.csv(gene_anno_starts_exon_expanded,
#           "./gene_anno_starts_exon_expanded_2.csv",
#           row.names = FALSE)

#make reads table:
reads = input_sam_all %>% 
  dplyr::select(chrom,
                five_prime_POS,
                strand) %>% 
  group_by(chrom, five_prime_POS, strand) %>% 
  mutate(count = n()) %>% 
  ungroup %>% 
  distinct() %>% 
  mutate(readID = row_number())
reads = data.table(reads)
reads$five_prime_POS = as.numeric(reads$five_prime_POS)

colnames(gene_anno_starts_exon_expanded)
colnames(reads)

#2. left join expanded anno table: range join
gene_anno_starts_exon_expanded$exon_start_paired_1_indexed = gene_anno_starts_exon_expanded$exon_start_paired +1
gene_anno_starts_exon_expanded$exon_length = (gene_anno_starts_exon_expanded$exon_end_paired - gene_anno_starts_exon_expanded$exon_start_paired_1_indexed)+1

#PLUS STRAND
plus_cumsum = gene_anno_starts_exon_expanded %>%
  filter(strand == "+") %>% 
  group_by(GeneID) %>% #window over each gene
  arrange(exon_index, .by_group = TRUE) %>% #put exons in ascending order
  mutate(prev_exon_dists = lag(cumsum(exon_length), default = 0)) %>%
  ungroup()

minus_cumsum = gene_anno_starts_exon_expanded %>%
  filter(strand == "-") %>% 
  group_by(GeneID) %>% #window over each gene
  arrange(desc(exon_index), .by_group = TRUE) %>% #put exons in ascending order
  mutate(prev_exon_dists = lag(cumsum(exon_length), default = 0)) %>%
  ungroup()

#get reads in each strand
plus_reads = inner_join(x = plus_cumsum,
                        y = reads, 
                        by = join_by(exon_start_paired_1_indexed <= five_prime_POS,
                                     exon_end_paired >= five_prime_POS, 
                                     chrom == chrom, 
                                     strand == strand))

minus_reads = inner_join(x = minus_cumsum,
                         y = reads, 
                         by = join_by(exon_start_paired_1_indexed <= five_prime_POS,
                                      exon_end_paired >= five_prime_POS, 
                                      chrom == chrom, 
                                      strand == strand))


#get dist to 5'
#for plus: 
#dist at 1st exon = dist in index 1, get exon start - position
#for minus:
#dist at 1st exon = dist in last index, get exon end - position
plus_reads_5Prime = plus_reads
setDT(plus_reads_5Prime)
plus_reads_5Prime[, read_distance_to_5Prime := fifelse(
  exon_index == 1,
  (five_prime_POS - exon_start_paired_1_indexed)+1,
  (five_prime_POS - exon_start_paired_1_indexed)+1 + prev_exon_dists
)]

minus_reads_5Prime = minus_reads
setDT(minus_reads_5Prime)
minus_reads_5Prime[, read_distance_to_5Prime := fifelse(
  exon_index == exonCount,#for minus strand, condistion is if read is in last exon
  (exon_end_paired - five_prime_POS)+1,
  (exon_end_paired - five_prime_POS)+1 + prev_exon_dists
)]

#get dist to CDS
all_reads_5Prime = rbind(plus_reads_5Prime,
                         minus_reads_5Prime)

#gives dist from start pos to read, with start pos as 0 (ie 0 indexed relative to start nt)
#add one here to get the CDS start, need to get the dist from CDS start to read
all_reads_5Prime$distance_to_CDSStart = as.numeric(all_reads_5Prime$read_distance_to_5Prime) - (as.numeric(all_reads_5Prime$X5.UTRLength.x) +1)

# #dist to start of stop codon, ie nt just before stop codon is 0
# all_reads_5Prime$distance_to_CDSEnd = all_reads_5Prime$read_distance_to_5Prime - ((all_reads_5Prime$CDSLength-3) + all_reads_5Prime$X5.UTRLength.x)

#get dist to start matrix
#start rel pos adn dist to 5' are all relative to 5'
#can recombine plus and minus strands now
setDT(all_reads_5Prime)

start_cols = colnames(all_reads_5Prime)[24:33]

# write.csv(all_reads_5Prime,
#           "./all_reads_5Prime_1.csv",
#           row.names = FALSE)

# rel_pos_col = start_cols[10]
for(rel_pos_col in start_cols){
  newcol = tolower(substr(rel_pos_col, start = 1, stop = 3))
  #convert the string in start codon cols to list of numeric distances
  all_reads_5Prime[, (rel_pos_col) := lapply(get(rel_pos_col), function(x) {
    if (is.na(x)) return(list(NA_real_))
    if (is.numeric(x) || is.list(x)) return(list(as.numeric(unlist(x))))
    list(as.numeric(unlist(strsplit(x, ","))))
  })]

  #get dist between read and start
  #ie start's 1st nt is 0, and get 0 indexed position of the read
  all_reads_5Prime[, (newcol) := lapply(seq_len(.N), function(i) {
    if (is.null(all_reads_5Prime[[rel_pos_col]][[i]]) || all(is.na(all_reads_5Prime[[rel_pos_col]][[i]][[1]]))) return(list(NA_character_))
    start_distances = all_reads_5Prime$read_distance_to_5Prime[i] - all_reads_5Prime[[rel_pos_col]][[i]][[1]]
    paste(start_distances, collapse = ",")
  })]
}

# write.csv(all_reads_5Prime,
#           "./all_reads_5Prime_2.csv",
#           row.names = FALSE)

# start_dist_col = colnames(all_reads_5Prime)[47:56]
# for(col in start_dist_col){
#   all_reads_5Prime[[col]] = all_reads_5Prime[[col]][[1]]
# }

#shouldnt be a list:
print("shouldnt be a list")
str(all_reads_5Prime$ctg[1])

all_reads_5Prime = data.frame(all_reads_5Prime)
all_reads_5Prime = all_reads_5Prime[,c(1:17, 34:ncol(all_reads_5Prime))]
str(all_reads_5Prime)
all_reads_5Prime = left_join(x = all_reads_5Prime,
                             y = start_codons,
                             by = "TranscriptID")

sapply(all_reads_5Prime, class)

all_reads_5Prime = as.data.frame(
  lapply(all_reads_5Prime, function(col) {
    if (is.list(col)) {
      sapply(col, function(x) paste(x, collapse = ","))  # collapse multi-value cells into a single string
    } else {
      col
    }
  }),
  stringsAsFactors = FALSE
)
sapply(all_reads_5Prime, class)
colnames(all_reads_5Prime)
write.table(x = all_reads_5Prime,
                file = table_title,
                row.names = FALSE,
                col.names = FALSE,
                quote=FALSE,
                sep='\t')

# colnames(all_reads_5Prime) = c("GeneID",
#                                "TranscriptID",
#                                "GeneName",
#                                "GeneDescription",
#                                "name",
#                                "chrom",
#                                "strand.x",
#                                "txStart",
#                                "txEnd",
#                                "cdsStart",
#                                "cdsEnd",
#                                "exonCount",
#                                "exonStarts",
#                                "exonEnds",
#                                "X5.UTRLength.x",
#                                "CDSLength",
#                                "X3.UTRLength",
#                                "exonStarts2",
#                                "exonEnds2",
#                                "exon_start_paired",
#                                "exon_end_paired",
#                                "exon_index",
#                                "exon_start_paired_1_indexed" ,
#                                "exon_length",
#                                "prev_exon_dists",
#                                "five_prime_POS",
#                                "count",
#                                "readID",
#                                "read_distance_to_5Prime",
#                                "distance_to_CDSStart",
#                                "atg",
#                                "ctg",
#                                "gtg",
#                                "ttg",
#                                "aag",
#                                "acg",
#                                "agg",
#                                "ata",
#                                "atc",
#                                "att",
#                                "X5.UTRLength",
#                                "strand.y",
#                                "id",
#                                "seq",
#                                "utr5_seq",
#                                "utr5_mainStart",
#                                "cds_start_type",
#                                "ATG_rel_positions",
#                                "CTG_rel_positions",
#                                "GTG_rel_positions",
#                                "TTG_rel_positions",
#                                "AAG_rel_positions",
#                                "ACG_rel_positions",
#                                "AGG_rel_positions",
#                                "ATA_rel_positions",
#                                "ATC_rel_positions",
#                                "ATT_rel_positions")


############################################ end edits for range join----



##post exon loop run----
##if running after reads_distances was made:
##input 1 is reads distances
##input 2 is file ID
# com_args = commandArgs(trailingOnly = TRUE)
# file_ID = com_args[2]


# reads_distances = read.csv(file = com_args[1],
#                            sep = "\t",
#                            header = FALSE)
# table_title = paste0("title.csv",
#                      file_ID,
#                      ".txt")
# print("File ID:")
# print(file_ID)

#testfile


# all_reads_5Prime = read.csv(file = table_title,
#                            sep = "\t",
#                            header = FALSE)
# colnames(all_reads_5Prime) = c("GeneID",
#                               "TranscriptID",
#                               "utr5_mainStart",
#                               "read_POS",
#                               "read_freq",
#                               "read_distance_to_5Prime",
#                               "distance_to_CDSStart",
#                               "distance_to_CDSEnd",
#                               "atg",
#                               "ctg",
#                               "gtg",
#                               "ttg",
#                               "aag",
#                               "acg",
#                               "agg",
#                               "ata",
#                               "atc",
#                               "att")
# print("colnames(all_reads_5Prime)")
# print(colnames(all_reads_5Prime))




#read and prep helper files----
#if not done before, if if not running from exon interval
# gene_anno = read.csv("StSt_and_U9_and_Control_info_with_different_levels_of_cleanness.txt",
#                      sep = "\t",
#                      header = TRUE)
# print(gene_anno$TranscriptID[1])
# 
# start_codons = read.csv("utr5_start_positions.csv",
#                         sep =",",
#                         header = TRUE)
# print(start_codons$TranscriptID[1])
# 
# gene_anno_starts = inner_join(x = gene_anno,
#                               y = start_codons,
#                               by = "TranscriptID")
# print("num rows gene anno starts")
# print(nrow(gene_anno))
# print(gene_anno_starts$TranscriptID[1])
# print("here")
# 
# gene_anno_starts$txStart = as.numeric(gene_anno_starts$txStart)
# gene_anno_starts$txEnd = as.numeric(gene_anno_starts$txEnd)


###get total counts----
##!!! leave commented if running with sam files as input
##uncomment if running with rpf distributions as input
# total_counts_df = read.csv("total_counts_for_each_samfile.csv",
#                            sep = ",",
#                            header = FALSE)
# colnames(total_counts_df) = c("sam_file_ID", "total_counts_per_file")
# total_counts_file = total_counts_df %>% 
#   filter(sam_file_ID == file_ID)
# 
# total_counts_for_normalization = total_counts_file$total_counts_per_file[1]


#normalize ----
all_reads_5Prime$read_count = round((all_reads_5Prime$count / total_counts_for_normalization * 10^7), 2)

#reads_distances$read_count = round((reads_distances$read_freq / total_counts_for_normalization * 10^7), 2)
print("total counts used for normalization (ie reads before exon interval):")
print(total_counts_for_normalization)

#join to cds start type----
#comment this out if cds type is im reads distances already
#dont need anymore wtih all_reads_5Prime
# print("at join to cds start type")
# start_codons_cds = start_codons %>%
#   dplyr::select(TranscriptID, cds_start_type)
# reads_distances = left_join(reads_distances,
#                             start_codons_cds,
#                             by = "TranscriptID")
# print(colnames(reads_distances))

##plot occupancy around main start----

#testfile:
# colnames(reads_distances) = c("GeneID",
#                               "TranscriptID",
#                               "utr5_mainStart",
#                               "read_POS",
#                               "read_freq",
#                               "read_distance_to_5Prime",
#                               "distance_to_CDSStart",
#                               "distance_to_CDSEnd",
#                               "atg",
#                               "ctg",
#                               "gtg",
#                               "ttg",
#                               "aag",
#                               "acg",
#                               "agg",
#                               "ata",
#                               "atc",
#                               "att")

#CDS start
#main starts have 1 read per row, so no need to separate rows
main_start_reads_1<-all_reads_5Prime[!is.na(all_reads_5Prime$distance_to_CDSStart),]
main_start_reads_1 = main_start_reads_1 %>%
  select(read_count, distance_to_CDSStart, cds_start_type) %>%
  filter(cds_start_type == "ATG")
main_start_reads_1$distance_to_CDSStart = as.numeric(main_start_reads_1$distance_to_CDSStart)
num_cds = nrow(main_start_reads_1)
print("number of CDS starts detected in data:")
print(num_cds)
main_start_reads_cds_start<-tapply(main_start_reads_1$read_count[!is.na(main_start_reads_1$distance_to_CDSStart)], #take all read counts in rows that have a valid dist to CDS
                                   main_start_reads_1$distance_to_CDSStart[!is.na(main_start_reads_1$distance_to_CDSStart)],#apply sum function to read counts with the same distance to CDS start
                                   sum)#function to apply
main_start_reads_cds_start_df = data.frame(Position=as.numeric(names(main_start_reads_cds_start)),
                                           Occupancy=as.numeric(main_start_reads_cds_start))
main_start_reads_cds_start_df$Occupancy = main_start_reads_cds_start_df$Occupancy/num_cds


#these starts have mulitple reads per row, need to separate the rows
#atg
atg_reads_1<-all_reads_5Prime[!is.na(all_reads_5Prime$atg),]
atg_reads_1 = atg_reads_1 %>%
  select(atg, read_count) %>%
  separate_rows(atg, sep = ",")
atg_reads_1$atg = as.numeric(atg_reads_1$atg)
num_atgs = nrow(atg_reads_1)
#creates named vector, with read_count sum at each position as the value, and the read's 1-indexed position to atg as the name
atg_reads<-tapply(atg_reads_1$read_count[!is.na(atg_reads_1$atg)],
                  atg_reads_1$atg[!is.na(atg_reads_1$atg)],
                  sum)
atg_reads_df = data.frame(Position=as.numeric(names(atg_reads)),
                          Occupancy=as.numeric(atg_reads))
atg_reads_df$Occupancy = atg_reads_df$Occupancy/num_atgs

#ctg
ctg_reads_1<-all_reads_5Prime[!is.na(all_reads_5Prime$ctg),]
ctg_reads_1 = ctg_reads_1 %>%
  select(ctg, read_count) %>%
  separate_rows(ctg, sep = ",")
ctg_reads_1$ctg = as.numeric(ctg_reads_1$ctg)
num_ctgs = nrow(ctg_reads_1)
ctg_reads<-tapply(ctg_reads_1$read_count[!is.na(ctg_reads_1$ctg)],
                  ctg_reads_1$ctg[!is.na(ctg_reads_1$ctg)],
                  sum)
ctg_reads_df = data.frame(Position=as.numeric(names(ctg_reads)),
                          Occupancy=as.numeric(ctg_reads))
ctg_reads_df$Occupancy = ctg_reads_df$Occupancy/num_ctgs

#gtg
gtg_reads_1<-all_reads_5Prime[!is.na(all_reads_5Prime$gtg),]
gtg_reads_1 = gtg_reads_1 %>%
  select(gtg, read_count) %>%
  separate_rows(gtg, sep = ",")
gtg_reads_1$gtg = as.numeric(gtg_reads_1$gtg)
num_gtgs = nrow(gtg_reads_1)
gtg_reads<-tapply(gtg_reads_1$read_count[!is.na(gtg_reads_1$gtg)],
                  gtg_reads_1$gtg[!is.na(gtg_reads_1$gtg)],
                  sum)
gtg_reads_df = data.frame(Position=as.numeric(names(gtg_reads)),
                          Occupancy=as.numeric(gtg_reads))
gtg_reads_df$Occupancy = gtg_reads_df$Occupancy/num_gtgs

#ttg
ttg_reads_1<-all_reads_5Prime[!is.na(all_reads_5Prime$ttg),]
ttg_reads_1 = ttg_reads_1 %>%
  select(ttg, read_count) %>%
  separate_rows(ttg, sep = ",")
ttg_reads_1$ttg = as.numeric(ttg_reads_1$ttg)
num_ttgs = nrow(ttg_reads_1)
ttg_reads<-tapply(ttg_reads_1$read_count[!is.na(ttg_reads_1$ttg)],
                  ttg_reads_1$ttg[!is.na(ttg_reads_1$ttg)],
                  sum)
ttg_reads_df = data.frame(Position=as.numeric(names(ttg_reads)),
                          Occupancy=as.numeric(ttg_reads))
ttg_reads_df$Occupancy = ttg_reads_df$Occupancy/num_ttgs

#aag
aag_reads_1<-all_reads_5Prime[!is.na(all_reads_5Prime$aag),]
aag_reads_1 = aag_reads_1 %>%
  select(aag, read_count) %>%
  separate_rows(aag, sep = ",")
aag_reads_1$aag = as.numeric(aag_reads_1$aag)
num_aags = nrow(aag_reads_1)
aag_reads<-tapply(aag_reads_1$read_count[!is.na(aag_reads_1$aag)],
                  aag_reads_1$aag[!is.na(aag_reads_1$aag)],
                  sum)
aag_reads_df = data.frame(Position=as.numeric(names(aag_reads)),
                          Occupancy=as.numeric(aag_reads))
aag_reads_df$Occupancy = aag_reads_df$Occupancy/num_aags

#acg
acg_reads_1<-all_reads_5Prime[!is.na(all_reads_5Prime$acg),]
acg_reads_1 = acg_reads_1 %>%
  select(acg, read_count) %>%
  separate_rows(acg, sep = ",")
acg_reads_1$acg = as.numeric(acg_reads_1$acg)
num_acgs = nrow(acg_reads_1)
acg_reads<-tapply(acg_reads_1$read_count[!is.na(acg_reads_1$acg)],
                  acg_reads_1$acg[!is.na(acg_reads_1$acg)],
                  sum)
acg_reads_df = data.frame(Position=as.numeric(names(acg_reads)),
                          Occupancy=as.numeric(acg_reads))
acg_reads_df$Occupancy = acg_reads_df$Occupancy/num_acgs

#agg
agg_reads_1<-all_reads_5Prime[!is.na(all_reads_5Prime$agg),]
agg_reads_1 = agg_reads_1 %>%
  select(agg, read_count) %>%
  separate_rows(agg, sep = ",")
agg_reads_1$agg = as.numeric(agg_reads_1$agg)
num_aggs = nrow(agg_reads_1)
agg_reads<-tapply(agg_reads_1$read_count[!is.na(agg_reads_1$agg)],
                  agg_reads_1$agg[!is.na(agg_reads_1$agg)],
                  sum)
agg_reads_df = data.frame(Position=as.numeric(names(agg_reads)),
                          Occupancy=as.numeric(agg_reads))
agg_reads_df$Occupancy = agg_reads_df$Occupancy/num_aggs

#ata
ata_reads_1<-all_reads_5Prime[!is.na(all_reads_5Prime$ata),]
ata_reads_1 = ata_reads_1 %>%
  select(ata, read_count) %>%
  separate_rows(ata, sep = ",")
ata_reads_1$ata = as.numeric(ata_reads_1$ata)
num_atas = nrow(ata_reads_1)
ata_reads<-tapply(ata_reads_1$read_count[!is.na(ata_reads_1$ata)],
                  ata_reads_1$ata[!is.na(ata_reads_1$ata)],
                  sum)
ata_reads_df = data.frame(Position=as.numeric(names(ata_reads)),
                          Occupancy=as.numeric(ata_reads))
ata_reads_df$Occupancy = ata_reads_df$Occupancy/num_atas

#atc
atc_reads_1<-all_reads_5Prime[!is.na(all_reads_5Prime$atc),]
atc_reads_1 = atc_reads_1 %>%
  select(atc, read_count) %>%
  separate_rows(atc, sep = ",")
atc_reads_1$atc = as.numeric(atc_reads_1$atc)
num_atcs = nrow(atc_reads_1)
atc_reads<-tapply(atc_reads_1$read_count[!is.na(atc_reads_1$atc)],
                  atc_reads_1$atc[!is.na(atc_reads_1$atc)],
                  sum)
atc_reads_df = data.frame(Position=as.numeric(names(atc_reads)),
                          Occupancy=as.numeric(atc_reads))
atc_reads_df$Occupancy = atc_reads_df$Occupancy/num_atcs

#att
att_reads_1<-all_reads_5Prime[!is.na(all_reads_5Prime$att),]
att_reads_1 = att_reads_1 %>%
  select(att, read_count) %>%
  separate_rows(att, sep = ",")
att_reads_1$att = as.numeric(att_reads_1$att)
num_atts = nrow(att_reads_1)
att_reads<-tapply(att_reads_1$read_count[!is.na(att_reads_1$att)],
                  att_reads_1$att[!is.na(att_reads_1$att)],
                  sum)
att_reads_df = data.frame(Position=as.numeric(names(att_reads)),
                          Occupancy=as.numeric(att_reads))
att_reads_df$Occupancy = att_reads_df$Occupancy/num_atts

##check this should be the same as above
# foo1 = att_reads_1 %>%
#   group_by(att) %>%
#   summarise(total_per_dist = sum(read_count)) %>%
#   ungroup()
# foo1 = distinct(foo1)
# foo1$avg_per_dist = foo1$total_per_dist / num_atts

#plots----

df_names<-c("main_start_reads_cds_start_df",
            "atg_reads_df",
            "ctg_reads_df",
            "gtg_reads_df",
            "ttg_reads_df",
            "aag_reads_df",
            "acg_reads_df",
            "agg_reads_df",
            "ata_reads_df",
            "atc_reads_df",
            "att_reads_df")

#get() gets value of object from string name
plot_list = list()
# max_df = data.frame(matrix(ncol = 3,
#                            nrow = 11))
names(df1)
for (i in 1:length(df_names)){
  print(df_names[i])
  df1 = get(df_names[i])
  max_occ = max(df1[df1$Position>=-50 & df1$Position<=50,2])
  #pos_12 = round(df1$Occupancy[df1$Position==-12], 3)+0.01
  pos_12 = round((max_occ+0.01),1)
  occ_12 = round(df1$Occupancy[df1$Position==-12], 3)
  
  plot_list[[i]] = ggplot(data = df1[df1$Position>=-50 & df1$Position<=50,],
                mapping = aes(x = Position,
                              y = Occupancy)) +
    geom_segment(aes(x=Position,
                     y=0,
                     xend=Position,
                     yend=Occupancy))+
    scale_y_continuous(limits=c(0, max_occ))+
    labs(title=paste(df_names[i]), size=2.5)+
    theme_bw()+
    theme(plot.margin = margin(5, 5, 5, 5))
    #geom_text(x = -12, y = pos_12, label = occ_12)+


  # pos_max_peak = df1 %>%
  #   filter(Position >= -25 & Position <= 0) %>%
  #   filter(Occupancy == max(Occupancy))
  # row_max = cbind(pos_max_peak, df_names[i])
  # max_df[i,] = row_max
}
# max_df_name = paste0("max_df_",
#                      file_ID,
#                      ".csv")
# write.csv(x = max_df,
#           file = max_df_name,
#           row.names = FALSE)
all_plots = wrap_plots(plot_list, ncol = 2, nrow = 6)

pdf_name = paste0("rpf_on_uORFs_normalized_total_counts_readLength2832",
                  file_ID,
                  ".pdf")
pdf(file = pdf_name, width=8, height=8)
print(all_plots)
dev.off()


#dont need to include this in main HPC run:
#determine max peak----
#DO AFTER READS DISTANCES IS DONE
#run locally on all files after plots and df max were made, see get_read_counts_v4.Rmd
#if running after reads_distances was made:

#input 1 is reads distances
#input 2 is file ID
#make sure read in and prep helper files is uncommented

# com_args = commandArgs(trailingOnly = TRUE)
# file_ID = com_args[2]
# 
# reads_distances = read.csv(file = com_args[1],
#                            sep = "\t",
#                            header = FALSE)
# colnames(reads_distances) = c("GeneID",
#                               "TranscriptID",
#                               "utr5_mainStart",
#                               "read_POS",
#                               "read_freq",
#                               #"cds_start_type",
#                               "read_distance_to_5Prime",
#                               "distance_to_CDSStart",
#                               "distance_to_CDSEnd",
#                               "atg",
#                               "ctg",
#                               "gtg",
#                               "ttg",
#                               "aag",
#                               "acg",
#                               "agg",
#                               "ata",
#                               "atc",
#                               "att")
# print("colnames(reads_distances)")
# print(colnames(reads_distances))
# 
# #normalize if running from 3nt start
# read_total = sum(reads_distances$read_freq)
# print("total counts")
# print(read_total)
# reads_distances$read_count = round((reads_distances$read_freq / read_total * 10^7), 2)


#uncomment below for main HPC run:
#get cds start site if running from 3nt start
#note theres another join to start_codons above, comment this one out if using that
#otherwise the columns get called cds_start_type.x adn .y and the filter wont work
# start_codons_cds = start_codons %>%
#   dplyr::select(TranscriptID, cds_start_type)
# reads_distances = left_join(reads_distances,
#                             start_codons_cds,
#                             by = "TranscriptID")

# filter for positions----

all_reads_5Prime_non_AUG_CDS = all_reads_5Prime %>% 
  filter(cds_start_type != "ATG")
non_aug_genes = unique(all_reads_5Prime_non_AUG_CDS$TranscriptID)
print("non ATG CDS start genes")
print(non_aug_genes)

#positions = c(-11, -12, -13) #old
positions = c(-12, -13) #new, also with this change, will subtract 2x background, not just background
upstream_avg = c(-15:-20)
downstream = c(-11:18)
# colnames(reads_distances)[index] is the column with distances between 5' read
# end and the start codon of interest
# get_starts_window = function(reads_distances, index){ #index is the column number
# index = 36
get_starts_window = function(all_reads_5Prime, index){
  df_rpf = all_reads_5Prime %>%
    filter(!(is.na(get(colnames(all_reads_5Prime)[index])))) %>% #get the start codon column
    mutate(pos_ID = row_number()) %>% #each pos_ID is a unique position, each row in reads dist is a position
    dplyr::select(GeneID, colnames(all_reads_5Prime)[index], read_count, pos_ID, five_prime_POS) %>%
    separate_rows(colnames(all_reads_5Prime)[index], sep = ",") %>% #separate the position's distances to different starts
    group_by(GeneID, pos_ID) %>%
    #mutate(start_ID = row_number()) %>% #all distances within this group are assigned different
    mutate(
      start_ID = paste0(colnames(all_reads_5Prime)[index], "_", row_number() ),#within each gene, ecah start has a unique id with the start type and index
      start_index = row_number() ) %>%# second gives the xth position that that start ID is, is it the 2nd ATG in all the ATGs for that gene
    ungroup()
  
  #note df_rpf is not aggregated across starts, so GeneID, start_ID is not a unique combo key

  df_rpf_starts = df_rpf %>%
    filter(get(colnames(all_reads_5Prime)[index]) %in% positions) %>% #get only those reads at the P site
    group_by(GeneID, start_ID) %>% #group by gene and the start on the gene
    mutate(read_count_start = round(mean(as.numeric(read_count)),2)) #avg counts at same p site for same gene and start, deletemechange
  
  df_rpf_starts_dis = df_rpf_starts %>%
    dplyr::select(GeneID, start_ID, read_count_start) %>%
    distinct()
  
  #aggregate over each unique start_ID on a gene
  #therefore each GeneID, start_ID combo should only appear once in a row
  foo = df_rpf_starts_dis %>%
    ungroup() %>% 
    dplyr::summarise(n = dplyr::n(), .by = c(GeneID, start_ID)) %>%
    dplyr::filter(n > 1L)
  print("duplicate GeneID and start_ID rows in df_rpf_starts_dis")
  print(nrow(foo))

  df_rpf_background = df_rpf %>%
    filter(get(colnames(all_reads_5Prime)[index]) %in% upstream_avg) %>% #get only those reads upstream of -12
    group_by(GeneID, start_ID) %>% #group by gene and the start on the gene, made from the same table, P site and background have same start ID's
    ##mutate(read_count_background = round((sum(as.numeric(read_count))/6 ),2)) #deletemechange, rounding less conservative
    mutate(read_count_background = round(mean(as.numeric(read_count)), 2)) #more conservative
  
  df_rpf_background_dis = df_rpf_background %>%
    dplyr::select(GeneID, start_ID, read_count_background) %>%
    distinct()
  
  foo1 = df_rpf_background_dis %>%
    ungroup() %>% 
    dplyr::summarise(n = dplyr::n(), .by = c(GeneID, start_ID)) %>%
    dplyr::filter(n > 1L)  
  print(index)
  print("duplicate GeneID and start_ID rows in df_rpf_background_dis")
  print(nrow(foo1))
  
  #start edits
  #don't want to keep track of dist between background adn start codon, remove this col
  df_rpf_background_dis_to_join = df_rpf_background_dis %>% 
    dplyr::select(GeneID, start_ID, read_count_background) %>% 
    distinct()
  
  curr_col = colnames(all_reads_5Prime)[index]
  df_rpf[[curr_col]] = as.numeric(df_rpf[[curr_col]])
  
  df_rpf_downstream = df_rpf %>% 
    filter(get(colnames(all_reads_5Prime)[index]) %in% downstream) %>% #filter for those whose dist to start is in the downstream positions
    group_by(GeneID, start_ID) %>% #group by start id
    dplyr::select(GeneID, start_ID, read_count, colnames(all_reads_5Prime)[index])
  
  df_rpf_downstream_dis = distinct(df_rpf_downstream)
  
  #only want those with downstream values, so left join
  #not a filter, this is just where we get the downstream values
  df_rpf_downstream_join = left_join(x = df_rpf_downstream_dis,
                                     y = df_rpf_background_dis_to_join,
                                     by = c("GeneID", "start_ID"))
  
  df_rpf_downstream_join_dis = distinct(df_rpf_downstream_join)
  
  #if bkground and position read count are NA, then NA
  #if read count is NA, then it's basically 0, and we take the negative bakcground count (will get zero-ed out anyway)
  #if the baciground is NA, then take is as 0 and the correction is subtracting 0, so just the read count. 
  #else subtract the two
  df_rpf_downstream_corr = df_rpf_downstream_join %>%
    mutate(downstream_corr = case_when( is.na(read_count) & is.na(read_count_background) ~ NA_real_, 
                                        is.na(read_count) ~ -read_count_background,
                                        is.na(read_count_background) ~ read_count,
                                        TRUE ~ read_count - read_count_background))
  
  #check added
  foo2 = df_rpf_downstream_corr %>%
    ungroup() %>% 
    dplyr::summarise(n = dplyr::n(), .by = c(GeneID, start_ID, colnames(all_reads_5Prime)[index])) %>%
    dplyr::filter(n > 1L)
  print("duplicate GeneID and start_ID rows in df_rpf_downstream_corr")
  print(nrow(foo2))
  
  #note: if there were no reads at all at a specific position, then the column for that downstrem position
  #wouldn't get made. didnt bother to join to a complete list of -11 to +18 with this rationale
  #since it would be likely that there are reads in the data at eaach.
  #if not will add in a column of all NAs for 1 sample
  all_cols = c("GeneID",
               "start_ID", 
               paste0("downstream_negative_", c(-11:-1)),
               paste0("downstream_", c(0:18)))
  all_cols = gsub("-", "", all_cols)
  print(index)
  if(nrow(df_rpf_downstream_corr) == 0){
   df_rpf_downstream_corr_wide = data.frame(matrix(ncol = 32, 
                                                   nrow = 0) )
   colnames(df_rpf_downstream_corr_wide) = all_cols
  } 
  if(nrow(df_rpf_downstream_corr) > 0){
    df_rpf_downstream_corr_wide = df_rpf_downstream_corr %>%
      dplyr::select(GeneID, start_ID, colnames(all_reads_5Prime)[index], downstream_corr) %>% 
      group_by(GeneID, start_ID) %>% 
      arrange(.by_group = TRUE, .data[[curr_col]]) %>% 
      pivot_wider(names_from = colnames(all_reads_5Prime)[index],
                  values_from = downstream_corr)
    colnames(df_rpf_downstream_corr_wide)[c(3:ncol(df_rpf_downstream_corr_wide))] = paste0("downstream_", colnames(df_rpf_downstream_corr_wide)[c(3:ncol(df_rpf_downstream_corr_wide))])
    names(df_rpf_downstream_corr_wide) = gsub("-", "negative_", names(df_rpf_downstream_corr_wide))
    
    #need to have all the same cols to rbind later
    missing_downstream_cols = setdiff(all_cols, colnames(df_rpf_downstream_corr_wide))
    str(missing_downstream_cols)
    
    if(length(missing_downstream_cols)>0){
      df_rpf_downstream_corr_wide[missing_downstream_cols] = NA #add in missing cols
    }
    df_rpf_downstream_corr_wide = df_rpf_downstream_corr_wide[all_cols]
  }
  return(list(df_rpf_starts_dis, 
              df_rpf_background_dis,
              df_rpf_downstream_corr_wide))
}
all_cols = c("GeneID",
             "start_ID", 
             paste0("downstream_negative_", c(-11:-1)),
             paste0("downstream_", c(0:18)))
all_cols = gsub("-", "", all_cols)
# col_indexes = c(7, 9:18)#cds start and each start codon, change if didnt from 3nt
col_indexes = c(30:40)
df_list = list()
avgs_list = list()
corrected_list = list()
downstream_df = data.frame(matrix(ncol = 32))
colnames(downstream_df) = all_cols
#rows = c()
#rows_corr = c()
# corrected_reads = data.frame(matrix())
x = 1 #not a test line, gives index for corrected list (ie 1 to 11), diff num from column indexes

# i = 40

  for (i in col_indexes){
    #run this function for each column, ie each start
    #first get corrected p site read
    tmp = get_starts_window(all_reads_5Prime = all_reads_5Prime, index = i)
    peaks_df =  data.frame(tmp[1])
    bkground_df = data.frame(tmp[2])
    corrected_reads = full_join(x = peaks_df,
                              y = bkground_df,
                              by = c("GeneID", "start_ID"))
    corrected_reads = distinct(corrected_reads)
    corrected_reads[is.na(corrected_reads)] = 0 #if there were no reads at either P site or background, replace it with 0
    corrected_reads$corrected = round((as.numeric(corrected_reads$read_count_start) - (as.numeric(corrected_reads$read_count_background))), 2)#deletemechange
    #get corrected values for each column, make list of columns
    corrected_list[[x]] = corrected_reads
    colnames(corrected_list[[x]]) = c("GeneID",
                                      "start_ID",
                                      paste0("read_count_start_",colnames(all_reads_5Prime)[i]),
                                      paste0("read_count_background_",colnames(all_reads_5Prime)[i]),
                                      paste0("corrected_",colnames(all_reads_5Prime)[i]))
    #rows = append(nrow(peaks_df), rows)
    #rows_corr = append(nrow(corrected_list[[x]]), rows_corr)
    #get downstream reads
    downstream_df_tmp = data.frame(tmp[3])
    sapply(downstream_df_tmp, is.list) 
    downstream_df_tmp[] = lapply(downstream_df_tmp, function(x) {#list fix
      if (is.list(x)) {
        sapply(x, function(y) paste(y, collapse = ","))
        } 
      else x
    })
    
    names(downstream_df_tmp) = gsub("\\.", "negative_", names(downstream_df_tmp))
    downstream_df = rbind(downstream_df, 
                          downstream_df_tmp)
    downstream_df = data.frame(downstream_df)
    x = x+1
  }
starts = colnames(all_reads_5Prime)[col_indexes] #list of start codons

# max_nrow = max(rows)
# max_nrow_corr = max(rows_corr)
# reads = data.frame(matrix(ncol = 11,
#                           nrow = max_nrow))
# background_corrected_reads = data.frame(matrix(ncol = 11,
#                                                nrow = max_nrow_corr))


#join the first two dfs in the corrected reads list of dfs
join_corrected_reads = full_join(x = corrected_list[[1]],
                                 y = corrected_list[[2]],
                                 by = c("GeneID", "start_ID"))

#join the rest to this joined df
for (i in 3:11){
  join_corrected_reads = full_join(x = join_corrected_reads,
                                   y = corrected_list[[i]],
                                   by = c("GeneID", "start_ID"))
}

join_corrected_reads_anno = left_join(x = join_corrected_reads,
                                      y = gene_anno_starts,
                                      by = c("GeneID"))

print("after join corrected reads")

#1 row per start codon type and index
#if cds start type col is ATG, then take the value of the CDStart adn corrected CDS start
#if join corrected reads at this row is a cds start then it will take a numeric value
#if its on an atg gene but not on a cds start in that row, then its cds start read count will be NA (ie CDStart adn corrected CDS start are NA)

#get AUG CDS starts
# join_corrected_reads_anno = join_corrected_reads_anno %>%
#   mutate(cds_atg_start = case_when(
#     cds_start_type == "ATG" ~ read_count_start_distance_to_CDSStart,
#     TRUE ~ NA_real_))
# join_corrected_reads_anno = join_corrected_reads_anno %>%
#   mutate(corrected_cds_atg_start = case_when(
#     cds_start_type == "ATG" ~ corrected_distance_to_CDSStart,
#     TRUE ~ NA_real_))

# #get non aug cds starts
# join_corrected_reads_anno = join_corrected_reads_anno %>%
#   mutate(NON_ATG_cds_start = case_when(
#     cds_start_type != "ATG" ~ read_count_start_distance_to_CDSStart,
#     TRUE ~ NA_real_))
# join_corrected_reads_anno = join_corrected_reads_anno %>%
#   mutate(corrected_NON_ATG_cds_start = case_when(
#     cds_start_type != "ATG" ~ corrected_distance_to_CDSStart,
#     TRUE ~ NA_real_))

write.table(x = join_corrected_reads_anno,
            file = paste0("join_corrected_reads_",
                   file_ID,
                   ".csv"),
            row.names = FALSE,
            sep = ",")

write.table(x = downstream_df,
            file = paste0("downstream_reads_",
                          file_ID,
                          ".csv"),
            row.names = FALSE,
            sep = ",")


print("warnings printed below")
warnings()




