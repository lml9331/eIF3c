#!/usr/bin/env Rscript
# ==============================================================================
#  coverage_plot.R
#
#  Automated wrapper around the original coverage + 5'-end interactome script.
#  All original logic is preserved exactly as written; only the hard-coded
#  paths and sample names are replaced by command-line arguments.
#
#  USAGE
#  -----
#  Rscript coverage_plot.R \
#    --gtf      /path/to/annotation.gtf \
#    --bamdir   /path/to/transcriptome_bam_folder \
#    --tx       ENST00000341255 \
#    --gene_name "FP coverage - RTL6" \
#    --samples  "FP_WT_1.sorted=eIF3C_WT_1,FP_WT_2.sorted=eIF3C_WT_2,FP_WT_3.sorted=eIF3C_WT_3,FP_5G8_1.sorted=eIF3C_5G8_1,FP_5G8_2.sorted=eIF3C_5G8_2,FP_5G8_3.sorted=eIF3C_5G8_3" \
#    --cond1    "eIF3C_WT" \
#    --cond2    "eIF3C_5G8" \
#    --out      /path/to/output_dir
#
#  REQUIRED ARGUMENTS
#  ------------------
#  --gtf        Path to Ensembl GTF file
#  --bamdir     Folder containing transcriptome-aligned *.bam + *.bam.bai files
#  --tx         Transcript ID to plot (e.g. ENST00000341255)
#  --gene_name  Title label for the plot (e.g. "FP coverage - RTL6")
#  --samples    Comma-separated list of  filename_stem=sample_label  pairs.
#               The filename stem is the BAM filename without .bam (and without
#               the directory path). The order here is the order riboWaltz reads
#               the BAMs (alphabetical within the folder), so make sure the
#               stems match alphabetical order or riboWaltz will mislabel samples.
#               Example:
#                 "FP_WT_1.sorted=eIF3C_WT_1,FP_WT_2.sorted=eIF3C_WT_2, ..."
#  --cond1      Label prefix for the first condition  (e.g. eIF3C_WT)
#               Used to identify which sample columns belong to condition 1.
#  --cond2      Label prefix for the second condition (e.g. eIF3C_5G8)
#
#  OPTIONAL ARGUMENTS
#  ------------------
#  --out        Output directory (default: current working directory)
#  --gene_ids   Path to a CSV file with a column named "gene_id" used to
#               pre-filter the annotation table (the original gene_list.csv).
#               If omitted, all transcripts in the GTF are used.
#
#  OUTPUTS
#  -------
#  <out>/<tx>_coverage_5prime.pdf   — static ggplot PDF
#  <out>/<tx>_coverage_5prime.html  — interactive plotly HTML
# ==============================================================================


# ── 0. Parse command-line arguments ───────────────────────────────────────────

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(args, flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0L) return(default)
  args[idx + 1L]
}

gtf_file    <- get_arg(args, "--gtf")
bam_folder  <- get_arg(args, "--bamdir")
transcript_id <- get_arg(args, "--tx")
gene_name   <- get_arg(args, "--gene_name")
samples_str <- get_arg(args, "--samples")
cond1_label <- get_arg(args, "--cond1")
cond2_label <- get_arg(args, "--cond2")
out_dir     <- get_arg(args, "--out", default = ".")
gene_ids_csv <- get_arg(args, "--gene_ids", default = NULL)

# Validate required arguments
for (flag in c("--gtf", "--bamdir", "--tx", "--gene_name",
               "--samples", "--cond1", "--cond2")) {
  val <- get_arg(args, flag)
  if (is.null(val))
    stop("Missing required argument: ", flag,
         "\nRun:  Rscript coverage_plot.R --help  for usage.")
}

if (!file.exists(gtf_file))   stop("GTF file not found: ", gtf_file)
if (!dir.exists(bam_folder))  stop("BAM directory not found: ", bam_folder)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Parse --samples  "stem1=label1,stem2=label2,..."  into the named vector
# that riboWaltz expects:  names = stems (BAM filename without .bam),
#                           values = sample labels
pairs <- strsplit(samples_str, ",")[[1L]]
stems  <- trimws(sub("=.*", "", pairs))
labels <- trimws(sub(".*=", "", pairs))
name_of_bams        <- labels          # values  = desired sample names
names(name_of_bams) <- stems           # names   = BAM file stems

# Identify which sample labels belong to each condition
cond1_samples <- labels[startsWith(labels, cond1_label)]
cond2_samples <- labels[startsWith(labels, cond2_label)]

if (length(cond1_samples) == 0L)
  stop("No sample labels start with cond1 prefix '", cond1_label, "'")
if (length(cond2_samples) == 0L)
  stop("No sample labels start with cond2 prefix '", cond2_label, "'")

cat("──────────────────────────────────────────────\n")
cat(" GTF       :", gtf_file, "\n")
cat(" BAM dir   :", bam_folder, "\n")
cat(" Transcript:", transcript_id, "\n")
cat(" Gene name :", gene_name, "\n")
cat(" Condition1:", cond1_label, " →", paste(cond1_samples, collapse=", "), "\n")
cat(" Condition2:", cond2_label, " →", paste(cond2_samples, collapse=", "), "\n")
cat(" Output    :", out_dir, "\n")
cat("──────────────────────────────────────────────\n\n")


# ── Load packages (exactly as original) ───────────────────────────────────────

suppressPackageStartupMessages({
  library(riboWaltz)
  library(dplyr)
  library(reshape2)
  library(ggplot2)
  library(plotly)
  library(rtracklayer)
  library(GenomicRanges)
})


# ── Import and extract GTF information (original code, path now from arg) ─────

gtf_gr <- import(gtf_file)
gtf_df <- as.data.frame(gtf_gr)
genes  <- unique(gtf_df[ , c("gene_id", "gene_name", "transcript_id")])

# Apply optional gene_id filter (equivalent to the original gene_list.csv)
if (!is.null(gene_ids_csv)) {
  if (!file.exists(gene_ids_csv))
    stop("gene_ids CSV not found: ", gene_ids_csv)
  gene_list <- read.csv(gene_ids_csv, sep = ",")
  genes_1   <- genes[genes$gene_id %in% gene_list$gene_id, ]
} else {
  genes_1 <- genes
}
genes_1 <- na.omit(genes_1)


# ── Create annotation from GTF (original code) ────────────────────────────────

annotation_dt <- create_annotation(gtfpath = gtf_file,
                                   dataSource = NA,
                                   organism = "Homo sapiens")

# Extract annotation for the gene list
annotation_dt <- annotation_dt[annotation_dt$transcript %in% genes_1$transcript_id, ]


# ── Load BAM files with riboWaltz (original code, paths/names from args) ──────

reads_list <- bamtolist(bamfolder    = bam_folder,
                        name_samples = name_of_bams,
                        annotation   = annotation_dt)


# ── Assign R1…R6 (or however many samples) exactly as original ────────────────
# The original script used R1–R6 explicitly; we generalise to n samples
# while keeping identical variable names for the rest of the original code.

n_samples <- length(reads_list)
for (i in seq_len(n_samples)) {
  assign(paste0("R", i), reads_list[[i]])
}


# ── Build binned transcript intervals (original code verbatim) ────────────────

l_transcripts <- as.character(annotation_dt[, transcript])
bin  <- 1
binn <- annotation_dt[as.character(transcript) %in% l_transcripts
][order(transcript)
][, start := l_tr %% bin
][, l_tr := l_tr - (l_tr %% bin)
][, transcript := factor(transcript, levels = transcript)
][, len := l_tr - (l_tr %% bin)
][, list(start = seq(from = start,
                     to   = start + len - bin,
                     by   = bin),
         end   = seq(from = start,
                     to   = start + len - bin,
                     by   = bin) + bin),
  by = transcript]

gr_interval <- GRanges(seqnames = binn$transcript,
                       IRanges::IRanges(binn$start + 1, width = bin),
                       strand = "+")


# ── Build GRanges per sample and compute coverage (original code) ─────────────

for (i in seq_len(n_samples)) {
  dt_i <- get(paste0("R", i))
  dt_i <- dt_i[as.character(transcript) %in% levels(binn$transcript)]
  assign(paste0("dt_", i), dt_i)
  assign(paste0("gr_", i),
         GRanges(seqnames = dt_i$transcript,
                 IRanges::IRanges(dt_i$end5, dt_i$end3),
                 strand = "+"))
}

# Build coverage data.table — start with binn, chain countOverlaps for each sample
coverage <- binn
for (i in seq_len(n_samples)) {
  sn <- labels[i]
  coverage[, (sn) := countOverlaps(gr_interval,
                                   get(paste0("gr_", i)),
                                   minoverlap = 1)]
}


# ── Transcript-specific section (original code, transcript_id from arg) ───────

# Load selected transcript annotation info
transcript <- annotation_dt[annotation_dt$transcript == transcript_id, ]
if (nrow(transcript) == 0L)
  stop("Transcript '", transcript_id, "' not found in the annotation table.")

# Collect the start and stop codon positions of the selected transcript
point1 <- transcript$l_utr5 + 1
point2 <- transcript$l_utr5 + transcript$l_cds + 1

# Filter 5'-end read data for the selected transcript
end5 <- lapply(reads_list, subset, transcript == transcript_id)

C0   <- data.frame(position = c(1:transcript$l_tr))

# Build per-sample 5'-end count tables with the sample label as column name
end5_list <- list(C0)
for (i in seq_len(n_samples)) {
  sn  <- labels[i]
  Ci  <- end5[[i]]
  Ci  <- Ci[, c(2)]
  Ci  <- as.data.frame(table(Ci$end5))
  colnames(Ci)[1:2] <- c("position", sn)
  end5_list[[i + 1L]] <- Ci
}

end5_reads <- Reduce(function(x, y) merge(x, y, all = TRUE), end5_list)
end5_reads[is.na(end5_reads)] <- 0

# Normalise each sample column to its own total (original transform logic)
for (sn in labels) {
  col_total <- sum(end5_reads[[sn]], na.rm = TRUE)
  end5_reads[[sn]] <- end5_reads[[sn]] / col_total
}

# Compute per-condition mean and SD for 5'-end reads
cond1_idx <- which(labels %in% cond1_samples)   # column positions in end5_reads
cond2_idx <- which(labels %in% cond2_samples)   # (offset +1 for the position col)
cond1_cols <- cond1_idx + 1L                    # +1 because col 1 is "position"
cond2_cols <- cond2_idx + 1L

end5_reads[[paste0("mean_", cond1_label)]] <-
  apply(end5_reads[, cond1_cols, drop = FALSE], 1, FUN = mean, na.rm = TRUE)
end5_reads[[paste0("sd_",   cond1_label)]] <-
  apply(end5_reads[, cond1_cols, drop = FALSE], 1, FUN = sd,   na.rm = TRUE)
end5_reads[[paste0("mean_", cond2_label)]] <-
  apply(end5_reads[, cond2_cols, drop = FALSE], 1, FUN = mean, na.rm = TRUE)
end5_reads[[paste0("sd_",   cond2_label)]] <-
  apply(end5_reads[, cond2_cols, drop = FALSE], 1, FUN = sd,   na.rm = TRUE)

# Extract mean and SD columns
mean_cols_end5 <- c("position",
                    paste0("mean_", cond1_label),
                    paste0("mean_", cond2_label))
sd_cols_end5   <- c("position",
                    paste0("sd_", cond1_label),
                    paste0("sd_", cond2_label))

end5_mean <- end5_reads[, mean_cols_end5]
end5_sd   <- end5_reads[, sd_cols_end5]

# Process selected transcript 5'-end data (original melt logic)
end5_melt_mean   <- melt(end5_mean, id = "position")
end5_melt_sd     <- melt(end5_sd,   id = "position")
end5_melt_mRNA   <- cbind(end5_melt_mean, sd = end5_melt_sd$value)
colnames(end5_melt_mRNA)[1:4] <- c("position", "condition", "end5", "end5sd")

# Replace mean_<cond> labels with clean condition names (original replace logic)
end5_melt_mRNA$condition <- as.character(end5_melt_mRNA$condition)
end5_melt_mRNA$condition <- replace(end5_melt_mRNA$condition,
                                    end5_melt_mRNA$condition == paste0("mean_", cond1_label),
                                    cond1_label)
end5_melt_mRNA$condition <- replace(end5_melt_mRNA$condition,
                                    end5_melt_mRNA$condition == paste0("mean_", cond2_label),
                                    cond2_label)


# ── Filter and process coverage for the selected transcript (original code) ────

coverage_1 <- coverage[coverage$transcript == transcript_id, ]

# Normalise each sample column to its own total
for (sn in labels) {
  col_total <- sum(coverage_1[[sn]], na.rm = TRUE)
  coverage_1[[sn]] <- coverage_1[[sn]] / col_total
}

# Compute per-condition mean and SD for coverage
coverage_1[[paste0("mean_", cond1_label)]] <-
  apply(coverage_1[, ..cond1_samples, drop = FALSE], 1, mean, na.rm = TRUE)
coverage_1[[paste0("sd_",   cond1_label)]] <-
  apply(coverage_1[, ..cond1_samples, drop = FALSE], 1, FUN = sd,   na.rm = TRUE)
coverage_1[[paste0("mean_", cond2_label)]] <-
  apply(coverage_1[, ..cond2_samples, drop = FALSE], 1, FUN = mean, na.rm = TRUE)
coverage_1[[paste0("sd_",   cond2_label)]] <-
  apply(coverage_1[, ..cond2_samples, drop = FALSE], 1, FUN = sd,   na.rm = TRUE)

mean_cols_cov <- c("end",
                   paste0("mean_", cond1_label),
                   paste0("mean_", cond2_label))
sd_cols_cov   <- c("end",
                   paste0("sd_", cond1_label),
                   paste0("sd_", cond2_label))

coverage_1_mean <- coverage_1[, ..mean_cols_cov]
coverage_1_sd   <- coverage_1[, ..sd_cols_cov]

# Process selected transcript coverage data (original melt logic)
coverage_melt_mean  <- melt(coverage_1_mean, id = "end")
coverage_melt_sd    <- melt(coverage_1_sd,   id = "end")
coverage_melt_mRNA  <- cbind(coverage_melt_mean, sd = coverage_melt_sd$value)
colnames(coverage_melt_mRNA)[1:4] <- c("position", "condition", "score", "sd")

coverage_melt_mRNA$condition <- as.character(coverage_melt_mRNA$condition)
coverage_melt_mRNA$condition <- replace(coverage_melt_mRNA$condition,
                                        coverage_melt_mRNA$condition == paste0("mean_", cond1_label),
                                        cond1_label)
coverage_melt_mRNA$condition <- replace(coverage_melt_mRNA$condition,
                                        coverage_melt_mRNA$condition == paste0("mean_", cond2_label),
                                        cond2_label)


# ── Join end5 and coverage and build the plot (original code verbatim) ─────────

coverage_melt_mRNA_1 <- left_join(coverage_melt_mRNA, end5_melt_mRNA,
                                  by = c("position", "condition"))

p <- ggplot(coverage_melt_mRNA_1) +
  geom_line(aes(x = position, y = 20 * score, colour = condition),
            stat = "identity", linewidth = 0.5) +
  geom_ribbon(aes(x = position, y = 20 * score,
                  ymin = 20 * score - sd, ymax = 20 * score + sd,
                  fill = condition),
              alpha = 0.2, colour = NA) +
  geom_bar(aes(x = position, y = end5, fill = condition), stat = "identity") +
  labs(title = gene_name, x = transcript_id, y = "FP coverage frequency") +
  geom_hline(yintercept = 0, colour = "gray", linetype = "dotted") +
  geom_vline(xintercept = point1, colour = "darkgreen",
             linetype = "solid", linewidth = 0.25) +
  geom_vline(xintercept = point2, colour = "darkred",
             linetype = "solid", linewidth = 0.25) +
  theme(panel.background = element_blank(),
        axis.line = element_line(colour = "Black")) +
  scale_colour_hue(name = "condition", l = 30)

p1 <- p + scale_x_continuous(breaks = c(point1, point2),
                             labels = c("point1" = "AUG", "point2" = "STOP"))

p2 <- p1 + theme(
  plot.title   = element_text(color = "deepskyblue4", size = 16,
                              face = "bold.italic", hjust = 0.5),
  axis.title.x = element_text(face = "bold.italic", color = "black", size = 16),
  axis.title.y = element_text(face = "bold",         color = "black", size = 16))

p3 <- p2 + theme(
  axis.text.x = element_text(face = "bold", color = "darkorange",
                             size = 16, angle = 90, vjust = 0.5),
  axis.text.y = element_text(face = "bold", color = "black", size = 16))


# ── Save outputs ──────────────────────────────────────────────────────────────

pdf_out  <- file.path(out_dir, paste0(transcript_id, "_coverage_5prime.pdf"))
html_out <- file.path(out_dir, paste0(transcript_id, "_coverage_5prime.html"))

ggsave(pdf_out, plot = p3, width = 12, height = 5)
cat("PDF saved :", pdf_out, "\n")

# Interactive plotly HTML
pl <- ggplotly(p3)
htmlwidgets::saveWidget(pl, html_out, selfcontained = TRUE)
cat("HTML saved:", html_out, "\n")

cat("\n✓  Done.\n")
