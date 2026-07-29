library(ggplot2)

ti = read.csv("current/MT_TI_FC.csv")
te = read.csv("current/te_fc.csv")
fc = read.csv("current/MT_FC_new_df.csv")   # transcript seq is only in here, not the per-start table

# frame is relative to the main AUG: (AUG - pos) mod 3, so frame 0 is the AUG's own frame
stops_in_utr = function(s, utr) {
  s = toupper(gsub("U", "T", s))
  aug = utr + 1
  p = 1:utr
  cod = substring(s, p, p + 2)
  hit = cod %in% c("TAA", "TAG", "TGA")
  data.frame(rel_pos = p[hit], codon = cod[hit], frame = (aug - p[hit]) %% 3)
}

cols   = c("0" = "#1E6B3A", "1" = "#A75D12", "2" = "#8B2E2E")
shapes = c(start = 16, stop = 4, aug = 18)
sizes  = c(start = 3, stop = 2.6, aug = 5)

draw = function(gene, drop = NULL) {
  g = ti[ti$GeneName.x == gene, ]
  aug = g$rel_pos[g$start_type == "CDS_AUG"]
  utr = aug - 1
  s = fc$seq[fc$GeneID == g$GeneID[1]][1]

  stops = stops_in_utr(s, utr)
  cat("\n", gene, " - stop codons in the 5'UTR:\n", sep = "")
  print(stops, row.names = FALSE)

  st = g[g$start_type != "CDS_AUG", ]
  starts = data.frame(rel_pos = st$rel_pos, lab = st$start_type,
                      y = st$corrected_init_log2fc_v2, frame = st$frame, kind = "start")
  if (!is.null(drop)) starts = starts[!(starts$rel_pos %in% drop), ]

  te_fc = te$TE_log2FC[te$GeneID == g$GeneID[1]]

  pts = rbind(starts,
              data.frame(rel_pos = stops$rel_pos, lab = "", y = 0, frame = stops$frame, kind = "stop"),
              data.frame(rel_pos = aug, lab = "", y = te_fc, frame = 0, kind = "aug"))
  pts$frame = factor(pts$frame, levels = c(0, 1, 2))

  ggplot(pts, aes(rel_pos, y, color = frame)) +
    annotate("rect", xmin = min(pts$rel_pos) - 8, xmax = aug, ymin = -Inf, ymax = Inf, fill = "#EAF2F4") +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    geom_vline(xintercept = aug, linetype = "dashed", color = cols[["0"]]) +
    geom_segment(data = subset(pts, kind == "start"), aes(xend = rel_pos, yend = 0), linewidth = 0.8) +
    geom_point(aes(shape = kind, size = kind), stroke = 1.1) +
    geom_text(data = subset(pts, kind == "start"),
              aes(label = lab, y = y + ifelse(y >= 0, 0.18, -0.18)), color = "black", size = 3) +
    scale_color_manual(values = cols, name = "frame") +
    scale_shape_manual(values = shapes, name = NULL) +
    scale_size_manual(values = sizes, guide = "none") +
    labs(title = gene, x = "position (nt from 5' end)", y = "log2 FC (mutant vs WT)") +
    theme_classic(base_size = 12)
}

p1 = draw("PPP1CB", drop = 191)   # ACG at 191 was filtered out (low counts), so leave it off
p2 = draw("CITED2")

ggsave("PPP1CB_map.tiff", p1, width = 7, height = 3.6, dpi = 300, compression = "lzw")
ggsave("CITED2_map.tiff", p2, width = 7, height = 3.6, dpi = 300, compression = "lzw")
