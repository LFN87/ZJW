# ============================================================

# ============================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ggplot2)
})

CORE_FILE <- "F:/"
BG_FILE   <- "F:/"
OUT_DIR   <- "F:/"
N_TERMS   <- 10          # 主图画几条；想改就改这里
SIMPLIFY  <- TRUE        # 是否合并冗余 term
FDR_CUT   <- 0.05

dir.create(OUT_DIR, showWarnings = FALSE)

# ---------- 1. 基因 ----------
core <- unique(trimws(readLines(CORE_FILE, warn = FALSE)))
core <- core[nzchar(core)]
bg   <- unique(trimws(read.delim(BG_FILE, header = TRUE, check.names = FALSE)[[1]]))
bg   <- bg[nzchar(bg)]
cat("核心靶点：", length(core), " 背景基因：", length(bg), "\n")

core_map <- bitr(core, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
bg_map   <- bitr(bg,   fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
cat("映射成功：", nrow(core_map), "/", length(core), "\n")

# ---------- 2. 富集 ----------
run_go <- function(ont) {
  ego <- enrichGO(gene = core_map$ENTREZID, universe = bg_map$ENTREZID,
                  OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = ont,
                  pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
                  readable = TRUE)
  df <- as.data.frame(ego)
  if (!nrow(df)) { cat(" ", ont, ": 无结果\n"); return(NULL) }
  write.csv(df, file.path(OUT_DIR, paste0("GO_", ont, "_all.csv")), row.names = FALSE)
  sig <- subset(df, p.adjust <= FDR_CUT)
  write.csv(sig, file.path(OUT_DIR, paste0("GO_", ont, "_sig.csv")), row.names = FALSE)
  cat(sprintf("  %s: 全部 %d 条, FDR<=%.2f: %d 条, 最小 FDR=%.3g\n",
              ont, nrow(df), FDR_CUT, nrow(sig), min(df$p.adjust)))
  ego
}

bp <- run_go("BP"); cc <- run_go("CC"); mf <- run_go("MF")

# ---------- 3. 画图 ----------
plot_go <- function(ego, ont, file) {
  if (is.null(ego)) return(invisible())
  if (SIMPLIFY) {
    ego <- tryCatch(simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min),
                    error = function(e) ego)
  }
  df <- as.data.frame(ego)
  df <- df[order(df$p.adjust), ]
  
  # 1) 丢掉超长 term（MF 那张重叠的元凶），表里仍然保留
  df <- df[nchar(df$Description) <= 70, ]
  df <- df[seq_len(min(N_TERMS, nrow(df))), ]
  
  df$GeneRatioNum <- vapply(strsplit(df$GeneRatio, "/"),
                            function(x) as.numeric(x[1]) / as.numeric(x[2]), numeric(1))
  df$neglogFDR <- -log10(df$p.adjust)
  df$Description <- factor(df$Description, levels = rev(df$Description))
  
  # 2) 折行宽度从 42 改到 32
  levels(df$Description) <- vapply(levels(df$Description),
                                   function(s) paste(strwrap(s, width = 32), collapse = "\n"),
                                   character(1))
  
  p <- ggplot(df, aes(x = GeneRatioNum, y = Description)) +
    geom_point(aes(size = Count, colour = neglogFDR)) +
    scale_colour_gradient(low = "#F8766D", high = "#00BFC4", name = "-log10(FDR)") +
    scale_size_continuous(range = c(3, 8), name = "Count") +
    labs(x = "Gene ratio", y = NULL, title = paste0("GO ", ont, " enrichment")) +
    theme_bw(base_size = 13) +
    theme(
      plot.title       = element_text(face = "bold", size = 14, hjust = 0),
      axis.title.x     = element_text(face = "bold", size = 13),
      axis.text.x      = element_text(face = "bold", size = 11, colour = "black"),
      axis.text.y      = element_text(face = "bold", size = 10.5, colour = "black"),
      legend.title     = element_text(face = "bold", size = 11),
      legend.text      = element_text(size = 10),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey90")
    )
  
  # 3) 画布高度随条数变化
  h <- max(5.4, 0.55 * nrow(df) + 1.6)
  ggsave(file.path(OUT_DIR, file), p, width = 7.2, height = h, dpi = 600)
  ggsave(sub("_dotplot.pdf$", "_dotplot.png", file.path(OUT_DIR, file)),
         p, width = 7.2, height = h, dpi = 600)
  cat("  图已保存：", file, " (", nrow(df), " terms, height=", round(h, 1), ")\n", sep = "")
  
  cat("\n画图...\n")
  plot_go(bp, "BP", "GO_BP_dotplot.pdf")
  plot_go(cc, "CC", "GO_CC_dotplot.pdf")
  plot_go(mf, "MF", "GO_MF_dotplot.pdf")
}

ggsave(file.path(OUT_DIR, file), p, width = 7.2, height = h, dpi = 600)          # PDF
ggsave(sub("_dotplot.pdf$", "_dotplot.png", file.path(OUT_DIR, file)), ...)      # PNG