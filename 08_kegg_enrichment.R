===================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ggplot2)
})

CORE_FILE <- "F:/"
BG_FILE   <- "F:/"
OUT_DIR   <- "F:/"
N_TERMS   <- 10          # 主图画几条通路
FDR_CUT   <- 0.05
MAKE_CNET <- TRUE        # 是否额外输出基因-通路网络图

dir.create(OUT_DIR, showWarnings = FALSE)

# ---------- 1. 基因 ----------
core <- unique(trimws(readLines(CORE_FILE, warn = FALSE))); core <- core[nzchar(core)]
bg   <- unique(trimws(read.delim(BG_FILE, header = TRUE, check.names = FALSE)[[1]])); bg <- bg[nzchar(bg)]

core_map <- bitr(core, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
bg_map   <- bitr(bg,   fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
cat("核心靶点：", length(core), " 映射成功：", nrow(core_map),
    " 背景：", nrow(bg_map), "\n")

# ---------- 2. KEGG ----------
kk <- enrichKEGG(gene          = core_map$ENTREZID,
                 universe      = bg_map$ENTREZID,
                 organism      = "hsa",
                 keyType       = "kegg",
                 pAdjustMethod = "BH",
                 pvalueCutoff  = 1,
                 qvalueCutoff  = 1)

if (is.null(kk) || nrow(as.data.frame(kk)) == 0) {
  stop("KEGG 没有返回任何结果，检查网络或基因 ID")
}

kk <- setReadable(kk, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
df <- as.data.frame(kk)
write.csv(df, file.path(OUT_DIR, "KEGG_all.csv"), row.names = FALSE)
sig <- subset(df, p.adjust <= FDR_CUT)
write.csv(sig, file.path(OUT_DIR, "KEGG_sig.csv"), row.names = FALSE)
cat(sprintf("KEGG: 全部 %d 条, FDR<=%.2f: %d 条, 最小 FDR=%.3g\n",
            nrow(df), FDR_CUT, nrow(sig), min(df$p.adjust)))

# ---------- 3. 气泡图 ----------
d <- df[order(df$p.adjust), ]
d <- d[seq_len(min(N_TERMS, nrow(d))), ]
d$GeneRatioNum <- vapply(strsplit(d$GeneRatio, "/"),
                         function(x) as.numeric(x[1]) / as.numeric(x[2]), numeric(1))
d$logFDR <- -log10(d$p.adjust)
d$Description <- factor(d$Description, levels = rev(d$Description))
levels(d$Description) <- vapply(levels(d$Description),
                                function(s) paste(strwrap(s, width = 38), collapse = "\n"),
                                character(1))

p <- ggplot(d, aes(x = GeneRatioNum, y = Description)) +
  geom_point(aes(size = Count, colour = logFDR)) +
  scale_colour_gradient(low = "#F8766D", high = "#00BFC4", name = "-log10(FDR)") +
  scale_size_continuous(range = c(3, 8), name = "Count") +
  labs(x = "Gene ratio", y = NULL, title = "KEGG pathway enrichment") +
  theme_bw(base_size = 13) +
  theme(
    plot.title       = element_text(face = "bold", size = 14, hjust = 0),
    axis.title.x     = element_text(face = "bold", size = 13),
    axis.text.x      = element_text(face = "bold", size = 11, colour = "black"),
    axis.text.y      = element_text(face = "bold", size = 10.5, colour = "black"),
    legend.title     = element_text(face = "bold", size = 11),
    legend.text      = element_text(face = "bold", size = 10),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey90")
  )

h <- max(4.8, 0.55 * nrow(d) + 1.4)
ggsave(file.path(OUT_DIR, "KEGG_dotplot.pdf"), p, width = 7.2, height = h, dpi = 600)
ggsave(file.path(OUT_DIR, "KEGG_dotplot.png"), p, width = 7.2, height = h, dpi = 600)
cat("已保存：KEGG_dotplot.pdf / .png   height =", round(h, 1), "\n")

# ---------- 4. 可选：基因-通路网络 ----------
if (MAKE_CNET && nrow(sig) > 0) {
  p2 <- cnetplot(kk, showCategory = 5, cex_label_gene = 0.8, cex_label_category = 0.8) +
    ggtitle("Gene–pathway network") +
    theme(plot.title   = element_text(face = "bold", size = 14, hjust = 0),
          legend.title = element_text(face = "bold", size = 11),
          legend.text  = element_text(face = "bold", size = 9),
          text         = element_text(face = "bold"))
  ggsave(file.path(OUT_DIR, "KEGG_cnetplot.pdf"), p2, width = 7.2, height = 5.6, dpi = 600)
  ggsave(file.path(OUT_DIR, "KEGG_cnetplot.png"), p2, width = 7.2, height = 5.6, dpi = 600)
  cat("已保存：KEGG_cnetplot.pdf / .png\n")
}

sink(file.path(OUT_DIR, "KEGG_sessionInfo.txt")); print(sessionInfo()); sink()
cat("完成，结果在：", OUT_DIR, "\n")


download.file("https://rest.kegg.jp/list/pathway/hsa", tempfile(), method = "wininet")

options(url.method = "wininet")
options(download.file.method = "wininet")