
suppressPackageStartupMessages({
  library(WGCNA)
  library(limma)
})
options(stringsAsFactors = FALSE)

threads_ok <- tryCatch({ enableWGCNAThreads(); TRUE },
                       error = function(e) { message("多线程不可用，改用单线程"); FALSE })

# ------------------------------------------------------------
# 0. 参数
# ------------------------------------------------------------
INPUT_FILE <- "F:/LFN/ZJW/GEO/2-16/xin_0.8WGCNA/merge_corrected.txt.txt"
if (!file.exists(INPUT_FILE)) INPUT_FILE <- "F:/LFN/ZJW/GEO/2-16/WGCNA/merge_corrected.txt"
if (!file.exists(INPUT_FILE)) INPUT_FILE <- file.choose()
OUT_DIR <- dirname(INPUT_FILE)

RSQ_CUT          <- 0.80    # [CHG-1] 本次的核心改动
RSQ_CUT_ALT      <- 0.85    # [CHG-3] 对照用的传统阈值

NETWORK_TYPE     <- "unsigned"
TOM_TYPE         <- if (NETWORK_TYPE == "unsigned") "unsigned" else "signed"
N_TOP_GENES      <- 5000
MIN_MODULE_SIZE  <- 30
MERGE_CUT_HEIGHT <- 0.25
MOD_R_MIN        <- 0.30
MM_CUT           <- 0.80
GS_CUT           <- 0.20

RUN_MINPARAM_SENSITIVITY <- TRUE
RUN_POWER_SENSITIVITY    <- TRUE   # 会多算一次 TOM，约几分钟；不想跑就设 FALSE

cat("输出目录：", OUT_DIR, "\n")

# ------------------------------------------------------------
# 1. 读数据
# ------------------------------------------------------------
expr_data <- read.table(INPUT_FILE, header = TRUE, sep = "\t",
                        row.names = 1, check.names = FALSE)
stopifnot(all(vapply(expr_data, is.numeric, logical(1))))

datExpr <- t(as.matrix(expr_data))
stopifnot(!anyDuplicated(rownames(datExpr)))
cat(sprintf("原始矩阵：%d 个基因 x %d 个样本\n", ncol(datExpr), nrow(datExpr)))

# ------------------------------------------------------------
# 2. 样本分组（按名字锁定，防止取子集后错位）
# ------------------------------------------------------------
group_vec <- c(rep(1, 27), rep(0, 9),
               rep(0, 4),  rep(1, 12),
               rep(0, 4),  rep(1, 12))
if (length(group_vec) != nrow(datExpr)) {
  stop(sprintf("分组向量长度 %d 与样本数 %d 不一致", length(group_vec), nrow(datExpr)))
}
names(group_vec) <- rownames(datExpr)
cat("分组：胃炎 =", sum(group_vec == 1), "例，对照 =", sum(group_vec == 0), "例\n")

# ------------------------------------------------------------
# 3. 质控 + MAD 前 5000
# ------------------------------------------------------------
gsg <- goodSamplesGenes(datExpr, verbose = 3)
if (!gsg$allOK) {
  cat(sprintf("剔除坏样本 %d 个、坏基因 %d 个\n",
              sum(!gsg$goodSamples), sum(!gsg$goodGenes)))
  datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
  group_vec <- group_vec[rownames(datExpr)]
}

m.mad <- apply(datExpr, 2, mad)
datExpr <- datExpr[, head(order(m.mad, decreasing = TRUE), min(N_TOP_GENES, ncol(datExpr)))]
cat(sprintf("用于 WGCNA：%d 个基因，%d 个样本\n", ncol(datExpr), nrow(datExpr)))

trait_data <- data.frame(Gastritis = unname(group_vec), row.names = rownames(datExpr))
stopifnot(identical(rownames(trait_data), rownames(datExpr)),
          !anyNA(trait_data$Gastritis))

# ------------------------------------------------------------
# 4. 样本 QC
# ------------------------------------------------------------
grp_col <- ifelse(trait_data$Gastritis == 1, "red", "blue")

pdf(file.path(OUT_DIR, "0_Sample_QC.pdf"), width = 11, height = 6)
par(mfrow = c(1, 2), mar = c(4, 5, 3, 1))

sample_tree <- hclust(dist(datExpr), method = "average")
plotDendroAndColors(sample_tree,
                    cbind(Gastritis = grp_col),
                    groupLabels = "Gastritis",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Sample clustering")

pca <- prcomp(datExpr, center = TRUE, scale. = TRUE)
plot(pca$x[, 1], pca$x[, 2], col = grp_col, pch = 19, cex = 1.1,
     xlab = paste0("PC1 (", round(summary(pca)$importance[2, 2] * 100, 1), "%)"),
     ylab = paste0("PC2 (", round(summary(pca)$importance[2, 3] * 100, 1), "%)"),
     main = "PCA")
legend("topright", legend = c("Gastritis", "Control"),
       col = c("red", "blue"), pch = 19, bty = "n", cex = 0.85)
dev.off()

# ------------------------------------------------------------
# 5. 软阈值（阈值由 RSQ_CUT 决定）
# ------------------------------------------------------------
powers <- c(1:10, seq(from = 12, to = 20, by = 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers,
                         networkType = NETWORK_TYPE,
                         RsquaredCut = RSQ_CUT,                         # [CHG-1]
                         corFnc = "cor", corOptions = list(use = "p"),
                         verbose = 5)

soft_power <- sft$powerEstimate
if (is.na(soft_power)) {
  warning("没有 power 达到 R² 阈值，回退到 6；请在文中说明")
  soft_power <- 6
}

fit_signed <- -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2]
alt_power  <- sft$fitIndices$Power[which(fit_signed >= RSQ_CUT_ALT)[1]]

cat(sprintf("本次阈值 R² >= %.2f -> soft power = %d（网络类型：%s）\n",
            RSQ_CUT, soft_power, NETWORK_TYPE))
cat(sprintf("对照：R² >= %.2f 时会选 power = %s\n",
            RSQ_CUT_ALT, ifelse(is.na(alt_power), "无", alt_power)))

pdf(file.path(OUT_DIR, "1_power_soft_threshold.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2))
plot(sft$fitIndices[, 1], fit_signed,
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit, signed R^2",
     type = "n", main = "Scale independence")
text(sft$fitIndices[, 1], fit_signed, labels = powers, cex = 0.9, col = "red")
abline(h = RSQ_CUT, col = "red")                                  # [CHG-2]
abline(h = RSQ_CUT_ALT, col = "blue", lty = 2)
legend("bottomright", legend = c(paste0("R^2 = ", RSQ_CUT),
                                 paste0("R^2 = ", RSQ_CUT_ALT)),
       col = c("red", "blue"), lty = c(1, 2), bty = "n", cex = 0.85)
plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     type = "n", main = "Mean connectivity")
text(sft$fitIndices[, 1], sft$fitIndices[, 5], labels = powers, cex = 0.9, col = "red")
dev.off()

# ------------------------------------------------------------
# 6. 网络构建与模块检测（函数化，三套分析共用）
# ------------------------------------------------------------
build_network <- function(power) {
  adj  <- adjacency(datExpr, power = power, type = NETWORK_TYPE)
  tom  <- TOMsimilarity(adj, TOMType = TOM_TYPE, verbose = 0)
  diss <- 1 - tom
  tree <- hclust(as.dist(diss), method = "average")
  list(diss = diss, tree = tree)
}

detect_modules <- function(diss, tree, min_size, cut_height, label = "") {
  dm <- cutreeDynamic(dendro = tree, distM = diss, deepSplit = 2,
                      pamRespectsDendro = FALSE, minClusterSize = min_size,
                      verbose = 0)
  dc <- labels2colors(dm)
  mg <- mergeCloseModules(datExpr, dc, cutHeight = cut_height, verbose = 0)
  mc <- mg$colors
  mes <- mg$newMEs

  cor_mx <- cor(mes, trait_data, use = "p")
  p_mx   <- corPvalueStudent(cor_mx, nrow(datExpr))
  cor_v  <- cor_mx[, "Gastritis"]
  p_v    <- p_mx[, "Gastritis"]

  bio <- setdiff(names(cor_v), "MEgrey")
  q_v <- rep(NA_real_, length(p_v))
  names(q_v) <- names(p_v)
  q_v[bio] <- p.adjust(p_v[bio], method = "BH")

  sig <- names(cor_v)[!is.na(q_v) & abs(cor_v) > MOD_R_MIN & q_v < 0.05]

  hubs <- character(0)
  for (mod in sig) {
    g <- colnames(datExpr)[mc == sub("^ME", "", mod)]
    if (!length(g)) next
    MM <- cor(datExpr[, g, drop = FALSE], mes[, mod], use = "p")[, 1]
    GS <- cor(datExpr[, g, drop = FALSE], trait_data$Gastritis, use = "p")[, 1]
    hubs <- c(hubs, g[is.finite(MM) & is.finite(GS) &
                        abs(MM) > MM_CUT & abs(GS) > GS_CUT])
  }
  list(colors = mc, MEs = mes, cor = cor_v, p = p_v, q = q_v,
       sig = sig, hubs = unique(hubs), sizes = table(mc))
}

# ------------------------------------------------------------
# 7. 主分析
# ------------------------------------------------------------
net <- build_network(soft_power)
dissTOM   <- net$diss
gene_tree <- net$tree

main <- detect_modules(dissTOM, gene_tree, MIN_MODULE_SIZE, MERGE_CUT_HEIGHT, "main")
merged_colors <- main$colors
merged_MEs    <- main$MEs
moduleTraitCor    <- matrix(main$cor, ncol = 1,
                            dimnames = list(names(main$cor), "Gastritis"))
moduleTraitPvalue <- matrix(main$p, ncol = 1,
                            dimnames = list(names(main$p), "Gastritis"))
q_bh        <- main$q
sig_modules <- main$sig
hub_genes   <- main$hubs

cat("\n显著生物学模块（不含 grey）：", paste(sig_modules, collapse = ", "), "\n")
if (length(sig_modules) == 0) stop("没有模块通过显著性阈值，请检查 FDR / |r| 阈值")
if (length(hub_genes) == 0)   stop("hub 列表为空，请检查 |MM| / |GS| 阈值")

# 模块树状图
pdf(file.path(OUT_DIR, "2_Module_Dendrogram.pdf"), width = 12, height = 8)
plotDendroAndColors(gene_tree, cbind(merged_colors),
                    c("Merged module colors"),
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Gene dendrogram and module colors")
dev.off()

# 模块-性状热图
pdf(file.path(OUT_DIR, "3_Module_Trait_Heatmap_Fixed.pdf"), width = 6, height = 10)
textMatrix <- paste(signif(moduleTraitCor, 2), "\n(",
                    signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) <- dim(moduleTraitCor)
par(mar = c(6, 8.5, 3, 3))
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = "Gastritis",
               yLabels = names(merged_MEs),
               ySymbols = names(merged_MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.8,
               zlim = c(-1, 1),
               main = "Module-trait relationships")
dev.off()

# eigengene 网络（grey 自动排除）
pdf(file.path(OUT_DIR, "4_Eigengene_Network.pdf"), width = 8, height = 8)
par(cex = 0.9)
plotEigengeneNetworks(merged_MEs, "Module eigengene dendrogram and heatmap",
                      marDendro = c(0, 4, 1, 2),
                      marHeatmap = c(3, 4, 1, 2),
                      plotDendrograms = TRUE,
                      plotHeatmaps = TRUE,
                      excludeGrey = TRUE,
                      setMargins = TRUE)
dev.off()

# MM-GS 散点
pdf(file.path(OUT_DIR, "5_MM_vs_GS.pdf"), width = 6.6, height = 6)
for (mod in sig_modules) {
  color <- sub("^ME", "", mod)
  genes <- colnames(datExpr)[merged_colors == color]
  if (!length(genes)) next
  MM <- abs(cor(datExpr[, genes, drop = FALSE], merged_MEs[, mod], use = "p")[, 1])
  GS <- abs(cor(datExpr[, genes, drop = FALSE], trait_data$Gastritis, use = "p")[, 1])
  par(mar = c(5, 5.5, 4, 1))
  verboseScatterplot(MM, GS,
                     xlab = paste0("Module membership (|kME|), ", color),
                     ylab = "Gene significance (|GS|)",
                     main = paste0(mod, "  (n = ", length(genes), ")"),
                     abline = TRUE, col = color,
                     cex.main = 0.95, cex.lab = 0.9, cex.axis = 0.9)
  abline(h = GS_CUT, v = MM_CUT, lty = 2, col = "grey40")
}
dev.off()

# ------------------------------------------------------------
# 8. hub 明细与表 S1
# ------------------------------------------------------------
detail_list <- lapply(sig_modules, function(mod) {
  color <- sub("^ME", "", mod)
  g <- colnames(datExpr)[merged_colors == color]
  MM <- cor(datExpr[, g, drop = FALSE], merged_MEs[, mod], use = "p")[, 1]
  GS <- cor(datExpr[, g, drop = FALSE], trait_data$Gastritis, use = "p")[, 1]
  data.frame(Module = mod, Gene = g, MM = as.numeric(MM), GS = as.numeric(GS),
             IsHub = is.finite(MM) & is.finite(GS) &
               abs(MM) > MM_CUT & abs(GS) > GS_CUT)
})
hub_detail <- do.call(rbind, detail_list)

module_sizes <- data.frame(Module = paste0("ME", names(table(merged_colors))),
                           Module_Size = as.integer(table(merged_colors)))

cor_data <- data.frame(Module = rownames(moduleTraitCor),
                       Correlation = as.numeric(moduleTraitCor[, 1]),
                       P_value = as.numeric(moduleTraitPvalue[, 1]),
                       FDR_BH = as.numeric(q_bh))
final_table <- merge(module_sizes, cor_data, by = "Module", sort = FALSE)
final_table <- final_table[order(final_table$P_value), ]

hub_summary <- data.frame(
  Module = sig_modules,
  Module_Size = module_sizes$Module_Size[match(sig_modules, module_sizes$Module)],
  Correlation = as.numeric(moduleTraitCor[sig_modules, 1]),
  P_value = as.numeric(moduleTraitPvalue[sig_modules, 1]),
  FDR_BH = as.numeric(q_bh[sig_modules]),
  Hub_Genes = vapply(sig_modules, function(m)
    sum(abs(hub_detail$MM[hub_detail$Module == m]) > MM_CUT &
          abs(hub_detail$GS[hub_detail$Module == m]) > GS_CUT), integer(1)),
  row.names = NULL
)
hub_summary <- hub_summary[order(hub_summary$P_value), ]

write.table(hub_genes, file.path(OUT_DIR, "WGCNA_Hub_Genes_Final.txt"),
            row.names = FALSE, col.names = FALSE, quote = FALSE)
write.csv(hub_detail,  file.path(OUT_DIR, "WGCNA_Hub_Genes_Detail.csv"),     row.names = FALSE)
write.csv(hub_summary, file.path(OUT_DIR, "WGCNA_Hub_Genes_per_module.csv"), row.names = FALSE)
write.csv(final_table, file.path(OUT_DIR, "Supplementary_Table_S1.csv"),
          row.names = FALSE, na = "NA")

cat("\n----- 表 S1 -----\n")
print(final_table, row.names = FALSE)
cat("\n----- 每模块 hub 数 -----\n")
print(hub_summary, row.names = FALSE)
cat(sprintf("\nsig power = %d；hub 总数 = %d\n", soft_power, length(hub_genes)))

# ------------------------------------------------------------
# 9. 敏感性 A：模块参数（复用同一棵聚类树）
# ------------------------------------------------------------
if (isTRUE(RUN_MINPARAM_SENSITIVITY)) {
  sens_params <- data.frame(
    label     = c("main", "minSize50", "mergeCut0.20", "minSize50_mergeCut0.20"),
    minSize   = c(MIN_MODULE_SIZE, 50, MIN_MODULE_SIZE, 50),
    cutHeight = c(MERGE_CUT_HEIGHT, MERGE_CUT_HEIGHT, 0.20, 0.20)
  )
  sens_list <- lapply(seq_len(nrow(sens_params)), function(i)
    detect_modules(dissTOM, gene_tree, sens_params$minSize[i], sens_params$cutHeight[i]))
  names(sens_list) <- sens_params$label

  sens_summary <- do.call(rbind, lapply(seq_along(sens_list), function(i) {
    s <- sens_list[[i]]
    inter <- length(intersect(s$hubs, hub_genes))
    uni   <- length(union(s$hubs, hub_genes))
    data.frame(Scenario = names(sens_list)[i],
               MinSize = sens_params$minSize[i],
               CutHeight = sens_params$cutHeight[i],
               N_Modules = length(s$sizes) - as.integer("grey" %in% names(s$sizes)),
               Grey_Genes = if ("grey" %in% names(s$sizes)) as.integer(s$sizes[["grey"]]) else 0L,
               Sig_Modules = length(s$sig),
               Hub_Genes = length(s$hubs),
               Hub_Overlap = inter,
               Hub_Jaccard = round(inter / uni, 3),
               ICAM1_in_Hub = "ICAM1" %in% s$hubs)
  }))

  for (i in seq_along(sens_list)) {
    write.table(sens_list[[i]]$hubs,
                file.path(OUT_DIR, paste0("Sensitivity_Hubs_", names(sens_list)[i], ".txt")),
                row.names = FALSE, col.names = FALSE, quote = FALSE)
  }
  write.csv(sens_summary, file.path(OUT_DIR, "Sensitivity_Hub_Stability.csv"),
            row.names = FALSE)

  cat("\n----- 敏感性 A：模块参数 -----\n")
  print(sens_summary, row.names = FALSE)
}

# ------------------------------------------------------------
# 10. 敏感性 B：power 阈值 0.80 vs 0.85
# ------------------------------------------------------------
power_summary <- NULL
if (isTRUE(RUN_POWER_SENSITIVITY) && !is.na(alt_power) && alt_power != soft_power) {
  cat(sprintf("\n开始用对照 power = %d 重算网络（约几分钟）...\n", alt_power))
  net_alt  <- build_network(alt_power)
  mods_alt <- detect_modules(net_alt$diss, net_alt$tree,
                             MIN_MODULE_SIZE, MERGE_CUT_HEIGHT)

  inter <- length(intersect(mods_alt$hubs, hub_genes))
  uni   <- length(union(mods_alt$hubs, hub_genes))

  power_summary <- data.frame(
    Analysis          = c(paste0("R2>=", RSQ_CUT, " (power=", soft_power, ")"),
                          paste0("R2>=", RSQ_CUT_ALT, " (power=", alt_power, ")")),
    Power             = c(soft_power, alt_power),
    N_Modules         = c(length(table(merged_colors)) - 1L,
                          length(mods_alt$sizes) - as.integer("grey" %in% names(mods_alt$sizes))),
    Grey_Genes        = c(as.integer(table(merged_colors)[["grey"]]),
                          if ("grey" %in% names(mods_alt$sizes)) as.integer(mods_alt$sizes[["grey"]]) else 0L),
    Sig_Modules       = c(length(sig_modules), length(mods_alt$sig)),
    Hub_Genes         = c(length(hub_genes), length(mods_alt$hubs)),
    ICAM1_in_Hub      = c("ICAM1" %in% hub_genes, "ICAM1" %in% mods_alt$hubs)
  )
  power_summary$Hub_Overlap <- c(length(hub_genes), inter)
  power_summary$Hub_Jaccard <- c(1, round(inter / uni, 3))

  write.csv(power_summary, file.path(OUT_DIR, "Power_Sensitivity_Hub_Overlap.csv"),
            row.names = FALSE)
  write.table(mods_alt$hubs,
              file.path(OUT_DIR, paste0("Hubs_at_power_", alt_power, ".txt")),
              row.names = FALSE, col.names = FALSE, quote = FALSE)

  cat("\n----- 敏感性 B：power 0.80 vs 0.85 -----\n")
  print(power_summary, row.names = FALSE)

  rm(net_alt); gc()
}

# ------------------------------------------------------------
# 11. 保存
# ------------------------------------------------------------
save(datExpr, trait_data, group_vec, sft, soft_power, alt_power,
     NETWORK_TYPE, RSQ_CUT, RSQ_CUT_ALT,
     merged_colors, merged_MEs, moduleTraitCor, moduleTraitPvalue, q_bh,
     hub_genes, hub_detail, hub_summary, final_table, power_summary,
     file = file.path(OUT_DIR, "WGCNA_result.RData"))

writeLines(capture.output(sessionInfo()),
           file.path(OUT_DIR, "WGCNA_sessionInfo.txt"))

cat("\n全部完成。输出目录：", OUT_DIR, "\n")
cat(sprintf("本次 power = %d；表 S1 基因合计 = %d；hub = %d\n",
            soft_power, sum(module_sizes$Module_Size), length(hub_genes)))
cat("注意：hub 数、表 S1、Venn 图、44 个 DEG 的交集都需要按新数字更新。\n")


