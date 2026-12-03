
# ============================================================

SEED <- 20251124
set.seed(SEED)

script_dir <- local({
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f)) return(dirname(normalizePath(sub("^--file=", "", f[1]))))
  ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (!is.null(ofile)) return(dirname(normalizePath(ofile)))
  getwd()
})
setwd(script_dir)
cat("工作目录：", script_dir, "\n")

suppressPackageStartupMessages({
  library(randomForest)
  library(ggplot2)
})

# ---------- 1. 读数据（两种格式都支持） ----------
read_combined <- function(f) {
  x <- read.table(f, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
  list(X = as.data.frame(x[, -1]), group = as.character(x[[1]]), names = rownames(x))
}

read_split <- function(expr_file, cls_file) {
  expr <- read.table(expr_file, header = TRUE, sep = "\t",
                     row.names = 1, check.names = FALSE)     # 基因 x 样本
  cls  <- read.table(cls_file, header = TRUE, sep = "\t",
                     row.names = 1, check.names = FALSE)
  X <- as.data.frame(t(expr))                                 # 转成 样本 x 基因
  common <- intersect(rownames(X), rownames(cls))
  if (!length(common)) stop("表达矩阵与分类文件的样本名没有交集")
  list(X = X[common, , drop = FALSE],
       group = as.character(cls[common, 1]),                  # 用第 1 列，避免大小写问题
       names = common)
}

if (file.exists("处理后数据_12genes.txt")) {
  d <- read_combined("处理后数据_12genes.txt")
  cat("数据来源：处理后数据_12genes.txt\n")
} else if (file.exists("表达矩阵.txt")) {
  cls <- c("分类信息.txt", "分类文件.txt")
  cls <- cls[file.exists(cls)][1]
  if (is.na(cls)) stop("找到表达矩阵，但找不到分类文件（分类信息.txt / 分类文件.txt）")
  d <- read_split("表达矩阵.txt", cls)
  cat("数据来源：表达矩阵.txt +", cls, "\n")
} else {
  stop("当前目录没有可用的数据文件：", getwd())
}

X     <- d$X
group <- factor(d$group)
cat("样本：", nrow(X), "  特征：", ncol(X), "\n")
print(table(group))
stopifnot(nlevels(group) == 2)

# ---------- 2. 随机森林 ----------
set.seed(SEED)
rf <- randomForest(x = X, y = group, ntree = 500, importance = TRUE)
print(rf)

cat("\nOOB error =", round(tail(rf$err.rate[, 1], 1), 4), "\n")
print(rf$confusion)

# ---------- 3. 重要性 ----------
# 注意：分类模型的 type = 1 矩阵有 3 列（每个类别一列 + MeanDecreaseAccuracy），
# 必须按列名取，直接取 [,1] 会拿到“第一个类别”的重要性，不是总体重要性。
m1 <- importance(rf, type = 1)
imp_mda <- if ("MeanDecreaseAccuracy" %in% colnames(m1)) {
  m1[, "MeanDecreaseAccuracy"]
} else {
  m1[, 1]
}
imp_gini <- importance(rf, type = 2)[, 1]     # MeanDecreaseGini（单列）

imp <- data.frame(
  Gene        = names(imp_mda),
  MDA         = as.numeric(imp_mda),
  Gini        = as.numeric(imp_gini[names(imp_mda)]),
  stringsAsFactors = FALSE
)
imp <- imp[order(imp$MDA, decreasing = TRUE), ]
imp$Selected <- imp$MDA >= mean(imp$MDA)

write.csv(imp, "RF_importance.csv", row.names = FALSE, fileEncoding = "UTF-8")

cat("\n--- 重要性（MDA 降序）---\n")
print(imp, row.names = FALSE)

cat("\n重要性 >= 均值（", round(mean(imp$MDA), 2), "）的基因：",
    paste(imp$Gene[imp$Selected], collapse = ", "), "\n")

# ---------- 4. 作图 ----------
p1 <- ggplot(imp, aes(x = reorder(Gene, MDA), y = MDA)) +
  geom_col(fill = "#F28E2B", width = 0.7) +
  geom_hline(yintercept = mean(imp$MDA), linetype = 2, colour = "grey40") +
  coord_flip() +
  labs(x = NULL, y = "Mean decrease in accuracy",
       title = "Random forest variable importance") +
  theme_bw(base_size = 12) +
  theme(axis.text.y = element_text(face = "bold", size = 10),
        axis.text.x = element_text(size = 10),
        plot.title  = element_text(face = "bold", hjust = 0),
        panel.grid.minor = element_blank())

ggsave("RF_importance.pdf", p1, width = 6, height = 4.2, dpi = 600)
tiff("RF_importance.tif", width = 6, height = 4.2, units = "in", res = 600,
     compression = "lzw",
     type = if (isTRUE(capabilities("cairo"))) "cairo" else "windows")
print(p1); dev.off()

# ---------- 5. OOB 误差随树数变化 ----------
pdf("RF_oob_vs_trees.pdf", width = 5.5, height = 4.2)
plot(rf, main = "Random forest", lwd = 2)
dev.off()

sink("RF_sessionInfo.txt")
cat("set.seed =", SEED, "\n")
cat("ntree = 500, mtry =", rf$mtry, "\n")
cat("importance type = 1 (MeanDecreaseAccuracy)\n\n")
print(sessionInfo())
sink()

cat("\n完成：RF_importance.csv / RF_importance.pdf / RF_importance.tif / RF_oob_vs_trees.pdf\n")
