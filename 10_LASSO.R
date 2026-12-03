

SEED <- 20251124
set.seed(SEED)

library(glmnet)
library(caret)



setwd("F:")
source("LASSO_fixed.R")


# ---------- 1. 数据 ----------
input <- read.table(DATA_FILE, header = TRUE, sep = "\t",
                    row.names = 1, check.names = FALSE)
y <- factor(input[[1]], levels = c("Control", "Gastritis"))
X <- as.matrix(input[, -1])

cat("样本：", nrow(X), " 特征：", ncol(X), "\n")
print(table(y))

# ---------- 2. 分层 5 折（与其他算法一致） ----------
folds  <- createFolds(y, k = 5, list = TRUE)
foldid <- integer(length(y))
for (i in seq_along(folds)) foldid[folds[[i]]] <- i

# ---------- 3. 交叉验证 ----------
cvfit <- cv.glmnet(X, y,
                   family      = "binomial",
                   alpha       = 1,
                   type.measure = "deviance",
                   foldid      = foldid,
                   standardize = TRUE)

pdf("LASSO_cv_curve.pdf", width = 5.5, height = 4.2)
plot(cvfit)
dev.off()

cat("\nlambda.min =", signif(cvfit$lambda.min, 5),
    "  lambda.1se =", signif(cvfit$lambda.1se, 5), "\n")

# ---------- 4. 取系数（剔除截距） ----------
get_coef <- function(s) {
  m <- as.matrix(coef(cvfit, s = s))
  m <- m[rownames(m) != "(Intercept)", , drop = FALSE]
  data.frame(Gene = rownames(m), Coef = as.numeric(m[, 1]),
             row.names = NULL, stringsAsFactors = FALSE)
}

cf_min <- get_coef("lambda.min")
cf_1se <- get_coef("lambda.1se")

sel_min <- cf_min$Gene[cf_min$Coef != 0]
sel_1se <- cf_1se$Gene[cf_1se$Coef != 0]

cat("\nlambda.min 非零系数（", length(sel_min), "）：",
    paste(sel_min, collapse = ", "), "\n")
cat("lambda.1se 非零系数（", length(sel_1se), "）：",
    paste(sel_1se, collapse = ", "), "\n")

# ---------- 5. 汇总输出 ----------
out <- merge(cf_min, cf_1se, by = "Gene", all = TRUE,
             suffixes = c("_min", "_1se"))
names(out) <- c("Gene", "Coef_lambda_min", "Coef_lambda_1se")
out$Selected_min <- out$Coef_lambda_min != 0
out$Selected_1se <- out$Coef_lambda_1se != 0
out <- out[order(-abs(out$Coef_lambda_min)), ]

write.csv(out, "LASSO_core_genes.csv", row.names = FALSE, fileEncoding = "UTF-8")
print(out, row.names = FALSE)

# ---------- 6. 系数路径图 ----------
pdf("LASSO_path.pdf", width = 5.5, height = 4.2)
plot(cvfit$glmnet.fit, xvar = "lambda", label = FALSE)
abline(v = log(cvfit$lambda.min), col = "red", lty = 2)
abline(v = log(cvfit$lambda.1se), col = "blue", lty = 2)
dev.off()

sink("LASSO_sessionInfo.txt")
cat("set.seed =", SEED, "\n")
cat("family = binomial, alpha = 1, type.measure = deviance\n")
cat("folds = 5 (stratified, shared with SVM-RFE and RF)\n")
cat("lambda.min =", signif(cvfit$lambda.min, 5),
    " lambda.1se =", signif(cvfit$lambda.1se, 5), "\n\n")
print(sessionInfo())
sink()

cat("\n完成：LASSO_core_genes.csv / LASSO_cv_curve.pdf / LASSO_path.pdf\n")
