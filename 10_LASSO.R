# ============================================================
#  Figure 5C/5D  |  LASSO coefficient profiles and cross-validation
#
#  Input
#    expression_12genes.txt : 68 samples x 12 core targets
#                             (first column = group, Control / Gastritis)
#
#  What it does
#    1. Fits a binomial LASSO (glmnet, alpha = 1) on the 12 core targets
#       with the same stratified 5-fold split used for SVM-RFE and
#       random forest (seed 20251124).
#    2. The penalty path is evaluated over 200 values between 1 and 1e-6,
#       so that lambda.min lies well inside the path.
#    3. Panel C = coefficient profiles against log(lambda);
#       panel D = mean binomial deviance from the 5-fold CV.
#       The top axis of both panels gives the number of non-zero
#       coefficients; the dashed and dotted lines mark lambda.min and
#       lambda.1se.
#
#  Output
#    output/Fig5C_LASSO_path.tif / .pdf
#    output/Fig5D_LASSO_cv.tif / .pdf
#    output/LASSO_coefficients.csv
#
#  Run
#    Rscript figure5_cd_lasso.R [expression_12genes.txt]
# ============================================================

suppressPackageStartupMessages({
  library(glmnet)
  library(caret)
})

## ---------------- settings ----------------
DATA_FILE <- "expression_12genes.txt"
OUT_DIR   <- "output"
.args <- commandArgs(trailingOnly = TRUE)
if (length(.args) >= 1) DATA_FILE <- .args[1]
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

SEED   <- 20251124
FOLDS  <- 5
DPI    <- 600
X_MIN  <- -10.3          # left edge of the plotted log(lambda) range

## ---------------- data ----------------
dat <- read.table(DATA_FILE, header = TRUE, sep = "\t",
                  row.names = 1, check.names = FALSE)
y <- factor(dat[[1]], levels = c("Control", "Gastritis"))
X <- as.matrix(dat[, -1])
cat("samples:", nrow(X), " targets:", ncol(X), "\n")
print(table(y))

## ---------------- stratified folds and penalty path ----------------
set.seed(SEED)
folds  <- createFolds(y, k = FOLDS, list = TRUE)
foldid <- integer(length(y))
for (i in seq_along(folds)) foldid[folds[[i]]] <- i

lambda_seq <- exp(seq(log(1), log(1e-6), length.out = 200))

cvfit <- cv.glmnet(X, y,
                   family       = "binomial",
                   alpha        = 1,
                   type.measure = "deviance",
                   foldid       = foldid,
                   standardize  = TRUE,
                   lambda       = lambda_seq)

cat(sprintf("lambda.min = %.3g (log %.3f); lambda.1se = %.3g (log %.3f)\n",
            cvfit$lambda.min, log(cvfit$lambda.min),
            cvfit$lambda.1se, log(cvfit$lambda.1se)))

## coefficients retained at lambda.min
cm <- as.matrix(coef(cvfit, s = "lambda.min"))
cm <- cm[rownames(cm) != "(Intercept)", , drop = FALSE]
coef_tab <- data.frame(Target = rownames(cm),
                       Coefficient = round(as.numeric(cm[, 1]), 4),
                       Selected = as.numeric(cm[, 1]) != 0,
                       row.names = NULL)
write.csv(coef_tab, file.path(OUT_DIR, "LASSO_coefficients.csv"), row.names = FALSE)
print(coef_tab[coef_tab$Selected, ])

## ---------------- plotted range ----------------
ll   <- log(cvfit$lambda)
nz   <- cvfit$nzero
beta <- as.matrix(cvfit$glmnet.fit$beta)
keep <- ll >= X_MIN
ll <- ll[keep]; nz <- nz[keep]; beta <- beta[, keep, drop = FALSE]

## top-axis positions: six evenly spaced points with their df
pos <- seq(min(ll), max(ll), length.out = 6)
idx <- sapply(pos, function(v) which.min(abs(ll - v)))

## ---------------- panels ----------------
panel_C <- function() {
  par(mar = c(4.4, 6.0, 3.2, 1.2), mgp = c(3.8, 0.9, 0), las = 1,
      family = "Times New Roman", font.axis = 2, font.lab = 2,
      cex.axis = 1.05, cex.lab = 1.15, lwd = 1.0)
  plot(NA, xlim = c(X_MIN, 0.6), ylim = c(0, max(beta) * 1.02),
       xlab = "", ylab = "Coefficients", bty = "o", xaxt = "n", yaxt = "n")
  axis(1, font = 2, tcl = -0.30); axis(2, font = 2, tcl = -0.30); box(bty = "o")
  cols <- c("#B22222", "#3CB371", "#4682B4", "#000000", "#9370DB", "#20B2AA",
            "#E41A1C", "#FF69B4", "#2E8B57", "#8B4513", "#1E90FF", "#556B2F")
  for (i in seq_len(nrow(beta)))
    lines(ll, beta[i, ], col = cols[(i - 1) %% length(cols) + 1], lwd = 1.0)
  abline(v = log(cvfit$lambda.min), lty = 2, lwd = 1.0)
  abline(v = log(cvfit$lambda.1se), lty = 3, lwd = 1.0)
  axis(3, at = pos, labels = nz[idx], font = 2, tcl = -0.30, cex.axis = 1.05)
  mtext("Number of non-zero coefficients", side = 3, line = 1.9, cex = 1.0, font = 2)
  mtext(expression(bold(Log(lambda))), side = 1, line = 2.6, cex = 1.0, font = 2)
}

panel_D <- function() {
  cvm <- cvfit$cvm[keep]; lo <- cvfit$cvlo[keep]; up <- cvfit$cvup[keep]
  par(mar = c(4.4, 6.0, 3.2, 1.2), mgp = c(3.8, 0.9, 0), las = 1,
      family = "Times New Roman", font.axis = 2, font.lab = 2,
      cex.axis = 1.05, cex.lab = 1.15, lwd = 1.0)
  plot(NA, xlim = c(X_MIN, 0.6), ylim = range(lo, up),
       xlab = "", ylab = "Binomial Deviance", bty = "o", xaxt = "n", yaxt = "n")
  axis(1, font = 2, tcl = -0.30); axis(2, font = 2, tcl = -0.30); box(bty = "o")
  segments(ll, lo, ll, up, col = "grey70", lwd = 0.6)
  lines(ll, cvm, col = "#D62728", lwd = 1.2)
  abline(v = log(cvfit$lambda.min), lty = 2, lwd = 1.0)
  abline(v = log(cvfit$lambda.1se), lty = 3, lwd = 1.0)
  axis(3, at = pos, labels = nz[idx], font = 2, tcl = -0.30, cex.axis = 1.05)
  mtext("Number of non-zero coefficients", side = 3, line = 1.9, cex = 1.0, font = 2)
  mtext(expression(bold(Log(lambda))), side = 1, line = 2.6, cex = 1.0, font = 2)
}

save_panel <- function(draw, base) {
  tiff(file.path(OUT_DIR, paste0(base, ".tif")), width = 3.7, height = 3.0,
       units = "in", res = DPI, type = "cairo", compression = "lzw")
  draw(); dev.off()
  cairo_pdf(file.path(OUT_DIR, paste0(base, ".pdf")), width = 3.7, height = 3.0,
            family = "Times New Roman")
  draw(); dev.off()
}

save_panel(panel_C, "Fig5C_LASSO_path")
save_panel(panel_D, "Fig5D_LASSO_cv")

cat("\nFigure 5C/5D written to", normalizePath(OUT_DIR), "\n")
