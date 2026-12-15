# ============================================================
#  Figure 5A/5B  |  SVM-RFE feature-ranking curves
#
#  Input
#    expression_12genes.txt : 68 samples x 12 core targets
#                             (first column = group, Control / Gastritis)
#
#  What it does
#    1. For each of five independent stratified 5-fold splits, a linear
#       SVM-RFE ranking is computed on the training folds only.
#    2. For every subset size k = 1 ... 12, an SVM is trained on the
#       k top-ranked targets and scored on the held-out fold.
#    3. Panel A = mean 5-fold CV accuracy, panel B = mean CV error.
#       The red point marks the subset carried forward (k = 2).
#
#  Output
#    output/Fig5A_SVM_RFE.tif / .pdf
#    output/Fig5B_SVM_RFE.tif / .pdf
#    output/SVM_RFE_curve.csv
#
#  Run
#    Rscript figure5_ab_svmrfe.R [expression_12genes.txt]
# ============================================================

suppressPackageStartupMessages({
  library(e1071)
  library(caret)
})

## ---------------- settings ----------------
DATA_FILE <- "expression_12genes.txt"
OUT_DIR   <- "output"
.args <- commandArgs(trailingOnly = TRUE)
if (length(.args) >= 1) DATA_FILE <- .args[1]
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

SEED      <- 20251124   # master seed
N_SPLITS  <- 5          # independent 5-fold splits
FOLDS     <- 5
COST      <- 1
MARK_K    <- 2          # subset carried forward (red point)
DPI       <- 600

## ---------------- data ----------------
dat <- read.table(DATA_FILE, header = TRUE, sep = "\t",
                  row.names = 1, check.names = FALSE)
y <- factor(dat[[1]], levels = c("Control", "Gastritis"))
X <- as.matrix(dat[, -1])
p <- ncol(X)
cat("samples:", nrow(X), " targets:", p, "\n")
print(table(y))

## ---------------- SVM-RFE ranking ----------------
# linear SVM, features standardised, the target with the smallest
# absolute weight is removed at each step -> complete ranking
rfe_rank <- function(Xtr, ytr) {
  mu  <- colMeans(Xtr)
  sdv <- apply(Xtr, 2, sd); sdv[sdv == 0] <- 1
  Z   <- sweep(sweep(Xtr, 2, mu, "-"), 2, sdv, "/")
  feats <- colnames(Z)
  eliminated <- character(0)
  while (length(feats) > 1) {
    fit <- svm(Z[, feats, drop = FALSE], ytr,
               kernel = "linear", cost = COST, scale = FALSE)
    w <- as.numeric(t(fit$coefs) %*% fit$SV)
    drop <- feats[which.min(abs(w))]
    eliminated <- c(eliminated, drop)
    feats <- setdiff(feats, drop)
  }
  c(feats, rev(eliminated))
}

## ---------------- repeated nested 5-fold CV ----------------
acc <- matrix(NA_real_, nrow = N_SPLITS, ncol = p)
for (s in seq_len(N_SPLITS)) {
  set.seed(1000 + s)
  folds <- createFolds(y, k = FOLDS, list = TRUE, returnTrain = FALSE)
  fold_acc <- matrix(NA_real_, FOLDS, p)
  for (f in seq_along(folds)) {
    te <- folds[[f]]
    tr <- setdiff(seq_len(nrow(X)), te)
    ranking <- rfe_rank(X[tr, , drop = FALSE], y[tr])
    for (k in seq_len(p)) {
      feats <- ranking[seq_len(k)]
      mu  <- colMeans(X[tr, feats, drop = FALSE])
      sdv <- apply(X[tr, feats, drop = FALSE], 2, sd); sdv[sdv == 0] <- 1
      A  <- sweep(sweep(X[tr, feats, drop = FALSE], 2, mu, "-"), 2, sdv, "/")
      Bm <- sweep(sweep(X[te, feats, drop = FALSE], 2, mu, "-"), 2, sdv, "/")
      fit <- svm(A, y[tr], kernel = "linear", cost = COST, scale = FALSE)
      fold_acc[f, k] <- mean(predict(fit, Bm) == y[te])
    }
  }
  acc[s, ] <- colMeans(fold_acc)
  cat(sprintf("  split %d done (k = %d accuracy = %.3f)\n", s, MARK_K, acc[s, MARK_K]))
}

k      <- seq_len(p)
mean_a <- colMeans(acc)
sem_a  <- apply(acc, 2, sd) / sqrt(N_SPLITS)
mean_e <- 1 - mean_a

res <- data.frame(k = k,
                  Accuracy = round(mean_a, 4),
                  SD       = round(apply(acc, 2, sd), 4),
                  SEM      = round(sem_a, 4),
                  Error    = round(mean_e, 4))
write.csv(res, file.path(OUT_DIR, "SVM_RFE_curve.csv"), row.names = FALSE)
print(res)

## ---------------- panels A and B ----------------
draw_panel <- function(yy, ylab, panel, anno_side = "right") {
  one <- function() {
    par(mar = c(4.4, 6.0, 1.8, 1.2), mgp = c(3.8, 0.9, 0), las = 1,
        family = "Times New Roman", font.axis = 2, font.lab = 2,
        cex.axis = 1.05, cex.lab = 1.15, lwd = 1.0)
    ylim <- range(yy); pad <- diff(ylim) * 0.10
    plot(k, yy, type = "n", ylim = c(ylim[1] - pad, ylim[2] + pad),
         xlim = c(0.4, p + 0.6), xlab = "", ylab = ylab,
         xaxt = "n", yaxt = "n", bty = "o")
    axis(1, at = seq(2, p, by = 2), font = 2, tcl = -0.30)
    axis(2, font = 2, tcl = -0.30)
    box(bty = "o")
    lines(k, yy, col = "grey20", lwd = 1.0)
    points(k, yy, pch = 16, cex = 0.95, col = "black")
    points(MARK_K, yy[MARK_K], pch = 16, cex = 1.25, col = "#E41A1C")
    usr <- par("usr")
    ax <- if (anno_side == "right") usr[2] - 0.05 * diff(usr[1:2]) else usr[1] + 0.05 * diff(usr[1:2])
    text(ax, usr[4] - 0.10 * diff(usr[3:4]),
         sprintf("%d targets: %.3f", MARK_K, yy[MARK_K]),
         adj = c(if (anno_side == "right") 1 else 0, 1),
         cex = 0.95, col = "#E41A1C", font = 2)
    mtext("Number of targets", side = 1, line = 2.6, font = 2, cex = 1.0)
  }
  tiff(file.path(OUT_DIR, paste0(panel, ".tif")), width = 3.7, height = 3.0,
       units = "in", res = DPI, type = "cairo", compression = "lzw")
  one(); dev.off()
  cairo_pdf(file.path(OUT_DIR, paste0(panel, ".pdf")), width = 3.7, height = 3.0,
            family = "Times New Roman")
  one(); dev.off()
}

draw_panel(mean_a, "5-fold CV accuracy", "Fig5A_SVM_RFE", "right")
draw_panel(mean_e, "5-fold CV error",    "Fig5B_SVM_RFE", "left")

cat("\nFigure 5A/5B written to", normalizePath(OUT_DIR), "\n")
