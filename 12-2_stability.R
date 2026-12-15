
## ---------------- settings ----------------
DATA_FILE <- "处理后数据_12genes.txt"
OUT_DIR   <- "."

.args <- commandArgs(trailingOnly = TRUE)
if (length(.args) >= 1) DATA_FILE <- .args[1]
if (length(.args) >= 2) OUT_DIR   <- .args[2]
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

SEED      <- 20251124     # master seed
N_SEEDS   <- 5            # independent 5-fold splits for the CV curve
FOLDS     <- 5
COST      <- 1
B         <- 200          # bootstrap resamples for stability selection
TOPN      <- 3            # SVM-RFE: number of top-ranked targets
THRESH    <- 0.5          # stability criterion (selection frequency)
MARK_K    <- 3            # highlighted point in Figure 5A/B
DPI       <- 600

set.seed(SEED)

suppressPackageStartupMessages({
  library(e1071)
  library(caret)
  library(glmnet)
  library(randomForest)
})

## ---------------- data ----------------
dat <- read.table(DATA_FILE, header = TRUE, sep = "\t",
                  row.names = 1, check.names = FALSE)
y <- factor(dat[[1]], levels = c("Control", "Gastritis"))
X <- as.matrix(dat[, -1])
genes <- colnames(X)
p <- length(genes)
cat("Samples:", nrow(X), "  targets:", p, "\n")
print(table(y))

## ---------------- helpers ----------------
rfe_rank <- function(Xtr, ytr) {
  Z <- scale(Xtr)
  feats <- colnames(Z)
  elim  <- character(0)
  while (length(feats) > 1) {
    fit  <- svm(Z[, feats, drop = FALSE], ytr,
                kernel = "linear", cost = COST, scale = FALSE)
    w    <- as.numeric(t(fit$coefs) %*% fit$SV)
    drop <- feats[which.min(abs(w))]
    elim <- c(elim, drop)
    feats <- setdiff(feats, drop)
  }
  c(feats, rev(elim))
}

stratified_boot <- function(y) {
  idx <- unlist(lapply(levels(y), function(g) {
    ii <- which(y == g)
    sample(ii, length(ii), replace = TRUE)
  }))
  sample(idx)
}

## ============================================================
## Part 1. Full-sample ranking
## ============================================================
rank_all <- rfe_rank(X, y)
ranking  <- data.frame(Rank = seq_along(rank_all), Gene = rank_all)
write.csv(ranking, file.path(OUT_DIR, "SVM_RFE_ranking.csv"), row.names = FALSE)
write.csv(ranking[seq_len(MARK_K), ], file.path(OUT_DIR, "SVM_RFE_top3.csv"),
          row.names = FALSE)
cat("\nFull-sample SVM-RFE ranking:\n"); print(ranking, row.names = FALSE)
cat("Top three:", paste(rank_all[seq_len(TOPN)], collapse = ", "), "\n")

## ============================================================
## Part 2. Repeated nested 5-fold cross-validation (Figure 5A/5B)
## ============================================================
acc <- array(NA_real_, dim = c(N_SEEDS, p),
             dimnames = list(paste0("seed", seq_len(N_SEEDS)),
                             paste0("k", seq_len(p))))

for (s in seq_len(N_SEEDS)) {
  set.seed(1000 + s)
  folds <- createFolds(y, k = FOLDS, list = TRUE, returnTrain = FALSE)
  fold_acc <- matrix(NA_real_, FOLDS, p)

  for (f in seq_along(folds)) {
    te  <- folds[[f]]
    tr  <- setdiff(seq_len(nrow(X)), te)
    Xtr <- X[tr, , drop = FALSE]; ytr <- y[tr]
    Xte <- X[te, , drop = FALSE]; yte <- y[te]

    rank_f <- rfe_rank(Xtr, ytr)

    for (k in seq_len(p)) {
      feats <- rank_f[seq_len(k)]
      mu    <- colMeans(Xtr[, feats, drop = FALSE])
      sdv   <- apply(Xtr[, feats, drop = FALSE], 2, sd)
      sdv[sdv == 0] <- 1
      A <- sweep(sweep(Xtr[, feats, drop = FALSE], 2, mu, "-"), 2, sdv, "/")
      Bm <- sweep(sweep(Xte[, feats, drop = FALSE], 2, mu, "-"), 2, sdv, "/")
      fit <- svm(A, ytr, kernel = "linear", cost = COST, scale = FALSE)
      fold_acc[f, k] <- mean(predict(fit, Bm) == yte)
    }
  }
  acc[s, ] <- colMeans(fold_acc)
  cat(sprintf("  split %d done (k = 3 accuracy = %.3f)\n", s, acc[s, 3]))
}

k      <- seq_len(p)
mean_a <- colMeans(acc)
sem_a  <- apply(acc, 2, sd) / sqrt(N_SEEDS)
mean_e <- 1 - mean_a

res <- data.frame(k = k,
                  Accuracy = round(mean_a, 4),
                  SD = round(apply(acc, 2, sd), 4),
                  SEM = round(sem_a, 4),
                  Error = round(mean_e, 4),
                  Error_SEM = round(sem_a, 4))
write.csv(res, file.path(OUT_DIR, "SVM_RFE_Fig5AB.csv"), row.names = FALSE)

draw_panel <- function(yy, ee, ylab, file_base) {
  one <- function() {
    par(mar = c(4.2, 4.6, 1.2, 1.2), mgp = c(2.6, 0.7, 0), las = 1,
        cex.axis = 0.95, cex.lab = 1.05)
    ylim <- range(yy - 1.05 * ee, yy + 1.05 * ee)
    plot(k, yy, type = "n", ylim = ylim, xlab = "Number of targets",
         ylab = ylab, xaxt = "n", bty = "l")
    axis(1, at = k, cex.axis = 0.9)
    arrows(k, yy - ee, k, yy + ee, angle = 90, code = 3, length = 0.03,
           col = "grey45", lwd = 0.9)
    lines(k, yy, col = "grey25", lwd = 0.9)
    points(k, yy, pch = 16, cex = 0.85, col = "black")
    points(MARK_K, yy[MARK_K], pch = 16, cex = 1.05, col = "#E41A1C")
    usr <- par("usr")
    text(usr[2] - 0.03 * diff(usr[1:2]), usr[4] - 0.06 * diff(usr[3:4]),
         sprintf("%d targets: %.3f", MARK_K, yy[MARK_K]),
         adj = c(1, 1), cex = 0.8, col = "#E41A1C")
  }
  tiff(file.path(OUT_DIR, paste0(file_base, ".tif")), width = 3.4, height = 3.0,
       units = "in", res = DPI, type = "cairo", compression = "lzw")
  one(); dev.off()
  pdf(file.path(OUT_DIR, paste0(file_base, ".pdf")), width = 3.4, height = 3.0)
  one(); dev.off()
}
draw_panel(mean_a, sem_a, "5-fold CV accuracy", "Fig5A_SVM_RFE")
draw_panel(mean_e, sem_a, "5-fold CV error",    "Fig5B_SVM_RFE")
cat(sprintf("\nFigure 5A/B: k = %d accuracy = %.3f, error = %.3f\n",
            MARK_K, mean_a[MARK_K], mean_e[MARK_K]))

## ============================================================
## Part 3. Stability selection (200 stratified bootstrap resamples)
## ============================================================
set.seed(SEED)
lasso_hit <- matrix(0, B, p, dimnames = list(NULL, genes))
rf_hit    <- matrix(0, B, p, dimnames = list(NULL, genes))
svm_hit   <- matrix(0, B, p, dimnames = list(NULL, genes))
n_sel     <- matrix(NA_integer_, B, 3,
                    dimnames = list(NULL, c("LASSO", "RF", "SVM_RFE")))

t0 <- Sys.time()
for (b in seq_len(B)) {
  set.seed(SEED + b)
  ii <- stratified_boot(y)
  Xb <- X[ii, , drop = FALSE]
  yb <- droplevels(y[ii])

  sel <- tryCatch({
    folds  <- createFolds(yb, k = 5, list = TRUE)
    foldid <- integer(length(yb))
    for (i in seq_along(folds)) foldid[folds[[i]]] <- i
    fit <- cv.glmnet(Xb, yb, family = "binomial", alpha = 1,
                     foldid = foldid, standardize = TRUE)
    cf  <- as.matrix(coef(fit, s = "lambda.min"))[-1, 1]
    names(cf)[cf != 0]
  }, error = function(e) character(0))
  lasso_hit[b, sel] <- 1

  sel <- tryCatch({
    rf <- randomForest(x = Xb, y = yb, ntree = 500, importance = TRUE)
    m  <- importance(rf, type = 1)
    imp <- if ("MeanDecreaseAccuracy" %in% colnames(m)) m[, "MeanDecreaseAccuracy"] else m[, 1]
    names(imp)[imp >= mean(imp)]
  }, error = function(e) character(0))
  rf_hit[b, sel] <- 1

  sel <- tryCatch(head(rfe_rank(Xb, yb), TOPN), error = function(e) character(0))
  svm_hit[b, sel] <- 1

  n_sel[b, ] <- c(sum(lasso_hit[b, ]), sum(rf_hit[b, ]), sum(svm_hit[b, ]))
  if (b %% 50 == 0)
    cat(sprintf("  bootstrap %3d / %d (%.1f min)\n", b, B,
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

freq <- data.frame(Gene = genes,
                   LASSO = colMeans(lasso_hit),
                   RF    = colMeans(rf_hit),
                   SVM_RFE = colMeans(svm_hit),
                   stringsAsFactors = FALSE)
freq$Mean <- rowMeans(freq[, c("LASSO", "RF", "SVM_RFE")])
freq <- freq[order(-freq$Mean), ]
write.csv(freq, file.path(OUT_DIR, "Stability_frequencies.csv"), row.names = FALSE)
cat("\nSelection frequencies:\n")
print(data.frame(Gene = freq$Gene,
                 LASSO = round(freq$LASSO, 3),
                 RF = round(freq$RF, 3),
                 SVM_RFE = round(freq$SVM_RFE, 3)), row.names = FALSE)
cat(sprintf("\nMean number selected per resample: %s (LASSO / RF / SVM-RFE)\n",
            paste(round(colMeans(n_sel), 2), collapse = " / ")))
cat(sprintf("Chance baseline: %s\n",
            paste(round(colMeans(n_sel) / p, 3), collapse = " / ")))

## ---- selection-frequency plot (Figure S2) ----
mk <- function() {
  par(mar = c(6.2, 4.6, 1.4, 1.0), mgp = c(2.6, 0.7, 0), las = 1,
      cex.axis = 0.85, cex.lab = 1.0)
  m <- rbind(freq$LASSO, freq$RF, freq$SVM_RFE)
  colnames(m) <- freq$Gene
  barplot(m, beside = TRUE, ylim = c(0, 1.05), ylab = "Selection frequency",
          col = c("#4E79A7", "#F28E2B", "#59A14F"), border = NA,
          names.arg = freq$Gene, las = 2, cex.names = 0.8, space = c(0.1, 0.6))
  abline(h = THRESH, lty = 2, lwd = 1.0, col = "grey20")
  legend("topright", legend = c("LASSO", "Random forest", "SVM-RFE"),
         fill = c("#4E79A7", "#F28E2B", "#59A14F"), border = NA,
         bty = "n", cex = 0.85)
}
tiff(file.path(OUT_DIR, "Stability_frequency_plot.tif"), width = 6.5, height = 3.6,
     units = "in", res = DPI, type = "cairo", compression = "lzw")
mk(); dev.off()
pdf(file.path(OUT_DIR, "Stability_frequency_plot.pdf"), width = 6.5, height = 3.6)
mk(); dev.off()

## ============================================================
## Final sets
## ------------------------------------------------------------
## As in the main analysis, stability filtering is applied to the
## targets selected on the full data by each method: a target is
## retained only if it was selected in the primary analysis AND in
## more than half of the bootstrap resamples.
## ============================================================
set.seed(SEED)
folds  <- createFolds(y, k = 5, list = TRUE)
foldid <- integer(length(y))
for (i in seq_along(folds)) foldid[folds[[i]]] <- i
fit_l <- cv.glmnet(X, y, family = "binomial", alpha = 1,
                   foldid = foldid, standardize = TRUE)
cf    <- as.matrix(coef(fit_l, s = "lambda.min"))[-1, 1]
lasso_primary <- names(cf)[cf != 0]

set.seed(SEED)
rf_primary <- {
  rf <- randomForest(x = X, y = y, ntree = 500, importance = TRUE)
  m  <- importance(rf, type = 1)
  imp <- if ("MeanDecreaseAccuracy" %in% colnames(m)) m[, "MeanDecreaseAccuracy"] else m[, 1]
  names(imp)[imp >= mean(imp)]
}

svm_primary <- rank_all[seq_len(TOPN)]

final_set <- function(primary, f) primary[f[primary] > THRESH]
lasso_f <- final_set(lasso_primary, setNames(freq$LASSO, freq$Gene))
rf_f    <- final_set(rf_primary,    setNames(freq$RF,    freq$Gene))
svm_f   <- final_set(svm_primary,   setNames(freq$SVM_RFE, freq$Gene))

allg <- unique(c(lasso_primary, rf_primary, svm_primary))
fs <- data.frame(Gene = allg,
                 Primary = TRUE,
                 LASSO_kept   = allg %in% lasso_f,
                 RF_kept      = allg %in% rf_f,
                 SVM_RFE_kept = allg %in% svm_f)
fs$N_methods <- rowSums(fs[, c("LASSO_kept", "RF_kept", "SVM_RFE_kept")])
fs <- fs[order(-fs$N_methods, fs$Gene), ]
write.csv(fs, file.path(OUT_DIR, "Final_sets.csv"), row.names = FALSE)

cat("\nPrimary selections\n")
cat("  LASSO     :", paste(lasso_primary, collapse = ", "), "\n")
cat("  RF        :", paste(rf_primary, collapse = ", "), "\n")
cat("  SVM-RFE   :", paste(svm_primary, collapse = ", "), "\n")
cat("\nAfter stability filtering (>", THRESH, ")\n", sep = "")
cat("  LASSO     :", paste(lasso_f, collapse = ", "), "\n")
cat("  RF        :", paste(rf_f, collapse = ", "), "\n")
cat("  SVM-RFE   :", paste(svm_f, collapse = ", "), "\n")
cat("\nConsensus of all three methods:",
    paste(Reduce(intersect, list(lasso_f, rf_f, svm_f)), collapse = ", "), "\n")

## ---------------- provenance ----------------
writeLines(capture.output(sessionInfo()),
           file.path(OUT_DIR, "sessionInfo.txt"))
cat("\nDone. Outputs in:", normalizePath(OUT_DIR), "\n")
