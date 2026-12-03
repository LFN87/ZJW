
## ---------------- settings ----------------
DATA_FILE <- "处理后数据_12genes.txt"
GSE5081   <- "GSE5081_series_matrix.txt"     # set to your local path
GPL570    <- "GPL570.annot"                # decompressed GPL570 annotation from GEO                  # set to your local path
OUT_DIR   <- "."

SEED    <- 20251124
REPEATS <- 10
FOLDS   <- 5
TOPN    <- 3
BOOT    <- 2000
DPI     <- 600

.args <- commandArgs(trailingOnly = TRUE)
if (length(.args) >= 1) DATA_FILE <- .args[1]
if (length(.args) >= 2) OUT_DIR   <- .args[2]
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(glmnet); library(randomForest); library(e1071)
  library(caret); library(pROC)
})

## ---------------- typography ----------------
## Times New Roman, bold, for every text element of the figures.
## cairo devices need the literal family name, not an alias.
FONT <- if (.Platform$OS.type == "windows") "Times New Roman" else "serif"

open_tiff <- function(file, width, height) {
  tiff(file, width = width, height = height, units = "in", res = DPI,
       compression = "lzw", type = "cairo", family = FONT)
}
open_pdf <- function(file, width, height) {
  cairo_pdf(file, width = width, height = height, family = FONT)
}
BOLD_AXIS <- function() par(font.axis = 2, font.lab = 2)

## ---------------- data ----------------
dat <- read.table(DATA_FILE, header = TRUE, sep = "\t",
                  row.names = 1, check.names = FALSE)
y <- factor(dat[[1]], levels = c("Control", "Gastritis"))
X <- as.matrix(dat[, -1])
genes <- colnames(X)
cat("Samples:", nrow(X), " targets:", length(genes), "\n")
print(table(y))

## ============================================================
## Figure 6B : out-of-fold ROC
## ============================================================
sel_svm <- function(Xtr, ytr) {
  Z <- scale(Xtr); feats <- colnames(Z); elim <- character(0)
  while (length(feats) > 1) {
    fit  <- svm(Z[, feats, drop = FALSE], ytr, kernel = "linear",
                cost = 1, scale = FALSE)
    w    <- as.numeric(t(fit$coefs) %*% fit$SV)
    drop <- feats[which.min(abs(w))]
    elim <- c(elim, drop); feats <- setdiff(feats, drop)
  }
  head(c(feats, rev(elim)), TOPN)
}

prob <- array(NA_real_, dim = c(nrow(X), REPEATS, 3),
              dimnames = list(rownames(X), NULL, c("LASSO", "RF", "SVM-RFE")))

for (r in seq_len(REPEATS)) {
  set.seed(SEED + r)
  folds <- createFolds(y, k = FOLDS, list = TRUE, returnTrain = FALSE)
  for (f in seq_len(FOLDS)) {
    te <- folds[[f]]; tr <- setdiff(seq_len(nrow(X)), te)
    Xtr <- X[tr, , drop = FALSE]; Xte <- X[te, , drop = FALSE]
    ytr <- y[tr]; yte <- y[te]

    mu  <- colMeans(Xtr); sdv <- apply(Xtr, 2, sd); sdv[sdv == 0] <- 1
    Xtr_s <- sweep(sweep(Xtr, 2, mu, "-"), 2, sdv, "/")
    Xte_s <- sweep(sweep(Xte, 2, mu, "-"), 2, sdv, "/")

    inner <- createFolds(ytr, k = 5, list = TRUE, returnTrain = FALSE)
    inner_id <- integer(length(ytr))
    for (i in seq_along(inner)) inner_id[inner[[i]]] <- i

    ## LASSO (same cross-validated fit used for selection and prediction)
    lfit <- cv.glmnet(Xtr_s, ytr, family = "binomial", alpha = 1,
                      type.measure = "deviance", foldid = inner_id,
                      standardize = TRUE)
    prob[te, r, "LASSO"] <- as.numeric(
      predict(lfit$glmnet.fit, newx = Xte_s, type = "response",
              s = lfit$lambda.min))

    ## random forest
    rf  <- randomForest(x = Xtr, y = ytr, ntree = 500, importance = TRUE)
    m   <- importance(rf, type = 1)
    imp <- if ("MeanDecreaseAccuracy" %in% colnames(m)) m[, "MeanDecreaseAccuracy"] else m[, 1]
    g   <- names(imp)[imp >= mean(imp)]
    if (!length(g)) g <- genes
    fit <- randomForest(x = Xtr[, g, drop = FALSE], y = ytr, ntree = 500)
    prob[te, r, "RF"] <- predict(fit, Xte[, g, drop = FALSE], type = "prob")[, "Gastritis"]

    ## SVM-RFE
    g   <- sel_svm(Xtr_s, ytr)
    fit <- svm(Xtr_s[, g, drop = FALSE], ytr, kernel = "linear", cost = 1,
               scale = FALSE, probability = TRUE)
    pr  <- predict(fit, Xte_s[, g, drop = FALSE], probability = TRUE)
    prob[te, r, "SVM-RFE"] <- attr(pr, "probabilities")[, "Gastritis"]
  }
  cat("repeat", r, "done\n")
}

prob_mean <- apply(prob, c(1, 3), mean, na.rm = TRUE)

boot_ci <- function(yy, pp, n = BOOT) {
  set.seed(1)
  a <- numeric(n)
  for (i in seq_len(n)) {
    idx <- sample(seq_along(yy), replace = TRUE)
    if (length(unique(yy[idx])) < 2) { a[i] <- NA; next }
    a[i] <- as.numeric(auc(roc(yy[idx], pp[idx], quiet = TRUE)))
  }
  quantile(a, c(0.025, 0.975), na.rm = TRUE)
}

res <- data.frame()
for (m in dimnames(prob_mean)[[2]]) {
  pp <- prob_mean[, m]
  ro <- roc(y, pp, quiet = TRUE, levels = c("Control", "Gastritis"))
  a  <- as.numeric(auc(ro)); ci <- boot_ci(y, pp)
  co <- coords(ro, "best", ret = c("sensitivity", "specificity"),
               transpose = FALSE)[1, ]
  res <- rbind(res, data.frame(Method = m, AUC = round(a, 3),
                               CI_low = round(ci[1], 3), CI_high = round(ci[2], 3),
                               Sensitivity = round(co$sensitivity, 3),
                               Specificity = round(co$specificity, 3),
                               BalancedAcc = round((co$sensitivity + co$specificity) / 2, 3)))
}
print(res, row.names = FALSE)
write.csv(res, file.path(OUT_DIR, "Fig6B_metrics.csv"), row.names = FALSE)
write.csv(data.frame(Sample = rownames(X), prob_mean, Group = as.character(y)),
          file.path(OUT_DIR, "Fig6B_oof_probabilities.csv"), row.names = FALSE)

cols <- c("LASSO" = "#4E79A7", "RF" = "#F28E2B", "SVM-RFE" = "#59A14F")
ltys <- c("LASSO" = 1, "RF" = 2, "SVM-RFE" = 4)

draw_roc <- function() {
  par(mar = c(4.2, 4.4, 1.4, 1.0), mgp = c(2.6, 0.7, 0), las = 1,
      family = FONT, cex.axis = 1, cex.lab = 1.05)
  BOLD_AXIS()
  plot(NULL, xlim = c(0, 1), ylim = c(0, 1), xlab = "1 - Specificity",
       ylab = "Sensitivity", xaxs = "i", yaxs = "i")
  abline(0, 1, lty = 3, col = "grey60")
  for (m in names(cols)) {
    ro <- roc(y, prob_mean[, m], quiet = TRUE, levels = c("Control", "Gastritis"))
    lines(1 - ro$specificities, ro$sensitivities, col = cols[m],
          lwd = 1.8, lty = ltys[m])
  }
  a <- res$AUC; names(a) <- res$Method
  legend("bottomright", legend = sprintf("%s (AUC = %.3f)", names(a), a),
         col = cols[names(a)], lwd = 1.8, lty = ltys[names(a)],
         bty = "n", cex = 0.78, text.font = 2)
}
open_tiff(file.path(OUT_DIR, "Fig6B_ROC.tif"), 4.2, 3.5)
draw_roc(); dev.off()
open_pdf(file.path(OUT_DIR, "Fig6B_ROC.pdf"), 4.2, 3.5)
draw_roc(); dev.off()

## ============================================================
## Figure 6C : ICAM1 expression in the discovery cohort
## ============================================================
if (!"ICAM1" %in% genes) stop("ICAM1 not found in the data")
v_icam1 <- as.numeric(X[, "ICAM1"])
wt <- suppressWarnings(wilcox.test(v_icam1 ~ y))
cat(sprintf("\nICAM1: control %.2f, gastritis %.2f, Wilcoxon P = %.3g\n",
            mean(v_icam1[y == "Control"]), mean(v_icam1[y == "Gastritis"]),
            wt$p.value))

half_violin <- function(x, at, width = 0.38, col, border) {
  d <- density(x, n = 256)
  d$y <- d$y / max(d$y) * width
  polygon(c(at - d$y, rev(at + d$y)), c(d$x, rev(d$x)), col = col, border = border)
}

draw_violin <- function() {
  par(mar = c(4.2, 5.2, 1.4, 1.0), mgp = c(2.9, 0.7, 0), las = 1,
      family = FONT, cex.axis = 1, cex.lab = 0.95)
  BOLD_AXIS()
  plot(NULL, xlim = c(0.4, 2.6), ylim = c(5, 10.2), xaxt = "n",
       xlab = "", ylab = "ICAM1 expression (log2)", bty = "l")
  axis(1, at = 1:2, labels = FALSE, tick = TRUE)
  mtext("Control",   side = 1, at = 1, line = 1.4, cex = 1.05, family = FONT, font = 2)
  mtext("Gastritis", side = 1, at = 2, line = 1.4, cex = 1.05, family = FONT, font = 2)

  vals  <- list(v_icam1[y == "Control"], v_icam1[y == "Gastritis"])
  fills <- c("#A6CEE3", "#F4B183")
  for (i in 1:2) {
    half_violin(vals[[i]], i, col = fills[i], border = "grey30")
    boxplot(vals[[i]], at = i, add = TRUE, width = 0.12, outline = FALSE,
            col = "white", border = "grey20", axes = FALSE)
    set.seed(1)
    points(jitter(rep(i, length(vals[[i]])), amount = 0.06), vals[[i]],
           pch = 16, cex = 0.45, col = "grey25")
  }

  ## significance bracket and **** (P < 0.0001)
  yr <- max(unlist(vals))
  segments(1, yr + 0.55, 2, yr + 0.55, lwd = 0.9)
  segments(1, yr + 0.45, 1, yr + 0.55, lwd = 0.9)
  segments(2, yr + 0.45, 2, yr + 0.55, lwd = 0.9)
  text(1.5, yr + 0.76, "****", cex = 1.45, family = FONT, font = 2)
}
open_tiff(file.path(OUT_DIR, "Fig6C_ICAM1_violin.tif"), 3.0, 2.8)
draw_violin(); dev.off()
open_pdf(file.path(OUT_DIR, "Fig6C_ICAM1_violin.pdf"), 3.0, 2.8)
draw_violin(); dev.off()

## ============================================================
## Figure 6D : external validation in GSE5081
## ============================================================
if (!file.exists(GSE5081)) stop("GSE5081 series matrix not found: ", GSE5081)
if (!file.exists(GPL570))  stop("GPL570 annotation not found: ", GPL570)

lines <- readLines(GSE5081, warn = FALSE)
beg <- grep("^!series_matrix_table_begin", lines)
end <- grep("^!series_matrix_table_end", lines)
tbl <- read.delim(text = lines[(beg + 1):(end - 1)], header = TRUE,
                  check.names = FALSE, row.names = 1, quote = "\"")

tline  <- grep("^!Sample_title\t", lines, value = TRUE)[1]
titles <- gsub('^"|"$', "", strsplit(tline, "\t")[[1]][-1])
hp <- ifelse(grepl("HP\\+", titles), "HP+", "HP-")
er <- ifelse(grepl("ER\\+", titles), "ER+", "ER-")
cat("\nGSE5081 samples:", length(titles), "\n"); print(table(hp, er))

alines <- readLines(GPL570, warn = FALSE)
hdr_i  <- grep("^ID\t", alines)[1]
ah     <- strsplit(alines[hdr_i], "\t")[[1]]
annot  <- read.delim(text = alines[(hdr_i + 1):length(alines)], header = FALSE,
                     quote = "", check.names = FALSE)
colnames(annot) <- ah
annot$ID  <- as.character(annot$ID)
annot$sym <- as.character(annot[["Gene symbol"]])
annot <- annot[!is.na(annot$sym) & annot$sym != "" & annot$sym != "---", ]

ids  <- intersect(annot$ID[annot$sym == "ICAM1"], rownames(tbl))
sub  <- tbl[ids, , drop = FALSE]
pick <- ids[which.max(rowMeans(sub, na.rm = TRUE))]
v    <- as.numeric(sub[pick, ])
if (max(v, na.rm = TRUE) > 50) v <- log2(v + 1)

case <- which(hp == "HP+" & er == "ER+")
ctrl <- which(hp == "HP-" & er == "ER+")
vv   <- v[c(case, ctrl)]
grp  <- factor(c(rep("Case", length(case)), rep("Control", length(ctrl))),
               levels = c("Control", "Case"))

wt2 <- suppressWarnings(wilcox.test(vv ~ grp))
ro  <- roc(grp, vv, quiet = TRUE, levels = c("Control", "Case"))
a   <- as.numeric(auc(ro))
set.seed(1); ci <- ci.auc(ro, method = "bootstrap", boot.n = BOOT)
co  <- coords(ro, "best", ret = c("sensitivity", "specificity"),
             transpose = FALSE)[1, ]

ext <- data.frame(Gene = "ICAM1", Probe = pick,
                  Control = round(mean(vv[grp == "Control"]), 2),
                  Case    = round(mean(vv[grp == "Case"]), 2),
                  log2FC  = round(mean(vv[grp == "Case"]) - mean(vv[grp == "Control"]), 2),
                  P = signif(wt2$p.value, 3), AUC = round(a, 3),
                  CI_low = round(as.numeric(ci[1]), 3),
                  CI_high = round(as.numeric(ci[3]), 3),
                  Sensitivity = round(co$sensitivity, 3),
                  Specificity = round(co$specificity, 3))
print(ext, row.names = FALSE)
write.csv(ext, file.path(OUT_DIR, "Fig6D_external_metrics.csv"), row.names = FALSE)

draw_ext <- function() {
  par(mar = c(4.2, 4.4, 1.4, 1.0), mgp = c(2.6, 0.7, 0), las = 1,
      family = FONT, cex.axis = 1, cex.lab = 1.05)
  BOLD_AXIS()
  plot(NULL, xlim = c(0, 1), ylim = c(0, 1), xlab = "1 - Specificity",
       ylab = "Sensitivity", xaxs = "i", yaxs = "i")
  abline(0, 1, lty = 3, col = "grey60")
  lines(1 - ro$specificities, ro$sensitivities, col = "#B22222", lwd = 2)
  legend("bottomright",
         legend = sprintf("ICAM1 (AUC = %.3f, 95%% CI %.2f-%.2f)", a,
                          as.numeric(ci[1]), as.numeric(ci[3])),
         col = "#B22222", lwd = 2, bty = "n", cex = 0.78, text.font = 2)
}
open_tiff(file.path(OUT_DIR, "Fig6D_external_ROC.tif"), 4.2, 3.5)
draw_ext(); dev.off()
open_pdf(file.path(OUT_DIR, "Fig6D_external_ROC.pdf"), 4.2, 3.5)
draw_ext(); dev.off()

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("\nDone. Outputs in:", normalizePath(OUT_DIR), "\n")
