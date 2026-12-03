
# install.packages("igraph")
# ============================================================

suppressPackageStartupMessages(library(igraph))

EDGE_FILE <- "F:/"
OUT_DIR   <- "F:/"
SCORE_CUT <- 0.4

GENES <- c("ALOX5", "BCL2", "CD40LG", "CXCL2", "CYP3A4", "EGFR",
           "ICAM1", "IL2RA", "IL6", "MMP9", "NOS2", "TNF")

edges <- read.delim(EDGE_FILE, header = TRUE, check.names = FALSE)
names(edges)[1] <- "node1"

edges <- edges[edges$combined_score >= SCORE_CUT, c("node1", "node2", "combined_score")]
g <- graph_from_data_frame(edges, directed = FALSE)

# 保证 12 个基因都在（即使有孤立点）
miss <- setdiff(GENES, V(g)$name)
if (length(miss)) g <- add_vertices(g, length(miss), name = miss)

deg  <- degree(g)
str  <- strength(g, weights = E(g)$combined_score)
betw <- betweenness(g, directed = FALSE, normalized = TRUE)
clo  <- closeness(g, normalized = TRUE)
clu  <- transitivity(g, type = "local")
clu[is.na(clu)] <- 0

tab <- data.frame(
  Gene        = V(g)$name,
  Degree      = as.integer(deg),
  Strength    = round(as.numeric(str), 3),
  Betweenness = round(as.numeric(betw), 4),
  Closeness   = round(as.numeric(clo), 4),
  Clustering  = round(as.numeric(clu), 3)
)
tab <- tab[order(-tab$Degree, -tab$Betweenness, -tab$Closeness), ]

write.csv(tab, file.path(OUT_DIR, "PPI_topology_R.csv"), row.names = FALSE, fileEncoding = "UTF-8")
print(tab, row.names = FALSE)

cat("\n--- ICAM1 排名 ---\n")
for (col in c("Degree", "Betweenness", "Closeness")) {
  r <- rank(-tab[[col]], ties.method = "min")
  cat(sprintf("%-12s %d / %d\n", col, r[tab$Gene == "ICAM1"], nrow(tab)))
}

cat("\n--- 网络层面 ---\n")
cat("nodes:", vcount(g), " edges:", ecount(g),
    " density:", round(edge_density(g), 4),
    " global transitivity:", round(transitivity(g, type = "global"), 4),
    " mean local clustering:", round(mean(clu), 4), "\n")
