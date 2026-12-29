rm(list = ls())
library(openxlsx)
library(dplyr)
library(pheatmap)
library(cluster)
library(tidyr)

setwd("D:/Desktop/AArchetype/Supp_species/cne")
###
enrichment_score <- read.xlsx('cne_AA_enrichment_score_common_KO.xlsx')

aa_cols <- c("A", "C", "D", "E", "F", "G", "H", "I", "K", "L",
             "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y")

###
data_mat <- enrichment_score[, aa_cols]

data_mat[] <- lapply(data_mat, as.numeric)

rownames(data_mat) <- enrichment_score$Pathway

data_mat <- as.matrix(data_mat)

idx <- !is.na(data_mat) & data_mat >= 0.05 & data_mat <= 0.95
data_mat[idx] <- 0.5

ratio_significant <- sum(data_mat != 0.5, na.rm = TRUE) / sum(!is.na(data_mat))
ratio_significant

###
dist_matrix <- dist(data_mat, method = "euclidean")

hc <- hclust(dist_matrix, method = "ward.D2")
k <- 3 # 2,3,4,5...
clusters <- cutree(hc, k = k)

enrichment_score$cluster <- clusters[enrichment_score$Pathway]
write.xlsx(enrichment_score, 'cne_AA_enrichment_score_common_KO.xlsx')

sil <- silhouette(clusters, dist_matrix)
plot(sil, border = NA)
mean_silhouette <- mean(sil[, 3])
mean_silhouette

###
row_annotation <- data.frame(cluster = factor(clusters))
rownames(row_annotation) <- rownames(data_mat)

cluster_colors <- c(
  "1" = "#f57c6e",
  "2" = "#f2b56e",
  "3" = "#fbe79e",
  "4" = "#b9bddc",
  "5" = "#7798c7"
  )
cluster_colors <- list(
  cluster = cluster_colors[levels(row_annotation$cluster)])

P <- pheatmap(
  data_mat,
  annotation_row = row_annotation,
  annotation_colors = cluster_colors,
  annotation_legend = FALSE,
  main = "AA enrichment scores of Cryptococcus deneoformans pathways",
  cluster_rows = hc,
  color = colorRampPalette(c("#9ecafe", "white", "#fecee6"))(100),
  legend = TRUE,
  angle_col = 45,
  fontsize = 17,
  fontsize_row = 15,
  fontsize_col = 15,
  treeheight_col = 20,
  cutree_rows = k,
  annotation_names_row = FALSE,
  border_color = NA,
  show_rownames = FALSE
)

pdf('AA enrichment scores of Cryptococcus deneoformans pathways.pdf',
    width = 9, height = 12)
print(P)
dev.off()





