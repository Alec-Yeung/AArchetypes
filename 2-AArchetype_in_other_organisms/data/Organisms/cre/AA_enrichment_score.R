rm(list = ls())
library(openxlsx)
library(dplyr)

# ================================
# 1. 设置输入输出路径
# ================================

in_xlsx <- "cre_AA_composition.xlsx"

out_xlsx <- "cre_AA_enrichment_score.xlsx"

# 20种氨基酸
aa_cols <- c("A", "C", "D", "E", "F", "G", "H", "I", "K", "L",
             "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y")

# permutation次数
n_perm <- 10000

set.seed(111)

# ================================
# 2. 读取代谢酶氨基酸比例表
# ================================

df <- read.xlsx(in_xlsx)

# 确保20种氨基酸列是数值型
df[, aa_cols] <- lapply(df[, aa_cols], as.numeric)

# ================================
# 3. 统计每条 pathway 的基因数目，并筛选基因数 >= 10 的通路
# ================================

pathway_gene_number <- df %>%
  group_by(Pathway) %>%
  summarise(
    enzyme_n = n_distinct(Gene),
    .groups = "drop"
  )

keep_pathways <- pathway_gene_number %>%
  filter(enzyme_n >= 10) %>%
  pull(Pathway)

# 只保留基因数 >= 10 的 pathway
# 注意：这一步同时决定后面的背景和计算范围
df_filtered <- df %>%
  filter(Pathway %in% keep_pathways)

cat("原始 pathway 数量：", length(unique(df$Pathway)), "\n")
cat("保留 pathway 数量：", length(unique(df_filtered$Pathway)), "\n")
cat("背景代谢酶记录数：", nrow(df_filtered), "\n")

# ================================
# 4. 计算每条 pathway 的真实氨基酸比例
# ================================

pathway_real <- df %>%
  group_by(Pathway) %>%
  summarise(
    enzyme_n = n(),
    across(all_of(aa_cols), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

# 所有 pathway 名称
pathways <- pathway_real$Pathway

# 背景：所有通路中的所有代谢酶
background_mat <- as.matrix(df[, aa_cols])
background_n <- nrow(background_mat)

# ================================
# 5. permutation test
# ================================

enrichment_result <- data.frame(
  Pathway = pathways,
  matrix(NA, nrow = length(pathways), ncol = length(aa_cols))
)

colnames(enrichment_result) <- c("Pathway", aa_cols)

for (i in seq_along(pathways)) {
  
  pathway_id <- pathways[i]
  
  cat("正在处理 pathway:", pathway_id,
      "  进度:", round(i / length(pathways) * 100, 2), "%\n")
  
  # 当前 pathway 的真实氨基酸比例
  real_values <- as.numeric(pathway_real[i, aa_cols])
  names(real_values) <- aa_cols
  
  # 当前 pathway 的代谢酶数量
  enzyme_n <- pathway_real$enzyme_n[i]
  
  # 保存10000次随机结果
  null_mat <- matrix(
    NA,
    nrow = n_perm,
    ncol = length(aa_cols)
  )
  
  colnames(null_mat) <- aa_cols
  
  for (j in seq_len(n_perm)) {
    
    # 从背景代谢酶中有放回抽样
    sampled_index <- sample(
      x = seq_len(background_n),
      size = enzyme_n,
      replace = TRUE
    )
    
    sampled_mat <- background_mat[sampled_index, , drop = FALSE]
    
    # 计算这一次随机抽样得到的虚拟 pathway 氨基酸比例
    null_mat[j, ] <- colMeans(sampled_mat, na.rm = TRUE)
  }
  
  # 计算富集分数：
  # 真实值大于多少比例的随机值
  enrichment_score <- sapply(aa_cols, function(aa) {
    mean(real_values[aa] > null_mat[, aa])
  })
  
  enrichment_result[i, aa_cols] <- enrichment_score
}

# ================================
# 6. 整理真实比例表
# ================================

pathway_real_ratio <- pathway_real[, c("Pathway", aa_cols)]

pathway_enzyme_n <- pathway_real[, c("Pathway", "enzyme_n")]

# ================================
# 7. 输出结果
# ================================

write.xlsx(
  list(
    enrichment_score = enrichment_result,
    pathway_real_AA_ratio = pathway_real_ratio,
    pathway_enzyme_number = pathway_enzyme_n
  ),
  file = out_xlsx,
  rowNames = FALSE
)




