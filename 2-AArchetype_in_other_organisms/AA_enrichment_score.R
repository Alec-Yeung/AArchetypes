rm(list = ls())
library(openxlsx)
library(dplyr)

# ============================================
# 批量计算多个物种的 KEGG pathway 氨基酸富集分数
# 输入：每个物种一个 AA composition 表，例如：
#       amj/amj_AA_composition.xlsx
# 输出：每个物种一个 AA enrichment score 表，例如：
#       amj/amj_AA_enrichment_score.xlsx
# ============================================

# ============================================
# 1. 设置要遍历的物种
#    保持和 KEGG_aaseq.R 中 species 的写法一致
# ============================================

species <- c('ath','bsu','cel','dme','eco','mmu','mtu','ptr')

# 20种标准氨基酸
aa_cols <- c("A", "C", "D", "E", "F", "G", "H", "I", "K", "L",
             "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y")

# permutation 次数
n_perm <- 10000

# 固定随机种子，保证结果可重复
set.seed(111)

# ============================================
# 2. 定义函数：对单个物种计算 AA enrichment score
# ============================================

calculate_aa_enrichment_score <- function(org, in_xlsx, out_xlsx, n_perm = 10000) {
  
  cat("\n")
  cat("============================================\n")
  cat("开始处理物种:", org, "\n")
  cat("输入文件:", in_xlsx, "\n")
  cat("输出文件:", out_xlsx, "\n")
  cat("============================================\n")
  
  if (!file.exists(in_xlsx)) {
    cat("找不到输入文件，跳过物种:", org, "\n")
    return(NULL)
  }
  
  # ================================
  # 2.1 读取代谢酶氨基酸比例表
  # ================================
  
  df <- read.xlsx(in_xlsx)
  
  required_cols <- c("Pathway", "Gene", aa_cols)
  missing_cols <- setdiff(required_cols, colnames(df))
  
  if (length(missing_cols) > 0) {
    cat("输入文件缺少必要列，跳过物种:", org, "\n")
    cat("缺少列:", paste(missing_cols, collapse = ", "), "\n")
    return(NULL)
  }
  
  # 确保 20 种氨基酸列是数值型
  df[, aa_cols] <- lapply(df[, aa_cols], as.numeric)
  
  # ================================
  # 2.2 统计每条 pathway 的基因数，并筛选基因数 >= 10 的通路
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
  # 注意：这里同时决定真实 pathway 和随机背景的计算范围
  df_filtered <- df %>%
    filter(Pathway %in% keep_pathways)
  
  cat("原始 pathway 数量：", length(unique(df$Pathway)), "\n")
  cat("保留 pathway 数量：", length(unique(df_filtered$Pathway)), "\n")
  cat("背景代谢酶记录数：", nrow(df_filtered), "\n")
  
  if (nrow(df_filtered) == 0) {
    cat("筛选后没有 pathway，跳过物种:", org, "\n")
    return(NULL)
  }
  
  # ================================
  # 2.3 计算每条 pathway 的真实氨基酸比例
  # ================================
  
  pathway_real <- df_filtered %>%
    group_by(Pathway) %>%
    summarise(
      enzyme_n = n_distinct(Gene),
      across(all_of(aa_cols), ~ mean(.x, na.rm = TRUE)),
      .groups = "drop"
    )
  
  pathways <- pathway_real$Pathway
  
  # 背景：筛选后所有通路中的所有代谢酶
  background_mat <- as.matrix(df_filtered[, aa_cols])
  background_n <- nrow(background_mat)
  
  # ================================
  # 2.4 permutation test
  # ================================
  
  enrichment_result <- data.frame(
    Pathway = pathways,
    matrix(NA, nrow = length(pathways), ncol = length(aa_cols)),
    check.names = FALSE
  )
  
  colnames(enrichment_result) <- c("Pathway", aa_cols)
  
  for (i in seq_along(pathways)) {
    
    pathway_id <- pathways[i]
    
    cat("正在处理 pathway:", pathway_id,
        "  进度:", round(i / length(pathways) * 100, 2), "%\n")
    
    # 当前 pathway 的真实氨基酸比例
    real_values <- unlist(pathway_real[i, aa_cols], use.names = TRUE)
    real_values <- as.numeric(real_values)
    names(real_values) <- aa_cols
    
    # 当前 pathway 的代谢酶数量
    enzyme_n <- pathway_real$enzyme_n[i]
    
    # 保存 n_perm 次随机结果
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
    
    # 富集分数：真实值大于多少比例的随机值
    enrichment_score <- sapply(aa_cols, function(aa) {
      mean(real_values[aa] > null_mat[, aa])
    })
    
    enrichment_result[i, aa_cols] <- enrichment_score
  }
  
  # ================================
  # 2.5 整理真实比例表和 pathway 酶数量表
  # ================================
  
  pathway_real_ratio <- pathway_real[, c("Pathway", aa_cols)]
  pathway_enzyme_n <- pathway_real[, c("Pathway", "enzyme_n")]
  
  # ================================
  # 2.6 输出 xlsx
  # ================================
  
  out_dir <- dirname(out_xlsx)
  if (!dir.exists(out_dir) && out_dir != ".") {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }
  
  write.xlsx(
    list(
      enrichment_score = enrichment_result,
      pathway_real_AA_ratio = pathway_real_ratio,
      pathway_enzyme_number = pathway_enzyme_n
    ),
    file = out_xlsx,
    rowNames = FALSE
  )
  
  cat("物种处理完成:", org, "\n")
  cat("结果已输出到:", out_xlsx, "\n")
  
  return(enrichment_result)
}

# ============================================
# 3. 批量运行所有物种
# ============================================

all_enrichment_result_list <- list()

for (sp in species) {
  
  org <- sp
  
  # 优先读取上一步批量 AA_composition 脚本生成的路径：org/org_AA_composition.xlsx
  in_xlsx_1 <- file.path('Organisms/', org, paste0(org, "_AA_composition.xlsx"))
  
  # 兼容另一种情况：如果 xlsx 直接放在当前目录下，也可以读取
  in_xlsx_2 <- paste0('Organisms/', org, "_AA_composition.xlsx")
  
  if (file.exists(in_xlsx_1)) {
    in_xlsx <- in_xlsx_1
  } else if (file.exists(in_xlsx_2)) {
    in_xlsx <- in_xlsx_2
  } else {
    in_xlsx <- in_xlsx_1
  }
  
  # 输出到对应物种文件夹下
  out_xlsx <- file.path('Organisms/', org, paste0(org, "_AA_enrichment_score.xlsx"))
  
  one_result <- calculate_aa_enrichment_score(
    org = org,
    in_xlsx = in_xlsx,
    out_xlsx = out_xlsx,
    n_perm = n_perm
  )
  
  if (!is.null(one_result)) {
    all_enrichment_result_list[[org]] <- one_result
  }
}

cat("\n全部物种处理完成。\n")
