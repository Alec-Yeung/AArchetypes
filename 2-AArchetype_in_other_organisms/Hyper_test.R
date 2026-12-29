rm(list = ls())
library(openxlsx)
library(dplyr)
library(stringr)
library(tidyr)

setwd("D:/Desktop/AArchetype/Supp_organisms")

# ============================================
# 批量对多个物种做 pathway functional category 的超几何检验
#
# 输入：
#   1. 当前目录下：KEGG_pathway_category.xlsx
#   2. 每个物种的 AA enrichment score 文件，默认优先读取：
#        org/org_AA_enrichment_score.xlsx
#      如果不存在，则尝试读取：
#        org_AA_enrichment_score.xlsx
#
# 输出：
#   1. 每个物种文件夹下：
#        org/Hyper_test.xlsx
#   2. 当前目录下：
#        Max_min_p_value.xlsx
#      其中包含两列：
#        species
#        max-min p value
# ============================================


# ============================================
# 1. 设置要遍历的物种
# ============================================

species <- c('ath','bsu','cel','dme','eco','mmu','mtu','ptr', 'sce')

# ============================================
# 2. 读取 KEGG pathway category 映射表
# ============================================

category_file <- "KEGG_pathway_category.xlsx"

if (!file.exists(category_file)) {
  stop("没有找到 KEGG_pathway_category.xlsx，请确认它在当前工作目录下。")
}

KEGG_pathway_category <- read.xlsx(category_file)

required_category_cols <- c("pathway_number", "functional_category")
missing_category_cols <- setdiff(required_category_cols, colnames(KEGG_pathway_category))

if (length(missing_category_cols) > 0) {
  stop(
    "KEGG_pathway_category.xlsx 缺少这些列：",
    paste(missing_category_cols, collapse = ", ")
  )
}

category_map <- KEGG_pathway_category %>%
  mutate(
    pathway_number = str_pad(
      as.character(pathway_number),
      width = 5,
      side = "left",
      pad = "0"
    )
  ) %>%
  dplyr::select(pathway_number, functional_category) %>%
  distinct(pathway_number, .keep_all = TRUE)


# ============================================
# 3. 定义函数：查找单个物种的 AA_enrichment_score 文件
# ============================================

find_enrichment_file <- function(org,
                                 organisms_dir = "Organisms") {
  
  file_path <- file.path(
    organisms_dir,
    org,
    paste0(org, "_AA_enrichment_score.xlsx")
  )
  
  if (!file.exists(file_path)) {
    return(NA_character_)
  }
  
  return(file_path)
}

# ============================================
# 4. 定义函数：对单个物种做超几何检验
# ============================================

run_hyper_test_for_one_species <- function(org,
                                           category_map,
                                           organisms_dir = "Organisms") {
  
  cat("\n")
  cat("============================================\n")
  cat("开始处理物种:", org, "\n")
  cat("============================================\n")
  
  # 该物种目录：
  org_dir <- file.path(organisms_dir, org)
  
  # 查找输入文件
  in_xlsx <- find_enrichment_file(
    org = org,
    organisms_dir = organisms_dir
  )
  
  if (is.na(in_xlsx)) {
    cat(
      "没有找到该物种的 AA enrichment score 文件，跳过:",
      org,
      "\n"
    )
    
    cat(
      "尝试查找的主要路径:",
      file.path(
        organisms_dir,
        org,
        paste0(org, "_AA_enrichment_score.xlsx")
      ),
      "\n"
    )
    
    return(NULL)
  }
  
  cat("输入文件:", in_xlsx, "\n")
  
  # 如果文件有多个 sheet，优先读取 enrichment_score
  sheet_names <- getSheetNames(in_xlsx)
  
  if ("enrichment_score" %in% sheet_names) {
    
    AA_enrichment_score <- read.xlsx(
      in_xlsx,
      sheet = "enrichment_score"
    )
    
  } else {
    
    AA_enrichment_score <- read.xlsx(
      in_xlsx,
      sheet = 1
    )
  }
  
  required_cols <- c(
    "Pathway",
    "cluster"
  )
  
  missing_cols <- setdiff(
    required_cols,
    colnames(AA_enrichment_score)
  )
  
  if (length(missing_cols) > 0) {
    
    cat(
      "文件缺少这些列，无法进行超几何检验，跳过:",
      paste(missing_cols, collapse = ", "),
      "\n"
    )
    
    return(NULL)
  }
  
  AA_enrichment_score <- AA_enrichment_score %>%
    mutate(
      pathway_number = str_extract(
        Pathway,
        "\\d{5}"
      )
    ) %>%
    left_join(
      category_map,
      by = "pathway_number"
    ) %>%
    relocate(
      pathway_number,
      functional_category,
      .after = Pathway
    )
  
  pathway_for_hyper <- AA_enrichment_score %>%
    dplyr::select(
      Pathway,
      pathway_number,
      functional_category,
      cluster
    ) %>%
    distinct(
      Pathway,
      .keep_all = TRUE
    ) %>%
    filter(
      !is.na(functional_category),
      !is.na(cluster)
    )
  
  if (nrow(pathway_for_hyper) == 0) {
    
    cat(
      "没有可用于超几何检验的 pathway，跳过:",
      org,
      "\n"
    )
    
    return(NULL)
  }
  
  # 总 pathway 数
  N <- n_distinct(
    pathway_for_hyper$Pathway
  )
  
  # 每个 cluster 中的 pathway 数量
  cluster_size <- pathway_for_hyper %>%
    count(
      cluster,
      name = "cluster_n"
    )
  
  # 每个 functional_category 在总体中的 pathway 数量
  category_size <- pathway_for_hyper %>%
    count(
      functional_category,
      name = "K"
    )
  
  # 每个 cluster 中，每个 functional_category
  # 实际出现的 pathway 数量
  observed <- pathway_for_hyper %>%
    count(
      cluster,
      functional_category,
      name = "k"
    )
  
  # 计算超几何检验
  hyper_result <- expand_grid(
    cluster = sort(
      unique(pathway_for_hyper$cluster)
    ),
    functional_category = sort(
      unique(pathway_for_hyper$functional_category)
    )
  ) %>%
    left_join(
      observed,
      by = c(
        "cluster",
        "functional_category"
      )
    ) %>%
    mutate(
      k = replace_na(k, 0)
    ) %>%
    left_join(
      cluster_size,
      by = "cluster"
    ) %>%
    left_join(
      category_size,
      by = "functional_category"
    ) %>%
    mutate(
      N = N,
      
      p_value = phyper(
        q = k - 1,
        m = K,
        n = N - K,
        k = cluster_n,
        lower.tail = FALSE
      ),
      
      enrichment_ratio =
        (k / cluster_n) / (K / N),
      
      p_adj = p.adjust(
        p_value,
        method = "BH"
      )
    ) %>%
    arrange(
      cluster,
      p_value
    )
  
  # 输出目录：
  # Organisms/<org>/
  out_dir <- org_dir
  
  dir.create(
    out_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  # 输出文件：
  # Organisms/<org>/Hyper_test.xlsx
  out_xlsx <- file.path(
    out_dir,
    "Hyper_test.xlsx"
  )
  
  write.xlsx(
    hyper_result,
    file = out_xlsx,
    rowNames = FALSE
  )
  
  cat("输出文件:", out_xlsx, "\n")
  
  # 每个 cluster 中取最小 p value
  cluster_min_p <- hyper_result %>%
    group_by(cluster) %>%
    summarise(
      min_p_value = min(
        p_value,
        na.rm = TRUE
      ),
      .groups = "drop"
    )
  
  # 在各 cluster 的最小 p value 中取最大值
  max_min_p_value <- max(
    cluster_min_p$min_p_value,
    na.rm = TRUE
  )
  
  max_min_row <- data.frame(
    species = org,
    `max-min p value` = max_min_p_value,
    check.names = FALSE
  )
  
  cat(
    "该物种 max-min p value:",
    max_min_p_value,
    "\n"
  )
  
  cat(
    "物种处理完成:",
    org,
    "\n"
  )
  
  return(max_min_row)
}

# ============================================
# 5. 批量运行所有物种
# ============================================

max_min_result_list <- list()
idx <- 1

for (sp in species) {

  one_result <- run_hyper_test_for_one_species(
    org = sp,
    category_map = category_map
  )

  if (!is.null(one_result)) {
    max_min_result_list[[idx]] <- one_result
    idx <- idx + 1
  }
}


# ============================================
# 6. 输出总表 Max_min_p_value.xlsx
# ============================================

if (length(max_min_result_list) > 0) {

  Max_min_p_value <- do.call(rbind, max_min_result_list)

  write.xlsx(
    Max_min_p_value,
    file = "Max_min_p_value.xlsx",
    rowNames = FALSE
  )

  cat("\n全部物种处理完成。\n")
  cat("总表输出文件: Max_min_p_value.xlsx\n")

} else {

  cat("\n没有任何物种成功生成结果，因此没有输出 Max_min_p_value.xlsx。\n")
}
