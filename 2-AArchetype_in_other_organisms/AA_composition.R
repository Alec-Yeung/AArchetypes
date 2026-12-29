rm(list = ls())
library(openxlsx)

# ============================================
# 批量统计多个物种 KEGG 氨基酸序列的 AA composition
# 输入目录结构需与 KEGG_aaseq.R 的输出一致，例如：
#   amj/KEGG_amj_aaseq/amj00010/xxx.txt
# 输出：
#   每个物种生成一个 org_AA_composition.xlsx
# ============================================

# ============================================
# 1. 设置要遍历的物种
#    这里建议和 KEGG_aaseq.R 里的 species 保持一致
# ============================================

species <- c('ath','bsu','cel','dme','eco','mmu','mtu','ptr')
# 'aqu','cci','pti','tsc','ptrc','gga',
# 'dre','rtp','carb','ccz','xla','tgu',
# 'dmk','ape','phu','det','syn','mmy',
# 'bba','hpy','ctr','ade','bbu','gsu',
# 'ote','dra','tma','tai','mja','tac',
# 'neq','oyw','nmr','lak','lgi','smm',
# 'amj','pss','dha','cne','ecu','sot'

# 研究的20种标准氨基酸
aa_cols <- c("A", "C", "D", "E", "F", "G", "H", "I", "K", "L",
             "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y")

# ============================================
# 2. 定义函数：对单个物种计算 AA composition
# ============================================

calculate_aa_composition <- function(org, root_dir, out_xlsx) {
  
  cat("\n")
  cat("============================================\n")
  cat("开始处理物种:", org, "\n")
  cat("输入路径:", root_dir, "\n")
  cat("输出文件:", out_xlsx, "\n")
  cat("============================================\n")
  
  # 如果该物种的 KEGG_aaseq 文件夹不存在，直接跳过
  if (!dir.exists(root_dir)) {
    cat("输入路径不存在，跳过物种:", org, "\n")
    return(NULL)
  }
  
  # 获取所有 pathway 文件夹
  pathway_dirs <- list.dirs(root_dir, recursive = FALSE, full.names = TRUE)
  
  if (length(pathway_dirs) == 0) {
    cat("该物种没有找到 pathway 文件夹，跳过:", org, "\n")
    return(NULL)
  }
  
  # 保存所有结果
  result_list <- list()
  idx <- 1
  
  # ============================================
  # 3. 循环每个 pathway
  # ============================================
  
  for (pathway_dir in pathway_dirs) {
    
    pathway_id <- basename(pathway_dir)
    cat("正在处理 pathway:", pathway_id, "\n")
    
    # 获取该 pathway 文件夹下所有 txt/fasta 文件
    fasta_files <- list.files(
      pathway_dir,
      pattern = "\\.(txt|fa|fasta)$",
      full.names = TRUE,
      ignore.case = TRUE
    )
    
    if (length(fasta_files) == 0) {
      cat("  没有找到 fasta/txt 文件，跳过\n")
      next
    }
    
    # ============================================
    # 4. 循环每个代谢酶 fasta/txt 文件
    # ============================================
    
    for (fasta_file in fasta_files) {
      
      lines <- tryCatch(
        readLines(fasta_file, warn = FALSE),
        error = function(e) {
          cat("  读取文件失败:", fasta_file, "\n")
          cat("  错误信息:", conditionMessage(e), "\n")
          return(character(0))
        }
      )
      
      lines <- trimws(lines)
      lines <- lines[lines != ""]
      
      if (length(lines) == 0) next
      
      # 找到 header 行
      header_idx <- grep("^>", lines)
      
      if (length(header_idx) == 0) next
      
      # 一个文件里可能有多个 fasta，这里也可以处理
      for (i in seq_along(header_idx)) {
        
        start <- header_idx[i]
        end <- ifelse(i < length(header_idx), header_idx[i + 1] - 1, length(lines))
        
        # 如果 header 后面没有序列行，跳过
        if (end <= start) next
        
        header <- lines[start]
        seq_lines <- lines[(start + 1):end]
        
        # 提取 Gene ID
        # 例如：>amj:xxx K01785 ...
        # 提取得到 xxx
        first_part <- strsplit(sub("^>", "", header), "\\s+")[[1]][1]
        gene_id <- sub("^[^:]+:", "", first_part)
        
        # 合并氨基酸序列
        seq <- paste(seq_lines, collapse = "")
        seq <- toupper(seq)
        
        # 拆成单个字符
        aa_vec <- strsplit(seq, "")[[1]]
        
        # 只保留20种标准氨基酸
        aa_vec <- aa_vec[aa_vec %in% aa_cols]
        
        # 如果没有有效氨基酸，跳过
        if (length(aa_vec) == 0) next
        
        # 统计20种氨基酸数量
        aa_count <- table(factor(aa_vec, levels = aa_cols))
        
        # 转成比例
        aa_ratio <- as.numeric(aa_count) / sum(aa_count)
        names(aa_ratio) <- aa_cols
        
        # 保存一行结果
        one_row <- data.frame(
          Pathway = pathway_id,
          Gene = gene_id,
          t(aa_ratio),
          check.names = FALSE
        )
        
        result_list[[idx]] <- one_row
        idx <- idx + 1
      }
    }
  }
  
  # ============================================
  # 5. 合并当前物种的所有结果，生成 final_df
  # ============================================
  
  if (length(result_list) == 0) {
    cat("该物种没有得到有效 AA composition，跳过输出:", org, "\n")
    return(NULL)
  }
  
  final_df <- do.call(rbind, result_list)
  
  # 确保列顺序为 Pathway, Gene, 20种氨基酸
  final_df <- final_df[, c("Pathway", "Gene", aa_cols)]
  
  # ============================================
  # 6. 输出当前物种的 xlsx
  # ============================================
  
  # 如果输出目录不存在，则创建
  out_dir <- dirname(out_xlsx)
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }
  
  write.xlsx(final_df, out_xlsx, rowNames = FALSE)
  
  cat("物种处理完成:", org, "\n")
  cat("输出完成:", out_xlsx, "\n")
  cat("final_df 行数:", nrow(final_df), "\n")
  
  return(final_df)
}

# ============================================
# 3. 批量运行所有物种
# ============================================

all_final_df_list <- list()

for (sp in species) {
  
  org <- sp
  
  # 这里的路径结构与 KEGG_aaseq.R 保持一致：
  # out_dir <- file.path(org, paste0("KEGG_", org, "_aaseq"))
  root_dir <- file.path('Organisms/', org, paste0("KEGG_", org, "_aaseq"))
  
  # 每个物种单独输出一个 xlsx，放在对应物种文件夹下
  out_xlsx <- file.path('Organisms/', org, paste0(org, "_AA_composition.xlsx"))
  
  final_df <- calculate_aa_composition(
    org = org,
    root_dir = root_dir,
    out_xlsx = out_xlsx
  )
  
  if (!is.null(final_df)) {
    all_final_df_list[[org]] <- final_df
  }
}

cat("\n全部物种处理完成。\n")

# 如果你之后想取某个物种的 final_df，例如：
# all_final_df_list[["amj"]]
