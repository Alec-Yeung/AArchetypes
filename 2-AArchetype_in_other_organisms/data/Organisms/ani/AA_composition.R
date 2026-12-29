rm(list = ls())
library(openxlsx)

# ================================
# 1. 设置路径
# ================================

# 这里改成存放所有 pathway 文件夹的总目录
# 例如里面有 mbr00010, mbr00020, mbr00030 ...
root_dir <- "KEGG_ani_aaseq/"

# 输出 xlsx 路径
out_xlsx <- "ani_AA_composition.xlsx"

# 研究的20种氨基酸
aa_cols <- c("A", "C", "D", "E", "F", "G", "H", "I", "K", "L",
             "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y")

# ================================
# 2. 获取所有 pathway 文件夹
# ================================

pathway_dirs <- list.dirs(root_dir, recursive = FALSE, full.names = TRUE)

# 保存所有结果
result_list <- list()
idx <- 1

# ================================
# 3. 循环每个 pathway
# ================================

for (pathway_dir in pathway_dirs) {
  
  # pathway id，例如 mbr00010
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
  
  # ================================
  # 4. 循环每个代谢酶 fasta 文件
  # ================================
  
  for (fasta_file in fasta_files) {
    
    lines <- readLines(fasta_file, warn = FALSE)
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
      
      header <- lines[start]
      seq_lines <- lines[(start + 1):end]
      
      # 提取 Gene ID
      # 例如：
      # >mbr:MONBRDRAFT_8499 K01785 ...
      # 提取得到 MONBRDRAFT_8499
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

# ================================
# 5. 合并所有结果
# ================================

final_df <- do.call(rbind, result_list)

# 确保列顺序为 Pathway, Gene, 20种氨基酸
final_df <- final_df[, c("Pathway", "Gene", aa_cols)]

# ================================
# 6. 输出 xlsx
# ================================

write.xlsx(final_df, out_xlsx, rowNames = FALSE)








