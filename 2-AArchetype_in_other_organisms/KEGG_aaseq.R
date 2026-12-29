rm(list = ls())

# ============================================
# 批量下载 KEGG 中多个物种的代谢通路蛋白序列
# 通路范围：00010 到 01250
# 输出：每个物种一个总文件夹，每个 pathway 一个文件夹，每个 gene 一个 txt 序列文件
# ============================================


# ============================================
# 1. 设置要遍历的物种
# ============================================

species <- c("amj","pss","dha","cne","ecu","sot")

# ============================================
# 2. 定义函数：对单个物种下载 KEGG 氨基酸序列
# ============================================

download_kegg_aaseq <- function(org, out_dir) {
  
  cat("\n")
  cat("============================================\n")
  cat("开始处理物种:", org, "\n")
  cat("输出路径:", out_dir, "\n")
  cat("============================================\n")
  
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  # 读取所有 KEGG pathway
  pathway_url <- paste0("https://rest.kegg.jp/list/pathway/", org)
  
  pathway_lines <- tryCatch(
    readLines(pathway_url, warn = FALSE),
    error = function(e) {
      cat("读取 pathway 失败:", org, "\n")
      cat("错误信息:", conditionMessage(e), "\n")
      return(character(0))
    }
  )
  
  if (length(pathway_lines) == 0) {
    cat("该物种没有读取到 pathway，跳过:", org, "\n")
    return(NULL)
  }
  
  # 整理 pathway 信息
  pathway_df <- data.frame(
    raw = pathway_lines,
    stringsAsFactors = FALSE
  )
  
  pathway_df$pathway_entry <- sub("\t.*$", "", pathway_df$raw)
  pathway_df$pathway_name  <- sub("^.*\t", "", pathway_df$raw)
  
  # 去掉 path: 前缀
  pathway_df$pathway_id <- sub("^path:", "", pathway_df$pathway_entry)
  
  # 提取数字部分
  pathway_df$pathway_num <- as.integer(sub(paste0("^", org), "", pathway_df$pathway_id))
  
  # 筛选 00010 到 01250 范围内的 pathway
  pathway_df <- pathway_df[
    pathway_df$pathway_num >= 10 & pathway_df$pathway_num <= 1250,
  ]
  
  # 去掉 pathway_name 中包含 "Metabolic pathways" 的通路
  pathway_df <- pathway_df[
    !grepl("Metabolic pathways", pathway_df$pathway_name),
  ]
  
  if (nrow(pathway_df) == 0) {
    cat("筛选后没有 pathway，跳过:", org, "\n")
    return(NULL)
  }
  
  # 准备记录下载情况
  download_log <- data.frame(
    org = character(),
    pathway_id = character(),
    gene_id = character(),
    status = character(),
    file = character(),
    stringsAsFactors = FALSE
  )
  
  # 循环每一个 pathway
  for (i in seq_len(nrow(pathway_df))) {
    
    pathway_id <- pathway_df$pathway_id[i]
    cat("正在处理 pathway:", pathway_id, "\n")
    
    # 为每个 pathway 创建一个文件夹
    pathway_dir <- file.path(out_dir, pathway_id)
    dir.create(pathway_dir, recursive = TRUE, showWarnings = FALSE)
    
    # 获取该 pathway 下的所有基因
    link_url <- paste0(
      "https://rest.kegg.jp/link/",
      org,
      "/path:",
      pathway_id
    )
    
    link_lines <- tryCatch(
      readLines(link_url, warn = FALSE),
      error = function(e) character(0)
    )
    
    # 如果该 pathway 没有基因，跳过
    if (length(link_lines) == 0) {
      cat("  没有找到基因，跳过\n")
      next
    }
    
    # link 结果格式一般是：
    # path:tgu00010    tgu:xxxx
    gene_ids <- sub("^.*\t", "", link_lines)
    gene_ids <- unique(gene_ids)
    
    # 下载每个基因的氨基酸序列
    for (gene_id in gene_ids) {
      
      # gene_id 形如 tgu:xxxx
      gene_name <- sub(paste0("^", org, ":"), "", gene_id)
      outfile <- file.path(pathway_dir, paste0(gene_name, ".txt"))
      
      # 如果已经下载过，就跳过
      if (file.exists(outfile)) {
        download_log <- rbind(
          download_log,
          data.frame(
            org = org,
            pathway_id = pathway_id,
            gene_id = gene_id,
            status = "already_exists",
            file = outfile,
            stringsAsFactors = FALSE
          )
        )
        next
      }
      
      # KEGG 获取氨基酸序列
      seq_url <- paste0(
        "https://rest.kegg.jp/get/",
        gene_id,
        "/aaseq"
      )
      
      seq_lines <- tryCatch(
        readLines(seq_url, warn = FALSE),
        error = function(e) {
          cat("读取序列失败:", gene_id, "\n")
          cat("错误信息:", conditionMessage(e), "\n")
          return(character(0))
        }
      )
      
      # 判断是否成功获取 FASTA
      if (length(seq_lines) > 0 && startsWith(seq_lines[1], ">")) {
        
        writeLines(seq_lines, outfile, useBytes = TRUE)
        
        download_log <- rbind(
          download_log,
          data.frame(
            org = org,
            pathway_id = pathway_id,
            gene_id = gene_id,
            status = "success",
            file = outfile,
            stringsAsFactors = FALSE
          )
        )
        
        cat("  下载成功:", gene_id, "\n")
        
      } else {
        
        download_log <- rbind(
          download_log,
          data.frame(
            org = org,
            pathway_id = pathway_id,
            gene_id = gene_id,
            status = "failed_or_no_aaseq",
            file = outfile,
            stringsAsFactors = FALSE
          )
        )
        
        cat("  下载失败或没有氨基酸序列:", gene_id, "\n")
      }
      
      # 稍微暂停，避免请求 KEGG 太快
      Sys.sleep(0.2)
    }
  }
  
  cat("物种处理完成:", org, "\n")

  return(download_log)
}


# ============================================
# 3. 批量运行所有物种
# ============================================

all_download_log <- data.frame()

for (sp in species) {
  
  org <- sp
  out_dir <- file.path(org, paste0("KEGG_", org, "_aaseq"))
  
  one_log <- download_kegg_aaseq(
    org = org,
    out_dir = out_dir
  )
  
  if (!is.null(one_log)) {
    all_download_log <- rbind(all_download_log, one_log)
  }
}

cat("\n全部物种处理完成。\n")




