rm(list = ls())
# ============================================
# 下载 KEGG 中 Chlamydomonas reinhardtii cre 的代谢通路蛋白序列
# 通路范围：cre00010 到 cre01250
# 输出：每个 pathway 一个文件夹，每个 gene 一个 txt 序列文件
# ============================================

# 1. 设置物种和输出路径
org <- "cre"   # cre = Chlamydomonas reinhardtii
out_dir <- "KEGG_cre_aaseq/"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 2. 读取 cre 的所有 KEGG pathway
pathway_url <- paste0("https://rest.kegg.jp/list/pathway/", org)
pathway_lines <- readLines(pathway_url, warn = FALSE)

# 3. 整理 pathway 信息
pathway_df <- data.frame(
  raw = pathway_lines,
  stringsAsFactors = FALSE
)

pathway_df$pathway_entry <- sub("\t.*$", "", pathway_df$raw)
pathway_df$pathway_name  <- sub("^.*\t", "", pathway_df$raw)

# 去掉 path: 前缀，例如 path:cre00010 -> cre00010
pathway_df$pathway_id <- sub("^path:", "", pathway_df$pathway_entry)

# 提取数字部分，例如 cre00010 -> 10
pathway_df$pathway_num <- as.integer(sub(paste0("^", org), "", pathway_df$pathway_id))

# 4. 筛选 cre00010 到 cre01250 范围内的 pathway
pathway_df <- pathway_df[
  pathway_df$pathway_num >= 10 & pathway_df$pathway_num <= 1250,
]

# 去掉 pathway_name 中包含 "Metabolic pathways" 的通路
pathway_df <- pathway_df[
  !grepl("Metabolic pathways", pathway_df$pathway_name),
]

# 5. 准备记录下载情况
download_log <- data.frame(
  pathway_id = character(),
  gene_id = character(),
  status = character(),
  file = character(),
  stringsAsFactors = FALSE
)

# 6. 循环每一个 pathway
for (i in seq_len(nrow(pathway_df))) {
  
  pathway_id <- pathway_df$pathway_id[i]
  cat("正在处理 pathway:", pathway_id, "\n")
  
  # 为每个 pathway 创建一个文件夹
  pathway_dir <- file.path(out_dir, pathway_id)
  dir.create(pathway_dir, recursive = TRUE, showWarnings = FALSE)
  
  # 获取该 pathway 下的所有基因
  # 例如：https://rest.kegg.jp/link/cre/path:cre00010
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
  # path:cre00010    cre:xxxx
  gene_ids <- sub("^.*\t", "", link_lines)
  gene_ids <- unique(gene_ids)
  

  # 下载每个基因的氨基酸序列
  for (gene_id in gene_ids) {
    
    # gene_id 形如 cre:xxxx
    gene_name <- sub(paste0("^", org, ":"), "", gene_id)
    outfile <- file.path(pathway_dir, paste0(gene_name, ".txt"))
    
    # 如果已经下载过，就跳过
    if (file.exists(outfile)) {
      download_log <- rbind(
        download_log,
        data.frame(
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
    # 例如：https://rest.kegg.jp/get/cre:xxxx/aaseq
    seq_url <- paste0(
      "https://rest.kegg.jp/get/",
      gene_id,
      "/aaseq"
    )
    
    seq_lines <- tryCatch(
      readLines(seq_url, warn = FALSE),
      error = function(e) character(0)
    )
    
    # 判断是否成功获取 FASTA
    if (length(seq_lines) > 0 && startsWith(seq_lines[1], ">")) {
      
      writeLines(seq_lines, outfile, useBytes = TRUE)
      
      download_log <- rbind(
        download_log,
        data.frame(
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
    Sys.sleep(0.3)
  }
}


cat("全部完成！结果保存在：", out_dir, "\n")







