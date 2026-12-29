rm(list = ls())

# ============================================================
# 统计每个物种的 unique Pfam family/domain/motif/clan 数目
#
# 输入：
#   当前目录下 pfam_tsv 文件夹
#   里面是若干物种的 Pfam tsv 文件，例如：
#   3055.tsv, 813.tsv, 9606.tsv ...
#
# 输出：
#   pfam_unique_counts.xlsx
#   以及 R 中的 pfam_count_df
# ============================================================

# 输入文件夹
in_dir <- "pfam_tsv"

# 输出文件
out_file <- "pfam_unique_counts.xlsx"

# Pfam proteomes tsv 的列名
pfam_colnames <- c(
  "seq_id",
  "alignment_start",
  "alignment_end",
  "envelope_start",
  "envelope_end",
  "hmm_acc",
  "hmm_name",
  "type",
  "hmm_start",
  "hmm_end",
  "hmm_length",
  "bit_score",
  "evalue",
  "clan"
)

# 找到所有 tsv 文件
tsv_files <- list.files(
  path = in_dir,
  pattern = "\\.tsv$",
  full.names = TRUE
)

if (length(tsv_files) == 0) {
  stop("没有在 pfam_tsv 文件夹中找到 .tsv 文件，请检查路径。")
}

# 按 taxonomy id 数值排序，方便查看
tax_ids <- as.numeric(sub("\\.tsv$", "", basename(tsv_files)))
tsv_files <- tsv_files[order(tax_ids)]


# ------------------------------------------------------------
# 统计单个物种
# ------------------------------------------------------------
count_one_species <- function(file) {
  
  # 从文件名提取 taxonomy id
  # 例如 pfam_tsv/3055.tsv -> 3055
  taxonomy_id <- sub("\\.tsv$", "", basename(file))
  
  message("Processing taxonomy ID: ", taxonomy_id)
  
  # 读取 tsv
  # comment.char = "#" 会自动跳过前面 # 开头的说明行
  df <- read.delim(
    file = file,
    header = FALSE,
    sep = "\t",
    comment.char = "#",
    quote = "",
    stringsAsFactors = FALSE,
    col.names = pfam_colnames
  )
  
  # 如果这个物种没有任何 Pfam 命中，返回 0
  if (nrow(df) == 0) {
    return(data.frame(
      taxonomy_id = taxonomy_id,
      family = 0,
      domain = 0,
      motif = 0,
      clan = 0,
      stringsAsFactors = FALSE
    ))
  }
  
  # 清理一下关键列
  df$hmm_acc <- trimws(df$hmm_acc)
  df$type <- trimws(df$type)
  df$clan <- trimws(df$clan)
  
  # 统计 unique family/domain/motif
  family_n <- length(unique(df$hmm_acc[df$type == "Family" & df$hmm_acc != ""]))
  domain_n <- length(unique(df$hmm_acc[df$type == "Domain" & df$hmm_acc != ""]))
  motif_n  <- length(unique(df$hmm_acc[df$type == "Motif"  & df$hmm_acc != ""]))
  
  # 统计 unique clan
  # 注意：No_clan 不是一个真正的 clan，需要排除
  valid_clan <- !is.na(df$clan) &
    df$clan != "" &
    df$clan != "No_clan"
  
  clan_n <- length(unique(df$clan[valid_clan]))
  
  # 返回当前物种的结果
  data.frame(
    taxonomy_id = taxonomy_id,
    family = family_n,
    domain = domain_n,
    motif = motif_n,
    clan = clan_n,
    stringsAsFactors = FALSE
  )
}


# ------------------------------------------------------------
# 批量统计所有物种
# ------------------------------------------------------------
pfam_count_df <- do.call(
  rbind,
  lapply(tsv_files, count_one_species)
)

rownames(pfam_count_df) <- NULL

# taxonomy_id 转成字符，避免某些大 ID 出现奇怪格式
pfam_count_df$taxonomy_id <- as.character(pfam_count_df$taxonomy_id)

# 保存结果
write.xlsx(
  pfam_count_df,
  file = out_file,
  rowNames = FALSE
)

















