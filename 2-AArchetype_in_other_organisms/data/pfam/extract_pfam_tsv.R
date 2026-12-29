rm(list = ls())

# 确保当前工作目录是包含 pfam_gz 的那个目录
# 例如你的截图里应该是：
# D:/开始备份/AArchetype/Supp_species/pfam

# 如果当前工作目录不对，可以手动设置：
# setwd("D:/开始备份/AArchetype/Supp_species/pfam")

# 输入文件夹
in_dir <- "pfam_gz"

# 输出文件夹
out_dir <- "pfam_tsv"

# 如果 pfam_tsv 不存在，就创建
dir.create(out_dir, showWarnings = FALSE)

# 找到所有 .tsv.gz 文件
gz_files <- list.files(
  path = in_dir,
  pattern = "\\.tsv\\.gz$",
  full.names = TRUE
)

extract_gz_to_tsv <- function(gz_path, out_dir) {
  
  # 例如 813.tsv.gz -> 813.tsv
  out_name <- sub("\\.gz$", "", basename(gz_path))
  out_path <- file.path(out_dir, out_name)
  
  # 以二进制方式读取 gz，并写出 tsv
  con_in <- gzfile(gz_path, open = "rb")
  con_out <- file(out_path, open = "wb")
  
  on.exit({
    try(close(con_in), silent = TRUE)
    try(close(con_out), silent = TRUE)
  })
  
  repeat {
    x <- readBin(con_in, what = "raw", n = 1024 * 1024)
    if (length(x) == 0) break
    writeBin(x, con_out)
  }
  
  return(out_path)
}

# 批量解压
out_files <- vapply(
  gz_files,
  extract_gz_to_tsv,
  character(1),
  out_dir = out_dir
)


















