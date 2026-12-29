library(httr2)
library(readr)
library(dplyr)
library(purrr)
library(stringr)

# ============================================================
# 0. 基本路径
# ============================================================

organisms_txt <- "Organisms.txt"
organisms_dir <- "Organisms"

dir.create(organisms_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 1. 读取 Organisms.txt
#    要求格式：
#    org_code taxonomy_id
#    hsa      9606
#    ptr      9598
# ============================================================

org_info <- read_table(
  organisms_txt,
  col_types = cols(
    org_code = col_character(),
    taxonomy_id = col_character()
  )
) |>
  filter(!is.na(org_code), !is.na(taxonomy_id)) |>
  mutate(
    org_code = str_trim(org_code),
    taxonomy_id = str_trim(taxonomy_id)
  )

print(org_info)

# ============================================================
# 2. 根据 taxonomy_id 查询 UniProt reference proteome
# ============================================================

get_ref_proteome <- function(org_code, taxid) {
  message("Searching reference proteome: ", org_code, " / taxid=", taxid)
  
  req <- request("https://rest.uniprot.org/proteomes/search") |>
    req_url_query(
      query  = paste0("organism_id:", taxid, " AND proteome_type:REFERENCE"),
      format = "tsv"
    ) |>
    req_retry(max_tries = 3) |>
    req_user_agent("R httr2 proteome downloader")
  
  txt <- req_perform(req) |>
    resp_body_string()
  
  if (nchar(txt) == 0 || length(strsplit(txt, "\n")[[1]]) <= 1) {
    warning("No reference proteome found for: ", org_code, " / taxid=", taxid)
    
    return(tibble(
      org_code = org_code,
      query_taxonomy_id = taxid,
      upid = NA_character_,
      organism_id = NA_character_,
      organism_name = NA_character_,
      protein_count = NA_character_
    ))
  }
  
  df <- read_tsv(I(txt), show_col_types = FALSE)
  
  # 查看真实列名，方便排查
  message("Columns returned for ", org_code, ": ", paste(names(df), collapse = " | "))
  
  if (nrow(df) == 0) {
    warning("Empty result table for: ", org_code, " / taxid=", taxid)
    
    return(tibble(
      org_code = org_code,
      query_taxonomy_id = taxid,
      upid = NA_character_,
      organism_id = NA_character_,
      organism_name = NA_character_,
      protein_count = NA_character_
    ))
  }
  
  # 安全取列：如果列不存在，就返回同样行数的 NA
  safe_col <- function(df, candidates) {
    hit <- intersect(candidates, names(df))
    
    if (length(hit) == 0) {
      return(rep(NA_character_, nrow(df)))
    }
    
    as.character(df[[hit[1]]])
  }
  
  result <- tibble(
    org_code = rep(org_code, nrow(df)),
    query_taxonomy_id = rep(taxid, nrow(df)),
    upid = safe_col(df, c("Entry", "Proteome Id", "Proteome ID", "Proteome", "UPID")),
    organism_id = safe_col(df, c("Organism ID", "Organism Id", "Taxonomic identifier", "Taxon ID", "Taxonomy ID")),
    organism_name = safe_col(df, c("Organism", "Organism Name", "Scientific name")),
    protein_count = safe_col(df, c("Protein count", "Protein Count", "Proteins"))
  )
  
  result
}

proteome_meta <- pmap_dfr(
  list(org_info$org_code, org_info$taxonomy_id),
  get_ref_proteome
)

proteome_meta <- proteome_meta |>
  filter(!is.na(upid)) |>
  group_by(org_code, query_taxonomy_id) |>
  slice(1) |>
  ungroup()

# ============================================================
# 3. 为每个 org_code 创建文件夹，并下载 proteome FASTA
# ============================================================

download_one_proteome <- function(org_code, taxid, upid) {
  
  # 如果没有查到 UPID，就跳过
  if (is.na(upid) || upid == "") {
    message("Skip: ", org_code, " / taxid=", taxid, " because no UPID found.")
    return(NULL)
  }
  
  # 每个物种自己的文件夹
  org_folder <- file.path(organisms_dir, org_code)
  dir.create(org_folder, showWarnings = FALSE, recursive = TRUE)
  
  # 输出文件名
  outfile <- file.path(
    org_folder,
    paste0(org_code, "_", taxid, "_", upid, ".fasta.gz")
  )
  
  # 如果已经下载过，就跳过，避免重复下载
  if (file.exists(outfile) && file.info(outfile)$size > 0) {
    message("Already exists, skip: ", outfile)
    return(outfile)
  }
  
  message("Downloading: ", org_code, " / ", taxid, " / ", upid)
  
  req <- request("https://rest.uniprot.org/uniprotkb/stream") |>
    req_url_query(
      query = paste0("proteome:", upid),
      format = "fasta",
      compressed = "true"
    ) |>
    req_retry(max_tries = 3) |>
    req_user_agent("R httr2 proteome downloader")
  
  req_perform(req, path = outfile)
  
  Sys.sleep(0.5)
  
  return(outfile)
}

downloaded_files <- pmap_chr(
  list(
    proteome_meta$org_code,
    proteome_meta$query_taxonomy_id,
    proteome_meta$upid
  ),
  download_one_proteome
)

download_log <- proteome_meta |>
  mutate(fasta_file = downloaded_files)

writexl::write_xlsx(download_log, file.path("uniprot_proteome_download_log.xlsx"))

print(download_log)


