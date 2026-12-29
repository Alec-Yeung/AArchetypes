rm(list = ls())
library(openxlsx)
library(dplyr)
library(readr)
library(httr2)
library(purrr)
library(stringr)
library(tidyr)
library(tibble)

# ============================================================
# 1. 读取物种信息并筛选目标物种
# ============================================================

organisms <- read.xlsx("Organisms_SP_SC_MMP.xlsx")

# AArchetype物种
org_aarch_info <- organisms %>%
  filter(
    log_p < -3,
    significant_part > 0.3
  ) %>%
  distinct(org_code, taxonomy_id) %>%
  mutate(
    org_code = as.character(org_code),
    taxonomy_id = as.character(taxonomy_id)
  )

org_aarch <- org_aarch_info$org_code

# 非AArchetype物种（保留taxonomy_id）
org_no_aarch_info <- organisms %>%
  filter(!org_code %in% org_aarch) %>%
  distinct(org_code, taxonomy_id) %>%
  mutate(
    org_code = as.character(org_code),
    taxonomy_id = as.character(taxonomy_id)
  )

# ============================================================
# 2. UniProt ID 转 Entrez ID
# ============================================================

get_uniprot_entrez <- function(uniprot_ids,
                               taxonomy_id,
                               batch_size = 100) {
  
  uniprot_ids <- unique(na.omit(uniprot_ids))
  uniprot_ids <- uniprot_ids[uniprot_ids != ""]
  
  if (length(uniprot_ids) == 0) {
    return(tibble())
  }
  
  batches <- split(
    uniprot_ids,
    ceiling(seq_along(uniprot_ids) / batch_size)
  )
  
  map_dfr(batches, function(ids) {
    
    accession_query <- paste0(
      "accession:",
      ids,
      collapse = " OR "
    )
    
    query <- paste0(
      "organism_id:",
      taxonomy_id,
      " AND (",
      accession_query,
      ")"
    )
    
    response <- request(
      "https://rest.uniprot.org/uniprotkb/search"
    ) |>
      req_url_query(
        query = query,
        format = "tsv",
        fields = paste(
          "accession",
          "id",
          "gene_names",
          "xref_geneid",
          sep = ","
        ),
        size = 500
      ) |>
      req_retry(
        max_tries = 5
      ) |>
      req_perform()
    
    result_text <- resp_body_string(response)
    
    if (
      nchar(result_text) == 0 ||
      !str_detect(result_text, "\n")
    ) {
      return(tibble())
    }
    
    read_tsv(
      I(result_text),
      show_col_types = FALSE
    )
  })
}


# ============================================================
# 3. 建立输出文件夹
# ============================================================

output_dir <- "aarchetype_idr"

if (!dir.exists(output_dir)) {
  dir.create(
    output_dir,
    recursive = TRUE
  )
}


# ============================================================
# 4. 处理单个物种的函数
# ============================================================

process_one_organism <- function(org_code,
                                 taxonomy_id) {
  
  message(
    "\n========== Processing: ",
    org_code,
    " | taxonomy_id: ",
    taxonomy_id,
    " =========="
  )
  
  # ----------------------------------------------------------
  # 文件路径
  # ----------------------------------------------------------
  
  idrome_file <- file.path(
    "idrome_results",
    org_code,
    paste0(org_code, "_idrome.tsv")
  )
  
  gene_file <- file.path(
    "Organisms",
    org_code,
    paste0(org_code, "_AA_composition.xlsx")
  )
  
  cluster_file <- file.path(
    "Organisms",
    org_code,
    paste0(org_code, "_AA_enrichment_score.xlsx")
  )
  
  output_file <- file.path(
    output_dir,
    paste0(org_code, "_gene_cluster.xlsx")
  )
  
  # ----------------------------------------------------------
  # 检查文件是否存在
  # ----------------------------------------------------------
  
  required_files <- c(
    idrome_file,
    gene_file,
    cluster_file
  )
  
  missing_files <- required_files[
    !file.exists(required_files)
  ]
  
  if (length(missing_files) > 0) {
    stop(
      "Missing files: ",
      paste(missing_files, collapse = "; ")
    )
  }
  
  # ----------------------------------------------------------
  # 读取 IDR 结果
  # 相当于原来的 amj_idrome
  # ----------------------------------------------------------
  
  org_idrome <- read_tsv(
    idrome_file,
    show_col_types = FALSE
  )
  
  required_idrome_columns <- c(
    "protein_id",
    "idr_ratio"
  )
  
  missing_idrome_columns <- setdiff(
    required_idrome_columns,
    colnames(org_idrome)
  )
  
  if (length(missing_idrome_columns) > 0) {
    stop(
      idrome_file,
      " 缺少列：",
      paste(missing_idrome_columns, collapse = ", ")
    )
  }
  
  org_idrome <- org_idrome %>%
    mutate(
      protein_id = as.character(protein_id)
    )
  
  # ----------------------------------------------------------
  # UniProt 转 Entrez
  # ----------------------------------------------------------
  
  id_mapping <- get_uniprot_entrez(
    uniprot_ids = org_idrome$protein_id,
    taxonomy_id = taxonomy_id
  )
  
  if (nrow(id_mapping) == 0) {
    
    warning(
      org_code,
      " 没有获得任何 UniProt-Entrez 映射结果"
    )
    
    id_mapping_clean <- tibble(
      protein_id = character(),
      uniprot_entry_name = character(),
      uniprot_gene_name = character(),
      entrez_id = character()
    )
    
  } else {
    
    id_mapping_clean <- id_mapping %>%
      transmute(
        protein_id = as.character(Entry),
        uniprot_entry_name = as.character(`Entry Name`),
        uniprot_gene_name = as.character(`Gene Names`),
        entrez_id = as.character(GeneID)
      ) %>%
      mutate(
        entrez_id = str_remove_all(
          entrez_id,
          ";$"
        )
      )
  }
  
  # ----------------------------------------------------------
  # 一个 UniProt 蛋白可能对应多个 GeneID
  # 例如 "123;456;"，这里拆分成多行
  # ----------------------------------------------------------
  
  id_mapping_clean <- id_mapping_clean %>%
    separate_rows(
      entrez_id,
      sep = ";"
    ) %>%
    mutate(
      entrez_id = str_trim(entrez_id)
    ) %>%
    filter(
      !is.na(entrez_id),
      entrez_id != ""
    ) %>%
    distinct(
      protein_id,
      entrez_id,
      .keep_all = TRUE
    )
  
  org_idrome_entrez <- org_idrome %>%
    left_join(
      id_mapping_clean,
      by = "protein_id"
    )
  
  # ----------------------------------------------------------
  # 读取通路和基因数据
  # 相当于原来的 amj_gene
  # ----------------------------------------------------------
  
  org_gene <- read.xlsx(gene_file) %>%
    select(
      Pathway,
      Gene
    ) %>%
    mutate(
      Pathway = as.character(Pathway),
      Gene = as.character(Gene)
    )
  
  # ----------------------------------------------------------
  # 读取通路和 cluster 数据
  # 相当于原来的 amj_cluster
  # ----------------------------------------------------------
  
  org_cluster <- read.xlsx(cluster_file) %>%
    select(
      Pathway,
      cluster
    ) %>%
    mutate(
      Pathway = as.character(Pathway)
    ) %>%
    distinct(
      Pathway,
      .keep_all = TRUE
    )
  
  # ----------------------------------------------------------
  # 合并 Gene 和 cluster
  # 相当于原来的 amj_gene_cluster
  # ----------------------------------------------------------
  
  org_gene_cluster <- org_gene %>%
    left_join(
      org_cluster,
      by = "Pathway"
    )
  
  # ----------------------------------------------------------
  # 再合并 IDR 信息
  # 相当于原来的 amj_idr
  # ----------------------------------------------------------
  
  org_gene_cluster_idr <- org_gene_cluster %>%
    left_join(
      org_idrome_entrez %>%
        select(
          protein_id,
          idr_ratio,
          entrez_id,
          uniprot_entry_name,
          uniprot_gene_name
        ) %>%
        distinct(
          entrez_id,
          protein_id,
          .keep_all = TRUE
        ),
      by = c("Gene" = "entrez_id")
    ) %>%
    select(
      Pathway,
      Gene,
      cluster,
      protein_id,
      uniprot_entry_name,
      uniprot_gene_name,
      idr_ratio
    )
  
  # ----------------------------------------------------------
  # 保存结果
  # ----------------------------------------------------------
  
  write.xlsx(
    org_gene_cluster_idr,
    file = output_file,
    overwrite = TRUE
  )
  
  message(
    "Saved: ",
    output_file
  )
  
  # 返回该物种处理情况
  tibble(
    org_code = org_code,
    taxonomy_id = taxonomy_id,
    n_idrome_proteins = nrow(org_idrome),
    n_id_mapped = sum(!is.na(org_idrome_entrez$entrez_id)),
    n_gene_records = nrow(org_gene),
    n_output_records = nrow(org_gene_cluster_idr),
    n_output_with_idr = sum(!is.na(org_gene_cluster_idr$idr_ratio)),
    output_file = output_file,
    status = "success",
    error_message = NA_character_
  )
}


# ============================================================
# 5. 遍历所有目标物种
# ============================================================

processing_summary <- map2_dfr(
  org_no_aarch_info$org_code,
  org_no_aarch_info$taxonomy_id,
  function(org_code, taxonomy_id) {
    
    tryCatch(
      
      process_one_organism(
        org_code = org_code,
        taxonomy_id = taxonomy_id
      ),
      
      error = function(e) {
        
        message(
          "Failed: ",
          org_code,
          " | ",
          conditionMessage(e)
        )
        
        tibble(
          org_code = org_code,
          taxonomy_id = taxonomy_id,
          n_idrome_proteins = NA_integer_,
          n_id_mapped = NA_integer_,
          n_gene_records = NA_integer_,
          n_output_records = NA_integer_,
          n_output_with_idr = NA_integer_,
          output_file = NA_character_,
          status = "failed",
          error_message = conditionMessage(e)
        )
      }
    )
  }
)


# ============================================================
# 6. 保存所有物种的运行汇总
# ============================================================

summary_file <- file.path(
  output_dir,
  "processing_summary.xlsx"
)

write.xlsx(
  processing_summary,
  file = summary_file,
  overwrite = TRUE
)

print(processing_summary)

message(
  "\nAll processing finished. Summary saved to: ",
  summary_file
)

