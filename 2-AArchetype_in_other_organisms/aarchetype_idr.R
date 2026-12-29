rm(list = ls())
library(openxlsx)
library(dplyr)
library(readr)

###
organisms <- read.xlsx('Organisms_SP_SC_MMP.xlsx')

org_aarch <- organisms %>%
  filter(log_p < -3, significant_part > 0.3) %>%
  pull(org_code)

###
org <- "dmk" ##
taxonomy_id <- 35525 ##
# ============================================
# 1. 构建输入输出路径
# ============================================

idrome_file <- file.path(
  "idrome_results",
  org,
  paste0(org, "_idrome.tsv")
)

gene_file <- file.path(
  "Organisms",
  org,
  paste0(org, "_AA_composition.xlsx")
)

cluster_file <- file.path(
  "Organisms",
  org,
  paste0(org, "_AA_enrichment_score.xlsx")
)

output_dir <- "aarchetype_idr"

output_file <- file.path(
  output_dir,
  paste0(org, "_gene_cluster.xlsx")
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================
# 2. 检查输入文件是否存在
# ============================================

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
    "以下输入文件不存在：\n",
    paste(missing_files, collapse = "\n")
  )
}


# ============================================
# 3. 读取 IDR 结果
# ============================================

idrome <- read_tsv(
  idrome_file,
  show_col_types = FALSE
)


# ============================================
# 4. UniProt ID 转 Entrez Gene ID
# ============================================

get_uniprot_entrez <- function(uniprot_ids,
                               taxonomy_id,
                               batch_size = 100) {
  
  uniprot_ids <- unique(
    na.omit(as.character(uniprot_ids))
  )
  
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
      req_retry(max_tries = 5) |>
      req_perform()
    
    result_text <- resp_body_string(response)
    
    if (nchar(trimws(result_text)) == 0) {
      return(tibble())
    }
    
    read_tsv(
      I(result_text),
      col_types = cols(
        .default = col_character()
      ),
      na = c("", "NA"),
      show_col_types = FALSE
    )
  })
}


id_mapping <- get_uniprot_entrez(
  uniprot_ids = idrome$protein_id,
  taxonomy_id = taxonomy_id
)


# 一个 UniProt 可能对应多个 Entrez ID
id_mapping_clean <- id_mapping |>
  transmute(
    protein_id = Entry,
    uniprot_entry_name = `Entry Name`,
    uniprot_gene_name = `Gene Names`,
    entrez_id = GeneID
  ) |>
  separate_rows(
    entrez_id,
    sep = ";"
  ) |>
  mutate(
    entrez_id = str_trim(entrez_id)
  ) |>
  filter(
    !is.na(entrez_id),
    entrez_id != ""
  ) |>
  distinct()


idrome_entrez <- idrome |>
  left_join(
    id_mapping_clean,
    by = "protein_id"
  )


# ============================================
# 5. Entrez Gene ID 转 KEGG Gene ID
# ============================================

get_entrez_kegg_gene <- function(entrez_ids,
                                 org_code,
                                 batch_size = 100) {
  
  entrez_ids <- unique(
    as.character(entrez_ids)
  )
  
  entrez_ids <- entrez_ids[
    !is.na(entrez_ids) &
      entrez_ids != "" &
      entrez_ids != "NA"
  ]
  
  if (length(entrez_ids) == 0) {
    return(
      tibble(
        entrez_id = character(),
        Gene = character()
      )
    )
  }
  
  batches <- split(
    entrez_ids,
    ceiling(seq_along(entrez_ids) / batch_size)
  )
  
  mapping_result <- map_dfr(
    batches,
    function(ids) {
      
      query_ids <- paste0(
        "ncbi-geneid:",
        ids,
        collapse = "+"
      )
      
      url <- paste0(
        "https://rest.kegg.jp/conv/",
        org_code,
        "/",
        query_ids
      )
      
      response <- request(url) |>
        req_retry(max_tries = 5) |>
        req_perform()
      
      result_text <- resp_body_string(response)
      
      if (nchar(trimws(result_text)) == 0) {
        return(tibble())
      }
      
      read_tsv(
        I(result_text),
        col_names = c(
          "entrez_id",
          "kegg_gene"
        ),
        col_types = cols(
          .default = col_character()
        ),
        show_col_types = FALSE
      )
    }
  )
  
  mapping_result |>
    mutate(
      entrez_id = str_remove(
        entrez_id,
        "^ncbi-geneid:"
      ),
      Gene = str_remove(
        kegg_gene,
        paste0("^", org_code, ":")
      )
    ) |>
    select(
      entrez_id,
      Gene
    ) |>
    distinct()
}


entrez_gene_mapping <- get_entrez_kegg_gene(
  entrez_ids = idrome_entrez$entrez_id,
  org_code = org
)


idrome_entrez <- idrome_entrez |>
  mutate(
    entrez_id = as.character(entrez_id)
  ) |>
  left_join(
    entrez_gene_mapping,
    by = "entrez_id"
  )


# ============================================
# 6. 读取 pathway-gene 与 pathway-cluster
# ============================================

gene <- read.xlsx(
  gene_file
) |>
  select(
    Pathway,
    Gene
  ) |>
  distinct()


cluster <- read.xlsx(
  cluster_file
) |>
  select(
    Pathway,
    cluster
  ) |>
  distinct()


gene_cluster <- gene |>
  left_join(
    cluster,
    by = "Pathway"
  )


# ============================================
# 7. 合并 IDR 信息
# ============================================

idr <- gene_cluster |>
  left_join(
    idrome_entrez |>
      select(
        Gene,
        protein_id,
        idr_ratio,
        entrez_id,
        uniprot_entry_name,
        uniprot_gene_name
      ) |>
      distinct(),
    by = "Gene"
  )


# ============================================
# 8. 输出结果
# ============================================

write.xlsx(
  idr,
  file = output_file,
  rowNames = FALSE
)






###
# library(ggplot2)
# library(ggpubr)
# 
# plot_data <- na.omit(amj_idr[, c("cluster", "idr_ratio")])
# 
# 
# plot_data$cluster <- factor(
#   plot_data$cluster,
#   levels = sort(unique(plot_data$cluster))
# )
# 
# my_comparisons <- combn(
#   levels(plot_data$cluster),
#   2,
#   simplify = FALSE
# )
# 
# P <- ggplot(
#   plot_data,
#   aes(x = cluster, y = idr_ratio)
# ) +
#   geom_violin(
#     width = 0.8,
#     trim = TRUE,
#     fill = "#adb5bd",
#     color = "white",
#     drop = FALSE
#   ) +
#   geom_boxplot(
#     width = 0.1,
#     outlier.colour = NA,
#     fill = "white"
#   ) +
#   stat_compare_means(
#     comparisons = my_comparisons,
#     method = "wilcox.test",
#     label = "p.signif",
#     size = 6,
#     bracket.size = 0.5,
#     tip.length = 0.02,
#     step.increase = 0.08
#   ) +
#   theme_bw() +
#   theme(
#     plot.title = element_text(size = 18, hjust = 0.5),
#     axis.title.y = element_text(size = 17),
#     axis.title.x = element_text(size = 17),
#     axis.text.y = element_text(size = 16, color = "black"),
#     axis.text.x = element_text(size = 16, color = "black"),
#     panel.border = element_rect(
#       color = "black",
#       linewidth = 1,
#       fill = NA
#     ),
#     panel.grid.major = element_blank(),
#     panel.grid.minor = element_blank(),
#     legend.position = "none",
#     aspect.ratio = 1
#   ) +
#   labs(
#     title = "Distribution of IDR ratio across clusters",
#     x = "Cluster",
#     y = "IDR ratio"
#   )
# 
# P









