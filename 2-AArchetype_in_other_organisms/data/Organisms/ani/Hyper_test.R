rm(list = ls())
library(openxlsx)
library(dplyr)
library(stringr)

###
KEGG_pathway_category <- read.xlsx('KEGG_pathway_category.xlsx')
AA_enrichment_score <- read.xlsx('ani_AA_enrichment_score.xlsx')

###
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

AA_enrichment_score <- AA_enrichment_score %>%
  mutate(
    pathway_number = str_extract(Pathway, "\\d{5}")
  ) %>%
  left_join(
    category_map,
    by = "pathway_number"
  ) %>%
  relocate(pathway_number, functional_category, .after = Pathway)

###
pathway_for_hyper <- AA_enrichment_score %>%
  dplyr::select(Pathway, pathway_number, functional_category, cluster) %>%
  distinct(Pathway, .keep_all = TRUE) %>%
  filter(!is.na(functional_category), !is.na(cluster))

# 总 pathway 数，也就是超几何检验中的总体大小
N <- n_distinct(pathway_for_hyper$Pathway)

# 每个 cluster 中有多少 pathway
cluster_size <- pathway_for_hyper %>%
  count(cluster, name = "cluster_n")

# 每个 functional_category 在总体中有多少 pathway
category_size <- pathway_for_hyper %>%
  count(functional_category, name = "K")

# 每个 cluster 中，每个 functional_category 实际出现了多少 pathway
observed <- pathway_for_hyper %>%
  count(cluster, functional_category, name = "k")

# 计算超几何检验 p 值
hyper_result <- expand_grid(
  cluster = sort(unique(pathway_for_hyper$cluster)),
  functional_category = sort(unique(pathway_for_hyper$functional_category))
) %>%
  left_join(observed, by = c("cluster", "functional_category")) %>%
  mutate(k = replace_na(k, 0)) %>%
  left_join(cluster_size, by = "cluster") %>%
  left_join(category_size, by = "functional_category") %>%
  mutate(
    N = N,
    p_value = phyper(
      q = k - 1,
      m = K,
      n = N - K,
      k = cluster_n,
      lower.tail = FALSE
    ),
    enrichment_ratio = (k / cluster_n) / (K / N),
    p_adj = p.adjust(p_value, method = "BH")
  ) %>%
  arrange(cluster, p_value)

###
write.xlsx(hyper_result, 'Hyper_test.xlsx') 
