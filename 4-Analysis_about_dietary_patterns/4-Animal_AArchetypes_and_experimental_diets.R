library(dplyr)
library(ggplot2)
library(openxlsx)
library(readxl)
library(stringr)

## Species-specific diets and AArchetypes
aa18 <- c("A", "R", "DN", "C", "EQ", "G", "H", "I", "L", "K",
          "M", "F", "P", "S", "T", "W", "Y", "V")

species <- c(dme = "Drosophila melanogaster", mmu = "Mus musculus", dre = "Danio rerio")
diet_names <- list(
  dme = "STD",
  mmu = c("Chow", "Casein", "Whey"),
  dre = c("Unhydro", "50% Hydro", "100% Hydro")
)

human_A_ko <- read_excel("data/Combined_genes_in_pathways.xlsx") %>%
  filter(Cluster == "A") %>%
  distinct(Gene = as.character(Gene)) %>%
  inner_join(read_excel("data/Gene_KO_mapping.xlsx", sheet = "Gene_KO", col_types = "text") %>%
               filter(organism == "hsa", !is.na(KO_ID)), by = "Gene") %>%
  distinct(KO_ID)

animal_ko <- read.delim("data/Animal_gene_KO.tsv", colClasses = "character")

## Enzyme-level distances within each species
diet_distances <- function(org) {
  genus <- word(species[[org]], 1)
  diets <- read_excel(file.path("data", paste0(genus, "_diet_AA_ratio.xlsx"))) %>%
    filter(Diet %in% diet_names[[org]]) %>%
    mutate(total = rowSums(across(all_of(aa18))),
           across(all_of(aa18), ~ .x / total * 100))

  folder <- file.path("data", "Organisms", org)
  clusters <- read.xlsx(file.path(folder, paste0(org, "_AA_enrichment_score.xlsx"))) %>%
    transmute(Pathway, Species_cluster = as.character(cluster))

  profiles <- read.xlsx(file.path(folder, paste0(org, "_AA_composition.xlsx"))) %>%
    inner_join(clusters, by = "Pathway") %>%
    mutate(Gene = as.character(Gene))

  # Count distinct target pathways for each KO in human A. Keep all tied maxima.
  hits <- profiles %>%
    select(Species_cluster, Pathway, Gene) %>%
    inner_join(filter(animal_ko, organism == org), by = "Gene", relationship = "many-to-many") %>%
    semi_join(human_A_ko, by = "KO_ID")
  top_groups <- hits %>%
    distinct(KO_ID, Species_cluster, Pathway) %>%
    count(KO_ID, Species_cluster, name = "n_pathways") %>%
    group_by(KO_ID) %>%
    filter(n_pathways == max(n_pathways)) %>%
    ungroup()
  marked <- hits %>%
    semi_join(top_groups, by = c("KO_ID", "Species_cluster")) %>%
    distinct(Species_cluster, Gene) %>%
    mutate(Human_A_matched = TRUE)

  # Mark only observed gene memberships. Keep the same enzymes for distance summaries.
  enzymes <- as_tibble(profiles) %>%
    distinct(Species_cluster, Gene, .keep_all = TRUE) %>%
    left_join(marked, by = c("Species_cluster", "Gene")) %>%
    mutate(Human_A_matched = coalesce(Human_A_matched, FALSE)) %>%
    mutate(DN = D + N, EQ = E + Q, total = rowSums(across(all_of(aa18))),
           across(all_of(aa18), ~ .x / total * 100))

  mat <- as.matrix(enzymes[, aa18])
  bind_rows(lapply(seq_len(nrow(diets)), function(i) {
    profile <- unlist(diets[i, aa18], use.names = FALSE)
    enzymes %>%
      transmute(Species = species[[org]], org_code = org, Species_cluster,
                Gene = as.character(Gene), Human_A_matched, Diet = diets$Diet[i],
                distance = sqrt(rowSums(sweep(mat, 2, profile, "-")^2)))
  }))
}

distances_all <- bind_rows(lapply(names(species), diet_distances))

## Main and supplementary panels
# Red marks enzymes with a human A KO in a top-ranked target group. Blue marks the remaining enzymes.
plot_diet <- function(org, diet, limits = NULL) {
  dat <- distances_all %>%
    filter(org_code == org, Diet == diet) %>%
    mutate(AArchetype = factor(Species_cluster, levels = 1:3, labels = letters[1:3])) %>%
    arrange(Human_A_matched)

  ggplot(dat, aes(AArchetype, distance)) +
    geom_point(aes(color = Human_A_matched), size = 1.2, alpha = 0.46, shape = 16,
               position = position_jitter(width = 0.21, height = 0, seed = 123)) +
    geom_boxplot(width = 0.56, fill = NA, color = "black",
                 linewidth = 0.75, outlier.shape = NA) +
    stat_summary(fun = median, geom = "point", shape = 18, color = "#252525", size = 3) +
    scale_color_manual(values = c("TRUE" = "#E8897D", "FALSE" = "#4C78A8"), guide = "none") +
    scale_y_continuous(limits = limits, breaks = scales::breaks_width(5),
                       expand = expansion(mult = c(0.07, 0.20))) +
    labs(title = bquote(italic(.(species[[org]])) * .(paste0(" — ", diet))),
         x = "Species-specific AArchetype", y = "Euclidean distance to dietary AA composition") +
    theme_classic(base_family = "Arial") +
    theme(aspect.ratio = 1,
          plot.title = element_text(size = 28, hjust = 0.5, margin = margin(b = 12)),
          axis.title.x = element_text(size = 21, margin = margin(t = 2)),
          axis.title.y = element_text(size = 19, margin = margin(r = 4)),
          axis.text = element_text(size = 17, color = "black"),
          axis.ticks.x = element_blank(),
          axis.ticks.y = element_line(color = "black", linewidth = 0.6),
          axis.line = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 1.8),
          plot.margin = margin(7, 10, 6, 7))
}

P_f <- plot_diet("dre", "Unhydro")
P_g <- plot_diet("mmu", "Chow")
P_h <- plot_diet("dme", "STD")

if (interactive()) {
  print(P_f)
  print(P_g)
  print(P_h)
}

# Use a common y-axis across the three diets for each species.
supp_panels <- list(dre = c("d", "e", "f"), mmu = c("g", "h", "i"))
supp_plots <- list()
for (org in names(supp_panels)) {
  limits <- range(distances_all$distance[distances_all$org_code == org])
  for (i in seq_along(diet_names[[org]])) {
    panel <- supp_panels[[org]][i]
    supp_plots[[panel]] <- plot_diet(org, diet_names[[org]][i], limits)
    if (interactive()) print(supp_plots[[panel]])
  }
}
