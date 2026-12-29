library(dplyr)
library(stringr)
library(readxl)
library(openxlsx)
library(ggplot2)
library(patchwork)

organism_dir <- "data/Organisms"

## Figure 4d: assignment of human enzyme genes to plant AArchetypes by KO ID
archetype_cols <- c(A = "#EB776A", B = "#F4D77A", C = "#E9A355", D = "#A8B0D4")
species_labels <- c(ath = "Arabidopsis thaliana", carb = "Coffea arabica",
                    sot = "Solanum tuberosum")
species_cols <- c(ath = "#91C58B", carb = "#80B6D8", sot = "#B69ACD")

gene_ko <- read_excel("data/Gene_KO_mapping.xlsx", sheet = "Gene_KO", col_types = "text") %>%
  filter(!is.na(KO_ID))

human_genes <- read_excel("data/Combined_genes_in_pathways.xlsx") %>%
  transmute(Cluster, Gene = as.character(Gene)) %>%
  distinct()
human_ko <- human_genes %>%
  inner_join(filter(gene_ko, organism == "hsa"), by = "Gene", relationship = "many-to-many") %>%
  select(Cluster, Gene, KO_ID)

# Count distinct pathways per KO in each plant group, irrespective of gene copy number.
ko_pathway_counts <- lapply(names(species_labels), function(org) {
  org_dir <- file.path(organism_dir, org)
  pathways <- read.xlsx(file.path(org_dir, paste0(org, "_AA_enrichment_score.xlsx"))) %>%
    transmute(Pathway, plant_cluster = letters[cluster])
  read.xlsx(file.path(org_dir, paste0(org, "_AA_composition.xlsx"))) %>%
    inner_join(pathways, by = "Pathway") %>%
    transmute(organism = org, plant_cluster, Pathway, Gene = as.character(Gene))
}) %>%
  bind_rows() %>%
  inner_join(gene_ko, by = c("organism", "Gene"), relationship = "many-to-many") %>%
  semi_join(human_ko, by = "KO_ID") %>%
  distinct(organism, KO_ID, plant_cluster, Pathway) %>%
  count(organism, KO_ID, plant_cluster, name = "n_pathways") %>%
  group_by(organism, KO_ID) %>%
  mutate(top_match = n_pathways == max(n_pathways)) %>%
  ungroup()

# Keep all tied maxima. Count a human gene once per source and target group.
# Both tables are archived in data/Human_plant_KO_matches.xlsx.
sankey_genes <- human_ko %>%
  inner_join(filter(ko_pathway_counts, top_match), by = "KO_ID", relationship = "many-to-many") %>%
  select(organism, Cluster, plant_cluster, Gene, KO_ID) %>%
  distinct()
sankey_data_multi <- sankey_genes %>%
  distinct(organism, Cluster, plant_cluster, Gene)

# Widths count assignments, including ties, on a common scale across species.
node_gap <- 0.029 * max(table(sankey_data_multi$organism))
common_ymax <- 1.305 * max(table(sankey_data_multi$organism))
node_width <- 0.09
node_positions <- function(nodes) {
  nodes %>%
    mutate(ymin = cumsum(lag(value + node_gap, default = 0)),
           ymin = ymin + (common_ymax - sum(value) - (n() - 1) * node_gap) / 2,
           ymax = ymin + value)
}

plot_ko_sankey <- function(org) {
  matches <- filter(sankey_data_multi, organism == org)
  flow_data <- matches %>% count(Cluster, plant_cluster, name = "Freq")
  human_nodes <- flow_data %>%
    count(Cluster, wt = Freq, name = "value") %>%
    node_positions() %>%
    mutate(color = archetype_cols[Cluster])
  plant_nodes <- flow_data %>%
    count(plant_cluster, wt = Freq, name = "value") %>%
    node_positions() %>%
    mutate(color = species_cols[[org]])

  flow_data <- flow_data %>%
    left_join(select(human_nodes, Cluster, human_ymin = ymin), by = "Cluster") %>%
    arrange(Cluster, plant_cluster) %>%
    group_by(Cluster) %>%
    mutate(left_ymin = human_ymin + lag(cumsum(Freq), default = 0)) %>%
    left_join(select(plant_nodes, plant_cluster, plant_ymin = ymin), by = "plant_cluster") %>%
    group_by(plant_cluster) %>%
    arrange(Cluster, .by_group = TRUE) %>%
    mutate(right_ymin = plant_ymin + lag(cumsum(Freq), default = 0)) %>%
    ungroup() %>%
    arrange(desc(Cluster), plant_cluster)

  t <- seq(0, 1, length.out = 100)
  smooth_t <- 3 * t^2 - 2 * t^3
  x <- node_width / 2 + (1 - node_width) * t
  flow_polygons <- lapply(seq_len(nrow(flow_data)), function(i) {
    flow <- flow_data[i, ]
    lower <- flow$left_ymin + (flow$right_ymin - flow$left_ymin) * smooth_t
    upper <- lower + flow$Freq
    data.frame(x = c(x, rev(x)), y = c(lower, rev(upper)), flow_id = i,
               Cluster = flow$Cluster, alpha = if (flow$Cluster == "A") 0.88 else 0.40)
  }) %>% bind_rows()

  node_rect <- bind_rows(
    human_nodes %>% transmute(xmin = -node_width / 2, xmax = node_width / 2, ymin, ymax, color),
    plant_nodes %>% transmute(xmin = 1 - node_width / 2, xmax = 1 + node_width / 2, ymin, ymax, color)
  )

  ggplot() +
    geom_polygon(data = flow_polygons, aes(x, y, group = flow_id, fill = Cluster, alpha = alpha),
                 colour = NA, show.legend = FALSE) +
    geom_rect(data = node_rect, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = node_rect$color, colour = "white", linewidth = 0.25, show.legend = FALSE) +
    geom_text(data = human_nodes, aes(y = (ymin + ymax) / 2, label = Cluster),
              x = -0.064, hjust = 1, size = 5.15, family = "Arial") +
    geom_text(data = plant_nodes, aes(y = (ymin + ymax) / 2, label = plant_cluster),
              x = 1.063, hjust = 0, size = 5.15, family = "Arial") +
    annotate("text", x = c(-0.19, 1.18), y = common_ymax / 2,
             label = c("Human", "Plant"), size = 5.1, family = "Arial") +
    annotate("text", x = 0.5, y = 0.005 * common_ymax, label = species_labels[[org]],
             size = 5.75, fontface = "italic", family = "Arial") +
    scale_fill_manual(values = archetype_cols) +
    scale_alpha_identity() +
    scale_x_continuous(limits = c(-0.336, 1.30), expand = c(0, 0)) +
    scale_y_reverse(limits = common_ymax * c(0.942, -0.058), expand = c(0, 0)) +
    theme_void(base_family = "Arial") +
    theme(plot.margin = margin(0, 0, 0, 0))
}

P_sankey <- wrap_plots(lapply(names(species_labels), plot_ko_sankey), ncol = 1)

if (interactive()) print(P_sankey)

## Human AArchetypes A and B and plant AArchetype a
aa <- c("A", "R", "DN", "C", "EQ", "G", "H", "I", "L", "K",
        "M", "F", "P", "S", "T", "W", "Y", "V")
species <- c(ath = "Arabidopsis thaliana", carb = "Coffea arabica",
             sot = "Solanum tuberosum")
groups <- c("Human_A", "Human_B", unname(species))

diet_patterns <- read_excel("data/AA_diets_mol.xlsx") %>%
  rename(DN = `D+N`, EQ = `E+Q`)
diet_order <- sort(diet_patterns$Diet)

human <- read_excel("data/Combined_genes_in_pathways.xlsx") %>%
  filter(Cluster %in% c("A", "B")) %>%
  mutate(group = paste0("Human_", Cluster), Gene = as.character(Gene))

plants <- lapply(names(species), function(org) {
  org_dir <- file.path("data", "Organisms", org)
  pathways <- read.xlsx(file.path(org_dir, paste0(org, "_AA_enrichment_score.xlsx"))) %>%
    filter(cluster == 1) %>%
    pull(Pathway)
  read.xlsx(file.path(org_dir, paste0(org, "_AA_composition.xlsx"))) %>%
    filter(Pathway %in% pathways) %>%
    mutate(group = species[[org]], Gene = as.character(Gene))
})

# Keep one profile per gene within each group and express all profiles as mol%.
genes <- bind_rows(human, bind_rows(plants)) %>%
  distinct(group, Gene, .keep_all = TRUE) %>%
  mutate(group = factor(group, levels = groups), DN = D + N, EQ = E + Q) %>%
  select(group, Gene, all_of(aa)) %>%
  arrange(group, Gene)

gene_mat <- as.matrix(genes[, aa])
gene_mat <- gene_mat / rowSums(gene_mat) * 100
diet_mat <- as.matrix(diet_patterns[, aa])

## Figure 4e: median enzyme-to-diet distances
diet_group_summary <- lapply(seq_len(nrow(diet_mat)), function(i) {
  data.frame(
    Diet = diet_patterns$Diet[i],
    group = genes$group,
    distance = sqrt(rowSums(sweep(gene_mat, 2, diet_mat[i, ], "-")^2))
  )
}) %>%
  bind_rows() %>%
  group_by(Diet, group) %>%
  summarise(n_genes = n(), median_distance = median(distance), .groups = "drop") %>%
  mutate(Diet = factor(Diet, levels = diet_order)) %>%
  group_by(Diet) %>%
  mutate(closest = median_distance == min(median_distance)) %>%
  ungroup()

group_cols <- setNames(c("#EB776A", "#F4D77A", "#87B97F", "#78AAD0", "#B69ACD"), groups)
group_labels <- expression("Human AArchetype A", "Human AArchetype B",
                           italic("Arabidopsis thaliana") * " (ath)",
                           italic("Coffea arabica") * " (carb)",
                           italic("Solanum tuberosum") * " (sot)")
axis_labels <- c("Human A", "Human B", paste(names(species), "AArchetype a"))

plot_theme <- theme_classic(base_family = "Arial") +
  theme(
    aspect.ratio = 1,
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.8)
  )

P_plant_diet <- ggplot(diet_group_summary, aes(group, Diet)) +
  geom_point(aes(colour = group, size = median_distance), shape = 16,
             position = position_nudge(x = -0.20)) +
  geom_point(data = filter(diet_group_summary, closest),
             aes(size = median_distance), shape = 1, stroke = 0.9,
             position = position_nudge(x = -0.20), show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.2f", median_distance),
                fontface = ifelse(closest, "bold", "plain")),
            nudge_x = 0.06, hjust = 0, size = 4.1, family = "Arial") +
  scale_radius(name = "Median distance", range = c(3, 14.5), limits = c(7, 12.5),
               breaks = c(8, 10, 12)) +
  scale_colour_manual(name = "Group", values = group_cols, breaks = groups, labels = group_labels) +
  scale_x_discrete(breaks = groups, labels = axis_labels, expand = expansion(add = 0.55)) +
  labs(title = "Median distance in AA composition between\nhuman dietary patterns and species-specific AArchetypes",
       x = NULL, y = NULL) +
  guides(
    size = guide_legend(order = 1, override.aes = list(colour = "#333333")),
    colour = guide_legend(order = 2, override.aes = list(size = 5))
  ) +
  plot_theme +
  theme(
    plot.title = element_text(size = 25.5, lineheight = 1),
    axis.text.x = element_text(size = 19, colour = "black", angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 19, colour = "black"),
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 18),
    legend.key.height = grid::unit(20, "pt"),
    legend.key.spacing.y = grid::unit(1, "pt")
  )

if (interactive()) print(P_plant_diet)

## Supplementary Figure 4b: PCA of enzymes and dietary patterns
pca <- prcomp(rbind(gene_mat, diet_mat), center = TRUE, scale. = TRUE)
variance <- pca$sdev^2 / sum(pca$sdev^2)
enzyme_rows <- seq_len(nrow(genes))
enzyme_scores <- data.frame(group = genes$group, pca$x[enzyme_rows, 1:2])
diet_scores <- data.frame(group = diet_patterns$Diet, pca$x[-enzyme_rows, 1:2])

diet_cols <- c(
  "Mediterranean" = "#89CBC0", "Japanese" = "#EC6619", "Vegetarian" = "#BBB7D6",
  "Plant-based" = "#422717", "DASH" = "#7EABCA", "Paleo" = "#F4AF62",
  "Ketogenic" = "#ADD26A", "Atkins" = "#F6CADE", "American" = "#D9D9D9", "USDA" = "#B37CB3"
)
pca_labels <- c(group_labels[1:2],
                expression(italic("Arabidopsis thaliana") * " AArchetype a",
                           italic("Coffea arabica") * " AArchetype a",
                           italic("Solanum tuberosum") * " AArchetype a"),
                diet_order)

P_PCA <- ggplot() +
  geom_point(data = arrange(enzyme_scores, desc(group)), aes(PC1, PC2, colour = group), size = 1.1, alpha = 0.28) +
  stat_ellipse(data = enzyme_scores, aes(PC1, PC2, colour = group, group = group),
               level = 0.80, linewidth = 0.9, show.legend = FALSE) +
  geom_point(data = diet_scores, aes(PC1, PC2), shape = 24, colour = "white",
             fill = "white", size = 3.9, stroke = 0.6, show.legend = FALSE) +
  geom_point(data = diet_scores, aes(PC1, PC2, colour = group), shape = 2,
             size = 3.7, stroke = 1.1) +
  scale_colour_manual(name = NULL, values = c(group_cols, diet_cols),
                      breaks = c(groups, diet_order), labels = pca_labels) +
  labs(title = "PCA of AA composition in human and plant\nAArchetypes and dietary patterns",
       x = sprintf("PC1 (%.1f%%)", 100 * variance[1]),
       y = sprintf("PC2 (%.1f%%)", 100 * variance[2])) +
  guides(colour = guide_legend(override.aes = list(
    shape = c(rep(16, length(groups)), rep(2, length(diet_order))), size = 4, alpha = 1))) +
  plot_theme +
  theme(
    plot.title = element_text(size = 21, lineheight = 1),
    axis.title = element_text(size = 17),
    axis.text = element_text(size = 14, colour = "black"),
    legend.text = element_text(size = 15),
    legend.key.height = grid::unit(18, "pt"),
    legend.key.spacing.y = grid::unit(1, "pt")
  )

if (interactive()) print(P_PCA)

## Supplementary Figure 4c: enzymes in pathways matched to human AArchetype A
human_A <- read_excel("data/Combined_genes_in_pathways.xlsx") %>%
  filter(Cluster == "A") %>%
  mutate(Pathway = Pathway_ID)
human_A_ids <- unique(str_extract(human_A$Pathway, "\\d{5}$"))

## Species shown in the figure
plot_groups <- list(
  "Human reference" = "hsa_A",
  Animal = c("ptr", "gga", "mmu", "nve", "dre", "cel", "dme"),
  Plant = c("carb", "sot", "ath"),
  Bacteria = c("eco", "bsu"),
  Archaea = c("nmr", "mja")
)

species_table <- read_excel(file.path(organism_dir, "Organisms_SP_SC_MMP.xlsx")) %>%
  filter(org_code %in% unlist(plot_groups)) %>%
  transmute(org_code, species = str_trim(str_extract(lineage, "[^;]+$"))) %>%
  bind_rows(tibble(org_code = "hsa_A", species = "Human AArchetype A"))

# Match KEGG pathways before counting each enzyme once within a species.
read_matched_enzymes <- function(org) {
  if (org == "hsa_A") {
    composition <- human_A
  } else {
    file <- file.path(organism_dir, org, paste0(org, "_AA_composition.xlsx"))
    composition <- openxlsx::read.xlsx(file)
  }
  composition %>%
    mutate(pathway_id = str_extract(Pathway, "\\d{5}$")) %>%
    filter(pathway_id %in% human_A_ids) %>%
    distinct(Gene, .keep_all = TRUE) %>%
    mutate(DN = D + N, EQ = E + Q,
           aa_total = rowSums(across(all_of(aa))),
           across(all_of(aa), ~ .x / aa_total * 100)) %>%
    select(Gene, all_of(aa)) %>%
    mutate(org_code = org, Gene = as.character(Gene))
}

matched_enzymes <- lapply(species_table$org_code, read_matched_enzymes) %>%
  bind_rows() %>%
  left_join(species_table, by = "org_code")

# Each point is one enzyme's median distance to the ten diets.
enzyme_mat <- as.matrix(matched_enzymes[, aa])
distances <- apply(diet_mat, 1, function(diet) {
  sqrt(rowSums(sweep(enzyme_mat, 2, diet, "-")^2))
})
colnames(distances) <- diet_patterns$Diet
enzyme_distances <- matched_enzymes %>%
  select(org_code, species, Gene) %>%
  mutate(distance = apply(distances, 1, median))

# Diamonds mark the median across enzymes in each species.
species_distance_summary <- enzyme_distances %>%
  group_by(org_code, species) %>%
  summarise(n_enzymes = n(), median_distance = median(distance), .groups = "drop")

human_A_median <- species_distance_summary %>%
  filter(org_code == "hsa_A") %>%
  pull(median_distance)

trophic_colors <- c("Human reference" = "#E8897D",
                    Heterotroph = "#A58CBF", Autotroph = "#80B57B")

plot_species <- tibble(
  org_code = unlist(plot_groups, use.names = FALSE),
  Taxonomic_group = factor(rep(names(plot_groups), lengths(plot_groups)),
                           levels = names(plot_groups))
) %>%
  left_join(species_table, by = "org_code") %>%
  mutate(species = factor(species, levels = species),
         Trophic_mode = case_when(
           org_code == "hsa_A" ~ "Human reference",
           Taxonomic_group %in% c("Plant", "Archaea") ~ "Autotroph",
           TRUE ~ "Heterotroph"
         ))

plot_distance_main <- plot_species %>%
  inner_join(select(enzyme_distances, org_code, distance), by = "org_code")
plot_medians_main <- plot_species %>%
  inner_join(select(species_distance_summary, org_code, median_distance), by = "org_code")

P_species_diet_distance_all <- ggplot(plot_distance_main, aes(species, distance)) +
  geom_hline(yintercept = human_A_median, linetype = "dashed",
             color = "#666666", linewidth = 0.65) +
  geom_point(aes(color = Trophic_mode), shape = 16, size = 1.35, alpha = 0.40,
             position = position_jitter(width = 0.28, height = 0, seed = 123)) +
  geom_point(data = plot_medians_main, aes(y = median_distance),
             shape = 23, size = 3.8, fill = "#252525", color = "white", stroke = 0.5) +
  scale_y_continuous(breaks = seq(4, 22, by = 2),
                     expand = expansion(mult = c(0.045, 0.055))) +
  facet_grid(. ~ Taxonomic_group, scales = "free_x", space = "free_x", switch = "x",
             labeller = labeller(Taxonomic_group = function(x) ifelse(x == "Human reference", "", x))) +
  scale_x_discrete(expand = expansion(add = 0.45)) +
  scale_color_manual(
    values = trophic_colors, name = "Trophic mode",
    breaks = c("Heterotroph", "Autotroph", "Human reference"),
    guide = guide_legend(nrow = 1, title.position = "left",
                         override.aes = list(size = 3, alpha = 1))) +
  labs(title = "Median AA composition distance to dietary patterns for enzymes\nin pathways matched to human AArchetype A",
       x = NULL, y = "Median Euclidean distance") +
  theme_classic(base_family = "Arial") +
  theme(
    plot.title = element_text(size = 21, lineheight = 1, margin = margin(b = 7)),
    axis.title.y = element_text(size = 16, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.text.x = element_text(size = 13, angle = 49, hjust = 1, vjust = 1, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.9),
    axis.ticks.x = element_blank(),
    axis.ticks.y = element_line(color = "black", linewidth = 0.7),
    strip.clip = "off",
    strip.text.x.bottom = element_text(size = 15, face = "bold", color = "black",
                                       margin = margin(t = 6, b = 5)),
    strip.background = element_blank(),
    panel.spacing.x = grid::unit(1, "lines"),
    legend.position = "bottom",
    legend.box.spacing = grid::unit(0.1, "cm"),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 13),
    plot.margin = margin(10, 14, 10, 33)
  )

if (interactive()) print(P_species_diet_distance_all)
