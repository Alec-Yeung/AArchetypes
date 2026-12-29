library(readxl)
library(dplyr)
library(ggplot2)
library(patchwork)
library(grid)

## Molar masses (g/mol) for individual foods
# DN and EQ use the hydrolysis products Asp and Glu. One cystine gives two Cys equivalents.
aa_mw <- c(
  A = 89.09, R = 174.20, DN = 133.10, C = 240.30 / 2, EQ = 147.13,
  G = 75.07, H = 155.16, I = 131.17, L = 131.17, K = 146.19,
  M = 149.21, F = 165.19, P = 115.13, S = 105.09, T = 119.12,
  W = 204.23, Y = 181.19, V = 117.15)

## Food categories
AA_foods <- read_excel("data/AA_foods.xlsx")
AA_diets <- read_excel("data/AA_diets_mol.xlsx") %>%
  rename(DN = `D+N`, EQ = `E+Q`)

AA_foods_abbr <- AA_foods %>%
  rename(
    S = Serine,
    Y = Tyrosine,
    G = Glycine,
    F = Phenylalanine,
    P = Proline,
    DN = `Aspartate+Asparagine`,
    L = Leucine,
    I = Isoleucine,
    W = Tryptophan,
    R = Arginine,
    EQ = `Glutamate+Glutamine`,
    A = Alanine,
    V = Valine,
    T = Threonine,
    H = Histidine,
    K = Lysine,
    M = Methionine,
    C = Cystine
  )

aa <- names(aa_mw)

# Convert each food from mass to mol%, then average within its category.
food_mol <- AA_foods_abbr %>%
  mutate(across(all_of(aa), ~ .x / aa_mw[[cur_column()]]),
         aa_total = rowSums(across(all_of(aa)), na.rm = TRUE)) %>%
  filter(aa_total > 0) %>%
  mutate(across(all_of(aa), ~ .x / aa_total * 100))
food_category_AA <- food_mol %>%
  group_by(`Food category`) %>%
  summarise(across(all_of(aa), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

## Figure 4c: AArchetype A enzymes and dietary references
genes_A <- read_excel("data/Combined_genes_in_pathways.xlsx") %>%
  filter(Cluster == "A") %>%
  distinct(Gene, .keep_all = TRUE) %>%
  mutate(DN = D + N, EQ = E + Q)
gene_mat <- as.matrix(genes_A[, aa])
gene_mat <- gene_mat / rowSums(gene_mat) * 100

references <- bind_rows(
  AA_diets %>% rename(Reference = Diet) %>% mutate(Type = "Dietary pattern"),
  food_category_AA %>% rename(Reference = `Food category`) %>% mutate(Type = "Food category")
)
ref_mat <- as.matrix(references[, aa])
distance_combined <- lapply(seq_len(nrow(ref_mat)), function(i) {
  data.frame(
    Reference = references$Reference[i],
    Type = references$Type[i],
    Gene = genes_A$Gene,
    distance = sqrt(rowSums(sweep(gene_mat, 2, ref_mat[i, ], "-")^2))
  )
}) %>% bind_rows()

reference_summary <- distance_combined %>%
  group_by(Type, Reference) %>%
  summarise(
    median_distance = median(distance, na.rm = TRUE),
    q25 = quantile(distance, 0.25, na.rm = TRUE),
    q75 = quantile(distance, 0.75, na.rm = TRUE),
    .groups = "drop")

reference_order <- reference_summary %>%
  mutate(Type = factor(Type,levels = c("Dietary pattern", "Food category"))) %>%
  arrange(Type,desc(median_distance)) %>%
  pull(Reference)
distance_combined <- distance_combined %>%
  mutate(
    Reference = factor(
      Reference,
      levels = reference_order))

# Font sizes
title_size      <- 26
axis_title_size <- 20
axis_text_size  <- 14.0

P_violin <- ggplot(distance_combined,
  aes(
    x = distance,
    y = Reference,
    fill = Type)) +
  geom_violin(
    scale = "width",
    trim = FALSE,
    alpha = 0.85,
    color = NA) +
  geom_boxplot(
    width = 0.16,
    outlier.shape = NA,
    linewidth = 0.45,
    fill = "white",
    color = "black") +
  scale_fill_manual(
    values = c(
      "Dietary pattern" = "#C99AA4",
      "Food category" = "#91AEC2"))+
  facet_grid(
    Type ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y") +
  scale_x_continuous(
    breaks = seq(5, 35, 5), expand = expansion(mult = c(0.02, 0.055))) +
  labs(
    title = "Amino acid composition distance to AArchetype A enzymes",
    x = "Euclidean distance to AArchetype A enzymes",
    y = NULL) +
  theme_classic(base_family = "Arial") +
  theme(
    legend.position = "none",
    plot.title.position = "plot",
    plot.title = element_text(
      size = title_size,
      face = "plain",
      hjust = 0.5,
      margin = margin(b = 9)),
    axis.title.x = element_text(
      size = axis_title_size,
      margin = margin(t = 8)),
    axis.text.x = element_text(
      size = axis_text_size,
      color = "black"),
    axis.text.y = element_text(
      size = axis_text_size,
      color = "black",
      angle = 0,
      hjust = 1),
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(
      angle = 90,
      size = axis_title_size,
      margin = margin(r = 6)),
    axis.line = element_line(
      linewidth = 1.3,
      color = "black"),
    axis.ticks = element_line(
      linewidth = 0.8,
      color = "black"),
    plot.margin = margin(
      t = 10,
      r = 20,
      b = 10,
      l = 10)
  )
## Figure 4c_2: enzyme-level paired comparison
enzyme_level_comparison <- distance_combined %>%
  group_by(Gene, Type) %>%
  summarise(
    median_distance = median(distance, na.rm = TRUE),
    .groups = "drop") %>%
  tidyr::pivot_wider(
    names_from = Type,
    values_from = median_distance)
wilcox_ci <- wilcox.test(
  enzyme_level_comparison$`Dietary pattern`,
  enzyme_level_comparison$`Food category`,
  paired = TRUE,
  alternative = "two.sided",
  exact = FALSE,
  conf.int = TRUE,
  conf.level = 0.95)

# Points summarize dietary patterns or food categories. The test pairs enzymes.
reference_summary$Type <- factor(reference_summary$Type,
                                 levels = c("Dietary pattern", "Food category"))
P_boxplot <- ggplot(reference_summary, aes(Type, median_distance, fill = Type)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.45, linewidth = 0.45) +
  geom_point(position = position_jitter(width = 0.12, height = 0, seed = 406),
             size = 1.05, alpha = 0.8) +
  scale_fill_manual(values = c("Dietary pattern" = "#C99AA4", "Food category" = "#91AEC2")) +
  scale_x_discrete(labels = c("Dietary\npattern", "Food\ncategory")) +
  scale_y_continuous(breaks = seq(5, 25, 5)) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_family = "Arial") +
  theme(legend.position = "none", axis.text = element_text(size = 10, colour = "black"),
        axis.text.x = element_text(size = 8.6),
        axis.ticks.length = unit(2, "pt"), plot.margin = margin(2, 2, 2, 2))

p_label <- strsplit(sprintf("%.2e", wilcox_ci$p.value), "e")[[1]]
inset <- grobTree(
  roundrectGrob(width = 0.99, height = 0.99, r = unit(0.08, "snpc"),
                gp = gpar(fill = "white", col = "grey55", lwd = 1.6)),
  recordGrob(grid.draw(ggplotGrob(p)), list(p = P_boxplot),
             vp = viewport(x = 0.24, width = 0.44, height = 0.91)),
  textGrob("Median distance", x = 0.49, y = 0.78, just = "left",
           gp = gpar(fontfamily = "Arial", fontsize = 14)),
  textGrob(sprintf("Paired Wilcoxon test\n%d enzymes", nrow(enzyme_level_comparison)),
           x = 0.49, y = 0.49, just = "left",
           gp = gpar(fontfamily = "Arial", fontsize = 11.5, lineheight = 1.12)),
  textGrob(bquote(italic(P) == .(p_label[1]) %*% 10^.(as.integer(p_label[2]))),
           x = 0.49, y = 0.21, just = "left", gp = gpar(fontfamily = "Arial", fontsize = 12))
)
P_c <- P_violin + inset_element(inset, left = 0.565, bottom = 0.675,
                                right = 1, top = 0.985, align_to = "panel")
if (interactive()) print(P_c)

## Supplementary Figure 4a: paired distance differences
enzyme_level_comparison <- enzyme_level_comparison %>%
  mutate(
    delta = `Food category` - `Dietary pattern`)

# Font sizes
title_size      <- 23
axis_title_size <- 17
axis_text_size  <- 14
bin_width <- 0.075
peak <- max(table(ceiling(enzyme_level_comparison$delta / bin_width)))
P_delta <- ggplot(enzyme_level_comparison,
  aes(x = delta)) +
  geom_histogram(
    binwidth = bin_width,
    boundary = 0,
    fill = "grey70",
    color = "white",
    linewidth = 0.5) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.8) +
  annotate("text",
    x = 1.08,
    y = 0.86 * peak,
    label = paste0(
      "Median Δ = ",
      round(median(enzyme_level_comparison$delta, na.rm = TRUE), 2),
      "\nΔ > 0 for ",
      round(mean(enzyme_level_comparison$delta > 0, na.rm = TRUE) * 100, 1),
      "% of enzymes"),
    family = "Arial",
    size = 4.7,
    hjust = 0.5)+
  scale_y_continuous(breaks = seq(0, peak, 5)) +
  theme_classic(base_family = "Arial") +
  labs(
    title = "Enzyme-level distance difference",
    x = "Food median distance − Diet median distance",
    y = "Number of AArchetype A enzymes")+
  theme(
    aspect.ratio = 1,
    axis.title.x = element_text(size = axis_title_size),
    axis.title.y = element_text(size = axis_title_size),
    axis.text.x = element_text(size = axis_text_size),
    axis.text.y = element_text(size = axis_text_size),
    plot.title = element_text(size = title_size,face = "plain",hjust = 0.5),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1.8),
    axis.line = element_blank()
  )
if (interactive()) print(P_delta)
