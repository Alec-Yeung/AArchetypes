library(readxl)
library(dplyr)
library(ggplot2)
library(Rtsne)

## Enzyme and dietary amino acid profiles
aa <- c("A","R","DN","C","EQ","G","H","I","L","K","M","F","P","S","T","W","Y","V")
AA_diets <- read_excel("data/AA_diets_mol.xlsx") %>%
  rename(DN = `D+N`, EQ = `E+Q`)
genes <- read_excel("data/Combined_genes_in_pathways.xlsx") %>%
  distinct(Cluster, Gene, .keep_all = TRUE) %>%
  mutate(DN = D + N, EQ = E + Q)
gene_mat <- as.matrix(genes[, aa])
gene_mat <- gene_mat / rowSums(gene_mat) * 100
diet_mat <- as.matrix(AA_diets[, aa])

## Figure 4a: t-SNE of enzymes and dietary patterns
X <- rbind(gene_mat, diet_mat)
archetypes <- c("A","B","C","D")
diet_order <- c("Vegetarian","USDA","Plant-based","Paleo","Mediterranean",
                "Ketogenic","Japanese","DASH","Atkins","American")
all_levels <- c(archetypes, diet_order)
human_labels <- paste("Human AArchetype", archetypes)
legend_labels <- c(human_labels, diet_order)
archetype_cols <- c(A = "#EB776A", B = "#F4D77A", C = "#E9A355", D = "#A8B0D4")
diet_cols <- c(Mediterranean="#89CBC0", Japanese="#EC6619", Vegetarian="#BBB7D6",
               "Plant-based"="#422717", DASH="#7EABCA", Paleo="#F4AF62",
               Ketogenic="#ADD26A", Atkins="#F6CADE", American="#D9D9D9", USDA="#B37CB3")
all_cols <- c(archetype_cols, diet_cols)
shape_values <- setNames(c(rep(16,4),rep(2,10)), all_levels)

set.seed(11)
tsne_result <- Rtsne(X, dims = 2, perplexity = 30, max_iter = 1000,
                     eta = 200, exaggeration_factor = 12, theta = 0.5,
                     pca = TRUE, check_duplicates = FALSE, num_threads = 1)
# Rotate both axes together for display.
tsne_df <- data.frame(
  Cluster = factor(c(genes$Cluster, AA_diets$Diet), levels = all_levels),
  tSNE1 = -tsne_result$Y[, 1], tSNE2 = -tsne_result$Y[, 2])
enzyme_points <- filter(tsne_df, Cluster %in% archetypes)
diet_points <- filter(tsne_df, Cluster %in% diet_order)

P_a <- ggplot(tsne_df, aes(tSNE1, tSNE2)) +
  geom_point(data = enzyme_points, aes(color = Cluster, shape = Cluster),
             size = 1.4, alpha = 0.48) +
  stat_ellipse(
    data = enzyme_points, aes(colour = Cluster, group = Cluster),
    level = 0.80, type = "t", linewidth = 0.9,
    linetype = "solid", show.legend = FALSE) +
  geom_point(data = diet_points, shape = 24, colour = "white", fill = "white",
             size = 3.9, stroke = 0.6, show.legend = FALSE) +
  geom_point(data = diet_points, aes(color = Cluster, shape = Cluster),
             size = 3.7, stroke = 1.1) +
  scale_color_manual(values = all_cols, name = NULL, labels = legend_labels, drop = FALSE) +
  scale_shape_manual(values = shape_values, name = NULL, labels = legend_labels, drop = FALSE) +
  labs(title = "t-SNE of AA composition in human\nAArchetypes and dietary patterns",
       x = "t-SNE 1", y = "t-SNE 2") +
  guides(color = guide_legend(override.aes = list(size = 4, stroke = 1.1, alpha = 1))) +
  theme_classic(base_size = 13, base_family = "Arial") +
  theme(plot.title = element_text(size = 25, lineheight = 1, margin = margin(b = 7)),
        axis.title = element_text(size = 18),
        axis.text = element_text(size = 12, color = "black"),
        legend.text = element_text(size = 17),
        legend.key.height = grid::unit(19, "pt"),
        legend.position = "right",
        legend.margin = margin(0, 2, 0, 0),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1.5),
        axis.line = element_blank())
# Use the same length per t-SNE unit on each axis. Include every ellipse in the panel.
curves <- ggplot_build(P_a)$data[[2]]
xr <- range(tsne_df$tSNE1, curves$x)
yr <- range(tsne_df$tSNE2, curves$y)
offset <- c(-0.55, 0.55) * max(diff(xr), diff(yr))
P_a <- P_a + coord_fixed(xlim = mean(xr) + offset, ylim = mean(yr) + offset, expand = FALSE)
if (interactive()) print(P_a)

## Figure 4b: enzyme-to-diet distances by AArchetype
diet_gene_distance <- lapply(seq_len(nrow(diet_mat)), function(i) {
  data.frame(
    Diet = AA_diets$Diet[i],
    AArchetype = genes$Cluster,
    Gene = genes$Gene,
    distance = sqrt(rowSums(sweep(gene_mat, 2, diet_mat[i, ], "-")^2))
  )
}) %>% bind_rows()

diet_archetype_summary <- diet_gene_distance %>%
  group_by(Diet, AArchetype) %>%
  summarise(median_distance = median(distance), .groups = "drop") %>%
  mutate(AArchetype = factor(AArchetype, levels = archetypes),
         Diet = factor(Diet, levels = rev(diet_order))) %>%
  group_by(Diet) %>%
  mutate(closest = median_distance == min(median_distance)) %>%
  ungroup()

P_b <- ggplot(diet_archetype_summary, aes(AArchetype, Diet)) +
  geom_point(aes(size = median_distance, colour = AArchetype), shape = 16,
             position = position_nudge(x = -0.20)) +
  geom_point(data = filter(diet_archetype_summary, closest),
             aes(size = median_distance), shape = 1, stroke = 0.9,
             position = position_nudge(x = -0.20), show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.2f", median_distance),
                fontface = ifelse(closest, "bold", "plain")),
            nudge_x = 0.06, hjust = 0, size = 4.1, family = "Arial") +
  scale_radius(name = "Median distance", range = c(3, 14.5), limits = c(7, 12.5),
               breaks = c(8, 10, 12)) +
  scale_x_discrete(expand = expansion(add = 0.55)) +
  scale_colour_manual(name = "Group", values = archetype_cols, labels = human_labels) +
  labs(title = "Median distance in AA composition between\nhuman dietary patterns and AArchetypes",
       x = NULL, y = NULL) +
  guides(size = guide_legend(order = 1, override.aes = list(colour = "#333333")),
         colour = guide_legend(order = 2, override.aes = list(size = 4))) +
  theme_classic(base_family = "Arial") +
  theme(
    aspect.ratio = 1,
    plot.title = element_text(size = 25, lineheight = 1, margin = margin(b = 7)),
    axis.text = element_text(size = 17, color = "black"),
    axis.ticks = element_blank(),
    legend.title = element_text(size = 17),
    legend.text = element_text(size = 17),
    legend.key.height = grid::unit(19, "pt"),
    legend.margin = margin(0, 2, 0, 0),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.5),
    axis.line = element_blank()
  )
if (interactive()) print(P_b)
