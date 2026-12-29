rm(list = ls())
library(openxlsx)
library(ggplot2)
library(ggpubr)

input_dir <- "aarchetype_idr"
output_dir <- file.path(input_dir, "cluster_idr")

if (!dir.exists(output_dir)) {
  dir.create(output_dir)
}

xlsx_files <- list.files(
  input_dir,
  pattern = "_gene_cluster\\.xlsx$",
  full.names = TRUE
)

for (file in xlsx_files) {
  
  plot_data <- read.xlsx(file)
  
  ## 去掉缺失值
  plot_data <- plot_data[complete.cases(plot_data[, c("cluster", "idr_ratio")]), ]
  
  ## cluster按编号排序
  plot_data$cluster <- factor(
    plot_data$cluster,
    levels = sort(unique(plot_data$cluster))
  )
  
  ## 自动生成所有两两比较
  my_comparisons <- combn(levels(plot_data$cluster), 2, simplify = FALSE)
  
  org <- sub("_gene_cluster\\.xlsx", "", basename(file))
  
  P <- ggplot(
    plot_data,
    aes(x = cluster, y = idr_ratio)
  ) +
    geom_violin(
      width = 0.8,
      trim = TRUE,
      fill = "#adb5bd",
      color = "white",
      drop = FALSE
    ) +
    geom_boxplot(
      width = 0.1,
      outlier.colour = NA,
      fill = "white"
    ) +
    stat_compare_means(
      comparisons = my_comparisons,
      method = "wilcox.test",
      label = "p.signif",
      size = 6,
      bracket.size = 0.5,
      tip.length = 0.02,
      step.increase = 0.08
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(size = 18, hjust = 0.5),
      axis.title.y = element_text(size = 17),
      axis.title.x = element_text(size = 17),
      axis.text.y = element_text(size = 16, color = "black"),
      axis.text.x = element_text(size = 16, color = "black"),
      panel.border = element_rect(
        color = "black",
        linewidth = 1,
        fill = NA
      ),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "none",
      aspect.ratio = 1
    ) +
    labs(
      title = paste0(org),
      x = "Cluster",
      y = "IDR ratio"
    )
  
  ggsave(
    filename = file.path(output_dir, paste0(org, "_idr_ratio_violin.pdf")),
    plot = P,
    width = 6,
    height = 6
  )
}

