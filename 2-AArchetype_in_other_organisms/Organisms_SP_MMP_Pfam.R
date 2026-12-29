rm(list = ls())
library(openxlsx)
library(dplyr)

###
# sp_mmp <- read.xlsx('Organisms_SP_SC_MMP.xlsx')
# sp_mmp$taxonomy_id <- as.character(sp_mmp$taxonomy_id)
# sp_mmp$log_p <- log(sp_mmp$`max-min.p-value`)
# 
# pfam <- read.xlsx('pfam/pfam_unique_counts.xlsx')
# 
# ###
# merge_data <- pfam %>% left_join(
#   sp_mmp, by = 'taxonomy_id'
# )

###
merge_data <- read.xlsx('Organisms_SP_SC_MMP.xlsx')

###
library(ggplot2)
library(ggrepel)

P <- ggplot(
  merge_data,
  aes(
    x = significant_part,
    y = log_p,
    color = family,
    shape = type
  )
) +
  geom_point(
    alpha = 0.85,
    size = 4
  ) +
  
  geom_text_repel(
    aes(label = org_code),
    size = 5.5,
    color = "black",
    show.legend = FALSE
  ) +
  
  scale_color_gradient(
    low = "#05357d", 
    high = "#f78b15", 
    name = "# protein family"
  ) +
  
  scale_shape_manual(
    values = c(
      "单" = 16,
      "多" = 8
    ),
    labels = c(
      "单" = "Unicellular",
      "多" = "Multicellular"
    ),
    name = "Organism type"
  ) +
  
  labs(
    title = "",
    x = "Ratio of significant part",
    y = "log(Max(min enrichment p-value))"
  ) +
  
  theme_minimal() +
  
  guides(
    color = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5
    ),
    shape = guide_legend(
      title.position = "top",
      title.hjust = 0.5,
      override.aes = list(
        size = 4,
        alpha = 1
      )
    )
  ) +
  
  theme(
    plot.title = element_text(size = 16, hjust = 0.5),
    axis.title.x = element_text(size = 15),
    axis.title.y = element_text(size = 15),
    axis.text.x = element_text(size = 14, color = "black"),
    axis.text.y = element_text(size = 14, color = "black"),
    legend.title = element_text(size = 14, color = "black"),
    legend.text = element_text(size = 13, color = "black"),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    ),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )+
  theme(
    aspect.ratio = 1 / 1
  )

P

cor.test(merge_data$significant_part, merge_data$log_p) 

ggsave(
  filename = "Org_sp_p_fam.pdf",
  plot = P,
  width = 7,
  height = 6
)










