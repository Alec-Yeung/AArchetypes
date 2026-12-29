rm(list = ls())
library(readxl)
library(dplyr)
library(ggplot2)
library(readr)

data <- read_excel("Organisms_SP_SC_MMP1.xlsx")

plot_data <- data %>%
  mutate(
    type = as.character(type),
    type = recode(
      type,
      "多" = "Multicellular organism",
      "单" = "Unicellular organism",
      "多细胞" = "Multicellular organism",
      "单细胞" = "Unicellular organism",
      "multicellular" = "Multicellular organism",
      "unicellular" = "Unicellular organism"
    ),
    type = factor(
      type,
      levels = c("Unicellular organism", "Multicellular organism")
    ),
    significant_part = parse_number(as.character(significant_part)),
    silhouette_coefficient = parse_number(as.character(silhouette_coefficient)),
    `max-min p-value` = parse_number(as.character(`max-min p-value`))
  ) %>%
  filter(
    !is.na(type),
    !is.na(significant_part),
    !is.na(silhouette_coefficient),
    !is.na(`max-min p-value`)
  )

plot_data$log_p = log(plot_data$`max-min p-value`)

P <- ggplot(
  plot_data,
  aes(
    x = significant_part,
    y = log_p,
    size = silhouette_coefficient,
    color = type
  )
) +
  geom_point(alpha = 0.85, shape = 16) +
  
  scale_size_continuous(
    name = "Average silhouette coefficient",
    range = c(2, 10),
    breaks = pretty(plot_data$silhouette_coefficient, n = 4)
  ) +
  
  scale_color_manual(
    values = c(
      "Unicellular organism" = "#ffc8c8",
      "Multicellular organism" = "#cf5149"
    )
  ) +
  
  labs(
    title = "Indicators of AArchetypes in organisms",
    x = "Ratio of significant part",
    y = "Max-min p-value",
    color = "Organism type"
  ) +
  
  theme_minimal() +
  guides(
    color = guide_legend(override.aes = list(size = 4))
  ) +
  theme(
    plot.title = element_text(size = 16, hjust = 0.5),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 13, color = "black"),
    axis.text.y = element_text(size = 13, color = "black"),
    legend.title = element_text(size = 14, color = "black"),
    legend.text = element_text(size = 13, color = "black"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) 
  
  # 这里是 p = 0.05 的显著性参考线
  # geom_hline(
  #   yintercept = 0.05,
  #   linetype = "dashed",
  #   color = "black",
  #   linewidth = 1
  # )

P

ggsave(
  filename = "AArchetypes_indicators2.pdf",
  plot = P,
  width = 8,
  height = 6
)

ggsave(
  filename = "AArchetypes_indicators.png",
  plot = P,
  width = 7,
  height = 6,
  dpi = 300
)



###########################################
library(ggrepel)

P <- ggplot(
  plot_data,
  aes(
    x = significant_part,
    y = log_p,
    color = type
  )
) +
  geom_point(alpha = 0.85, shape = 16, size = 4) +
  
  geom_text_repel(
    aes(label = org_code),
    size = 4,
    color = "black",
    show.legend = FALSE
  ) +
  
  scale_color_manual(
    values = c(
      "Unicellular organism" = "#ffc8c8",
      "Multicellular organism" = "#cf5149"
    )
  ) +
  
  labs(
    title = "Indicators of AArchetypes in organisms",
    x = "Ratio of significant part",
    y = "Max-min p-value",
    color = "Organism type"
  ) +
  
  theme_minimal() +
  guides(
    color = guide_legend(override.aes = list(size = 4))
  ) +
  theme(
    plot.title = element_text(size = 16, hjust = 0.5),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 13, color = "black"),
    axis.text.y = element_text(size = 13, color = "black"),
    legend.title = element_text(size = 14, color = "black"),
    legend.text = element_text(size = 13, color = "black"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )
P

ggsave(
  filename = "AArchetypes_indicators1.pdf",
  plot = P,
  width = 8,
  height = 6
)








