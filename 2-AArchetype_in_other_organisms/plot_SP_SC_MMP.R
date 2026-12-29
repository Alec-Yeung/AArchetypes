rm(list = ls())
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(readr)

df <- read_excel("Organisms_SP_SC_MMP.xlsx")

violin_data <- df %>%
  mutate(
    type = as.character(type),
    type = recode(
      type,
      "多" = "multicellular",
      "单" = "unicellular"
    ),
    type = factor(type, levels = c("unicellular", "multicellular")),
    
    significant_part = parse_number(as.character(significant_part)),
    silhouette_coefficient = parse_number(as.character(silhouette_coefficient)),
    max_min_p_value = parse_number(as.character(`max-min p-value`))
  ) %>%
  select(
    type,
    significant_part,
    silhouette_coefficient,
    max_min_p_value
  ) %>%
  pivot_longer(
    cols = c(
      significant_part,
      silhouette_coefficient,
      max_min_p_value
    ),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  mutate(
    Metric = factor(
      Metric,
      levels = c(
        "significant_part",
        "silhouette_coefficient",
        "max_min_p_value"
      ),
      labels = c(
        "significant part",
        "silhouette coefficient",
        "max-min p-value"
      )
    )
  ) %>%
  filter(!is.na(type), !is.na(Value))

P <- ggplot(
  violin_data,
  aes(x = type, y = Value, fill = type)
) +
  geom_violin(
    width = 0.8,
    trim = TRUE,
    fill = "#adb5bd",
    color = "white",
    drop = FALSE
  ) +
  geom_boxplot(
    width = 0.12,
    outlier.colour = NA,
    fill = "white"
  ) +
  facet_wrap(
    ~ Metric,
    nrow = 1,
    scales = "free_y"
  ) +
  theme_bw() +
  theme(
    strip.background = element_rect(
      fill = "white",
      color = "black",
      linewidth = 1
    ),
    strip.text = element_text(
      size = 15,
      color = "black"
    ),
    axis.title.y = element_text(size = 17),
    axis.text.y = element_text(size = 15, color = "black"),
    axis.text.x = element_text(size = 16, color = "black"),
    legend.position = "none",
    panel.border = element_rect(
      color = "black",
      linewidth = 1,
      fill = NA
    ),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.spacing = unit(0.8, "lines")
  ) +
  labs(
    x = "",
    y = ""
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  stat_compare_means(
    comparisons = list(c("unicellular", "multicellular")),
    method = "wilcox.test",
    method.args = list(exact = FALSE),
    label = "p.signif",
    size = 6,
    bracket.size = 0.5,
    vjust = 0.1,
    tip.length = 0.02
  )

P

ggsave(
  "SP_SC_MMP.pdf",
  P,
  width = 10,
  height = 4
)

ggsave(
  "SP_SC_MMP.jpg",
  P,
  width = 10,
  height = 4,
  dpi = 1000
)













