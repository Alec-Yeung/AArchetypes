rm(list = ls())
library(openxlsx)
library(dplyr)

results_dir <- "idrome_results/"

rows <- list()

# 遍历 idome_results 下的每个物种文件夹
org_dirs <- list.dirs(results_dir, recursive = FALSE, full.names = TRUE)

for (org_dir in sort(org_dirs)) {
  
  if (!dir.exists(org_dir)) {
    next
  }
  
  org_code <- basename(org_dir)
  tsv_file <- file.path(org_dir, paste0(org_code, "_idrome.tsv"))
  
  # 如果该物种没有对应结果文件，就跳过
  if (!file.exists(tsv_file)) {
    message("Skip ", org_code, ": ", tsv_file, " not found")
    next
  }
  
  # 读取 tsv
  df <- read.delim(tsv_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
  
  # 检查是否有 idr_ratio 这一列
  if (!"idr_ratio" %in% colnames(df)) {
    message("Skip ", org_code, ": no 'idr_ratio' column")
    next
  }
  
  # 计算该物种所有蛋白 idr_ratio 的中位数
  idr_ratio_median <- median(as.numeric(df$idr_ratio), na.rm = TRUE)
  
  rows[[length(rows) + 1]] <- data.frame(
    org_code = org_code,
    idr_ratio_median = idr_ratio_median
  )
}

organisms_idr_ratio <- do.call(rbind, rows)

###
sp_p <- read.xlsx('Organisms_SP_SC_MMP.xlsx')
pfam <- read.xlsx('pfam/pfam_unique_counts.xlsx')
pfam$taxonomy_id <- as.numeric(pfam$taxonomy_id)

###
sp_p_pfam <- sp_p %>% left_join(
  pfam, by = 'taxonomy_id'
)

merge_df <- sp_p_pfam %>% left_join(
  organisms_idr_ratio, by = 'org_code'
)

merge_df$log_p <- log(merge_df$`max-min.p-value`)

# write.xlsx(merge_df, 'Organisms_SP_SC_MMP.xlsx')

###
library(ggplot2)
library(ggrepel)

# 计算相关性
cor_result <- cor.test(
  merge_df$idr_ratio_median, 
  merge_df$log_p, 
  use = "complete.obs",
  method = "pearson"
)

r_value <- round(cor_result$estimate, 3)
p_value <- signif(cor_result$p.value, 3)

# 画散点图
P <- ggplot(
  merge_df,
  aes(
    x = idr_ratio_median,
    y = log_p
  )
) +
  geom_point(alpha = 0.85, shape = 16, size = 4) +
  
  geom_text_repel(
    aes(label = org_code),
    size = 4,
    color = "black",
    show.legend = FALSE
  ) +
  
  # geom_smooth(
  #   method = "lm",
  #   se = TRUE,
  #   color = "black",
  #   linewidth = 0.8
  # ) +
  
  labs(
    title = "",
    subtitle = paste0("Pearson's r = ", r_value, ", p = ", p_value),
    x = "IDR ratio median",
    y = "log p"
  ) +
  
  theme_minimal() +
  theme(
    plot.title = element_text(size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 14, hjust = 0.5, color = "black"),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 13, color = "black"),
    axis.text.y = element_text(size = 13, color = "black"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

P

###
ggsave(
  filename = "IDR_p.pdf",
  plot = P,
  width = 6,
  height = 6
)






