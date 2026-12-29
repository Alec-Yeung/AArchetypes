rm(list = ls())
library(readxl)
library(dplyr)
library(openxlsx)
library(egg)
library(grid)

# # ================================
# # 1. 物种缩写列表
# # ================================
# species <- c('cin','nve',
#              'aqu','cci','pti','gga',
#              'dre','carb','ccz','xla','tgu',
#              'dmk','ape','phu','det','mmy',
#              'bba','hpy','ctr','bbu','gsu',
#              'ote','dra','tma','tai','mja','tac',
#              'nmr','lak','lgi','smm',
#              'amj','pss','dha','cne','ecu','sot')
# 
# # ================================
# # 2. 20种标准氨基酸列
# # ================================
# aa_cols <- c(
#   "A", "C", "D", "E", "F",
#   "G", "H", "I", "K", "L",
#   "M", "N", "P", "Q", "R",
#   "S", "T", "V", "W", "Y"
# )
# 
# # ================================
# # 3. 读取物种 type 信息
# # ================================
# organism_info <- read_excel("Organisms_SP_SC_MMP.xlsx") %>%
#   select(org_code, type) %>%
#   mutate(
#     org_code = as.character(org_code),
#     type = case_when(
#       type == "多" ~ "multicellular",
#       type == "单" ~ "unicellular",
#       TRUE ~ NA_character_
#     )
#   ) %>%
#   distinct(org_code, .keep_all = TRUE)
# 
# # ================================
# # 4. 遍历 species 里面指定的物种文件夹
# # ================================
# all_species_pathway_mean <- lapply(species, function(species_id) {
#   
#   message("正在处理物种: ", species_id)
#   
#   # 当前物种文件夹路径
#   sp_dir <- file.path(".", species_id)
#   
#   # 如果物种文件夹不存在，跳过
#   if (!dir.exists(sp_dir)) {
#     message("物种文件夹不存在，跳过: ", species_id)
#     return(NULL)
#   }
#   
#   # 获取该物种的 type
#   species_type <- organism_info %>%
#     filter(org_code == species_id) %>%
#     pull(type)
#   
#   if (length(species_type) == 0) {
#     message("Organisms_SP_SC_MMP.xlsx 中找不到该物种 type: ", species_id)
#     species_type <- NA_character_
#   }
#   
#   # 理论上的文件名，例如 cre/cre_AA_composition.xlsx
#   aa_file <- file.path(sp_dir, paste0(species_id, "_AA_composition.xlsx"))
#   
#   # 如果严格匹配的文件不存在，则在该物种文件夹下搜索 _AA_composition.xlsx
#   if (!file.exists(aa_file)) {
#     aa_file_found <- list.files(
#       path = sp_dir,
#       pattern = "_AA_composition\\.xlsx$",
#       full.names = TRUE
#     )
#     
#     if (length(aa_file_found) == 0) {
#       message("没有找到 AA_composition 文件，跳过: ", species_id)
#       return(NULL)
#     }
#     
#     aa_file <- aa_file_found[1]
#   }
#   
#   message("读取文件: ", aa_file)
#   
#   # 读取该物种的 AA composition 表
#   df <- read_excel(aa_file)
#   
#   # 检查 Pathway 列是否存在
#   if (!"Pathway" %in% colnames(df)) {
#     message("文件缺少 Pathway 列，跳过: ", species_id)
#     return(NULL)
#   }
#   
#   # 检查20种氨基酸列是否齐全
#   missing_cols <- setdiff(aa_cols, colnames(df))
#   
#   if (length(missing_cols) > 0) {
#     message(
#       "物种 ", species_id, " 缺少这些氨基酸列: ",
#       paste(missing_cols, collapse = ", "),
#       "，跳过"
#     )
#     return(NULL)
#   }
#   
#   # 确保20种氨基酸列是数值型
#   df <- df %>%
#     mutate(
#       across(
#         all_of(aa_cols),
#         ~ as.numeric(.)
#       )
#     )
#   
#   # 按 Pathway 分组，计算每条通路内所有蛋白的平均氨基酸比例
#   pathway_mean <- df %>%
#     group_by(Pathway) %>%
#     summarise(
#       across(
#         all_of(aa_cols),
#         ~ mean(.x, na.rm = TRUE)
#       ),
#       .groups = "drop"
#     ) %>%
#     mutate(
#       species = species_id,
#       type = species_type
#     ) %>%
#     select(species, type, Pathway, all_of(aa_cols))
#   
#   return(pathway_mean)
#   
# }) %>%
#   bind_rows()
# 
# # ================================
# # 5. 输出总表
# # ================================
# write.xlsx(
#   all_species_pathway_mean,
#   file = "Organisms_pathway_AA_composition.xlsx",
#   rowNames = FALSE
# )

#################################
library(ggplot2)

all_species_pathway_mean <- read.xlsx('Organisms_pathway_AA_composition.xlsx')

# ================================
# 1. 准备 MDS 数据
# ================================
mds_input <- all_species_pathway_mean %>%
  filter(!is.na(type)) %>%
  mutate(
    type = factor(type, levels = c("unicellular", "multicellular"))
  )

# ================================
# 2. 提取20种氨基酸比例矩阵
# ================================
aa_cols <- c(
  "A", "C", "D", "E", "F",
  "G", "H", "I", "K", "L",
  "M", "N", "P", "Q", "R",
  "S", "T", "V", "W", "Y"
)

aa_matrix <- mds_input %>%
  select(all_of(aa_cols)) %>%
  mutate(across(everything(), as.numeric))

# 去掉含 NA 的行
keep_rows <- complete.cases(aa_matrix)

aa_matrix <- aa_matrix[keep_rows, ]
mds_input <- mds_input[keep_rows, ]

# ================================
# 3. MDS分析
# ================================
mds_result <- cmdscale(
  dist(aa_matrix, method = "euclidean"),
  k = 2,
  eig = TRUE
)

# ================================
# 4. 整理结果
# ================================
mds_df <- mds_input %>%
  select(species, type, Pathway) %>%
  mutate(
    MDS1 = mds_result$points[, 1],
    MDS2 = mds_result$points[, 2]
  )

# 计算前两个维度解释比例
eig_values <- mds_result$eig
mds1_var <- eig_values[1] / sum(abs(eig_values))
mds2_var <- eig_values[2] / sum(abs(eig_values))

# ================================
# 5. 绘图
# ================================
p <- ggplot(
  mds_df,
  aes(x = MDS1, y = MDS2, color = type)
) +
  geom_point(
    size = 3,
    alpha = 1
  ) +
  scale_color_manual(
    values = c(
      "unicellular" = "#cc6d62",
      "multicellular" = "#adb5bd"
    )
  ) +
  labs(
    title = "Classical MDS of pathway amino acid composition across organisms",
    x = 'Dim 1',
    y = 'Dim 2'
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.3, size = 12),
    # legend.position = "none",
    axis.title.y = element_text(size = 12),
    axis.title.x = element_text(size = 12),
    axis.text.x = element_text(size = 12, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1.2
    )
  )

p

p_fixed <- egg::set_panel_size(
  p,
  width = unit(10, "cm"),
  height = unit(10, "cm")
)

grid.newpage()
grid.draw(p_fixed)

# ================================
# 6. 保存结果
# ================================
write.xlsx(
  mds_df,
  file = "MDS_organisms_pathways.xlsx",
  rowNames = FALSE
)

ggsave(
  "MDS_organisms_pathways.pdf",
  p,
  width = 6,
  height = 5
)









