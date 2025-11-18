# ------------- 第一步：加载依赖包（首次运行需安装） -------------
if (!require("tidyverse")) install.packages("tidyverse")
if (!require("vegan")) install.packages("vegan")
if (!require("ape")) install.packages("ape")
if (!require("RColorBrewer")) install.packages("RColorBrewer")
if (!require("multcompView")) install.packages("multcompView")
if (!require("patchwork")) install.packages("patchwork")

library(tidyverse)   # 数据处理
library(vegan)       # 计算Bray-Curtis距离
library(ape)         # PCoA分析
library(RColorBrewer)# 颜色方案
library(multcompView)# 显著性字母
library(patchwork)   # 拼图


# ------------- 第二步：读取与预处理数据 -------------
data_path <- ""  # 

df_raw <- read_tsv(
  data_path,
  col_types = cols(Species = col_character())  # 强制第一列为字符型
)

stopifnot(
  "第一列应为'Species'" = "Species" %in% colnames(df_raw),
  "至少包含2个样本列" = ncol(df_raw) >= 3
)


# ------------- 第三步：数据转置与分组 -------------
df <- df_raw %>%
  column_to_rownames("Species") %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column("sample") %>%
  mutate(
    Subtype = case_when(
      str_detect(sample, "^A") ~ "A",
      str_detect(sample, "^B") ~ "B",
      str_detect(sample, "^C") ~ "C"
    ),
    Subtype = factor(Subtype, levels = c("A", "B", "C"))
  )

group_counts <- table(df$Subtype)
stopifnot(
  "分组水平数不足（至少需要2组）" = sum(group_counts > 0) >= 2,
  "存在未匹配的样本" = sum(is.na(df$Subtype)) == 0
)


# ------------- 第四步：PCoA分析 -------------
species_matrix <- df %>% select(-sample, -Subtype)
bray_dist <- vegdist(species_matrix, method = "bray")
pcoa_result <- ape::pcoa(bray_dist, correction = "none")

pcoa_data <- data.frame(
  sample = df$sample,
  Subtype = df$Subtype,
  PC1 = pcoa_result$vectors[, "Axis.1"],
  PC2 = pcoa_result$vectors[, "Axis.2"]
)


# ------------- 第五步：主坐标图绘制（移除椭圆边界关键） -------------
explain_pc1 <- round(pcoa_result$values$Relative_eig[1] * 100, 2)
explain_pc2 <- round(pcoa_result$values$Relative_eig[2] * 100, 2)

# 自定义颜色方案（用户指定的RGB转换为十六进制）
color_palette <- c(
  "#2B6A99",  # RGB(43,106,153)
  "#F16C23",  # RGB(241,108,35)
  "#1B7C3D"   # RGB(27,124,61)
)

pcoa_plot <- ggplot(pcoa_data, aes(x = PC1, y = PC2)) +
  # 样本点（颜色与分组绑定）
  geom_point(
    aes(color = Subtype, fill = Subtype),
    size = 4, shape = 21, stroke = 1
  ) +
  # 置信椭圆（移除边界线条关键修改）
  stat_ellipse(
    aes(group = Subtype, fill = Subtype),  # 仅保留fill映射（填充色）
    geom = "polygon", 
    level = 0.90, 
    alpha = 0.15, 
    show.legend = FALSE,
    color = NA  # 新增参数：设置边界颜色为透明（无边界）
  ) +
  labs(
    x = paste0("PC1 (", explain_pc1, "%)"),
    y = paste0("PC2 (", explain_pc2, "%)"),
    title = "PCoA Analysis (Bray-Curtis Distance)"
  ) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "gray50") +
  geom_hline(yintercept = 0, linetype = "dotted", color = "gray50") +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black", face = "bold"),
    legend.position = "top",
    legend.title = element_blank()
  ) +
  scale_color_manual(values = color_palette) +  # 点颜色映射
  scale_fill_manual(values = color_palette)      # 椭圆填充色映射


# ------------- 第六步：PC轴方差分析与箱线图 -------------
add_significance <- function(data, axis) {
  anova_model <- aov(data[[axis]] ~ Subtype, data = data)
  tukey_test <- TukeyHSD(anova_model)
  letters <- multcompLetters4(anova_model, tukey_test)$Subtype$Letters
  letter_df <- data.frame(
    Subtype = names(letters),
    Letters = letters,
    stringsAsFactors = FALSE
  )
  max_vals <- data %>%
    group_by(Subtype) %>%
    summarise(max_val = max(!!sym(axis))) %>%
    left_join(letter_df, by = "Subtype")
  return(max_vals)
}

pc1_letters <- add_significance(pcoa_data, "PC1")
pc1_boxplot <- ggplot(pcoa_data, aes(x = Subtype, y = PC1, fill = Subtype)) +
  geom_boxplot(width = 0.6, color = "black", outlier.shape = 19) +
  geom_text(
    data = pc1_letters,
    aes(y = max_val + 0.02, label = Letters),
    size = 4, fontface = "bold"
  ) +
  scale_fill_manual(values = color_palette) +  # 使用自定义填充色
  coord_flip() +
  theme_bw() +
  theme(
    axis.text = element_text(face = "bold"),
    axis.title = element_blank()
  )

pc2_letters <- add_significance(pcoa_data, "PC2")
pc2_boxplot <- ggplot(pcoa_data, aes(x = Subtype, y = PC2, fill = Subtype)) +
  geom_boxplot(width = 0.6, color = "black", outlier.shape = 19) +
  geom_text(
    data = pc2_letters,
    aes(y = max_val + 0.02, label = Letters),
    size = 4, fontface = "bold"
  ) +
  scale_fill_manual(values = color_palette) +  # 使用自定义填充色
  theme_bw() +
  theme(
    axis.text = element_text(face = "bold"),
    axis.title = element_blank()
  )


# ------------- 第七步：PERMANOVA统计检验 -------------
permanova_result <- adonis2(
  species_matrix ~ Subtype,
  data = df,
  permutations = 999,
  method = "bray"
)

permanova_text <- sprintf(
  "PERMANOVA:\nDf = %d\nR² = %.3f\np = %.3f",
  permanova_result$Df[1],
  permanova_result$R2[1],
  permanova_result$`Pr(>F)`[1]
)

stats_plot <- ggplot() +
  geom_text(
    aes(x = 0.5, y = 0.5, label = permanova_text),
    size = 4, fontface = "bold"
  ) +
  theme_void()


# ------------- 第八步：拼图与输出 -------------
final_plot <- (pc1_boxplot + stats_plot) / (pcoa_plot + pc2_boxplot) +
  plot_layout(heights = c(1, 3), widths = c(3, 1), guides = "collect")

print(final_plot)
ggsave(
  "PCoA_analysis.png",
  plot = final_plot,
  width = 10, height = 8, dpi = 700
)

