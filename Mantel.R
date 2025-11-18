# 安装 linkET 包
# install.packages('devtools')
# devtools::install_github('Hy4m/linkET')

library(linkET)
library(ggplot2)
library(dplyr)

# 读取数据
micro <- read.delim('', row.names = 1)
env <- read.delim('', row.names = 1)
rownames(env)
head(env)

# 计算 Mantel 相关性
mantel <- mantel_test(
  spec = micro, 
  env = env, 
  spec_select = list(a = 1:1, b = 2:2, c = 3:3, d = 4:4), 
  mantel_fun = 'mantel'
)

# 根据相关系数和显著性设置标签
mantel <- mutate(mantel, 
                 rd = cut(r, breaks = c(-Inf, 0.3, 0.6, Inf), 
                          labels = c('< 0.3', '0.3 - 0.6', '>= 0.6')),
                 pd = cut(p, breaks = c(-Inf, 0.01, 0.05, Inf), 
                          labels = c('< 0.01', '0.01 - 0.05', '>= 0.05'))
)

# 计算相关性矩阵
cor_matrix <- correlate(env, method = 'pearson')

# 绘制优化后的相关图
qcorrplot(cor_matrix, 
          type = 'upper', 
          diag = FALSE,
          grid_col = "grey50",
          grid_size = 0.2) +  
  # 使用 geom_tile 替代 geom_square
  geom_tile(aes(fill = r), color = NA, alpha = 0.8) +
  geom_mark(sep = '\n', size = 3.3) +  
  # 优化线条：平缓曲率+透明化避免重叠
  geom_couple(
    aes(color = pd, size = rd), 
    data = mantel, 
    curvature = 0.2,  # 更自然的曲线（0=直线，0.5=半圆）
    alpha = 0.5       # 轻微透明减少杂乱
  ) + 
  # 热图颜色渐变（保持原配色）
  scale_fill_gradientn(
    colors = c('#449945', '#78b9d2', '#fcd5b4', '#ea7827', '#c22f2f'), 
    limits = c(-1, 1),
    name = "Pearson's r"
  ) +  
  # 线条粗细映射（增强视觉区分）
  scale_size_manual(
    values = c(1.2, 2.2, 3.2),
    name = "Mantel's r"
  ) +  
  # 显著性颜色映射（红-橙-灰对比更清晰）
  scale_color_manual(
    values = c('#e74c3c', '#ea7827', '#3d5c6f'), 
    labels = c('p < 0.01', '0.01 ≤ p < 0.05', 'p ≥ 0.05'),
    name = "Mantel's p"
  ) +  
  # 图例优化
  guides(
    color = guide_legend(override.aes = list(size = 2)),
    size = guide_legend(),
    fill = guide_colorbar()
  ) +
  theme_minimal() +
  theme(
    # 去掉外框线和网格
    panel.border = element_blank(),
    axis.line = element_blank(),
    panel.grid = element_blank(),
    
    # 图例设置
    legend.position = "right",
    legend.key = element_blank(),
    
    # 坐标轴设置
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(hjust = 1),
    
    # 边距设置
    plot.margin = margin(10, 10, 10, 10)
  ) +
  # 确保图形比例正确
  coord_fixed()