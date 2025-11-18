# 载入所需的库
library(rdacca.hp)
library(UpSetVP)
library(vegan)
library(readxl)
library(ggplot2)

# 读取物种丰度数据，手动设置行名
mite <- read_excel("", sheet = 1)
rownames(mite) <- mite[[1]]  # 假设第一列是行名
mite <- mite[, -1]  # 移除第一列

# 读取环境数据

mite.env1 <- read_excel("", sheet = 1)
rownames(mite.env1) <- mite.env1[[1]]
mite.env1 <- mite.env1[, -1]

mite.env2 <- read_excel("", sheet = 1)
rownames(mite.env2) <- mite.env2[[1]]
mite.env2 <- mite.env2[, -1]

mite.env3 <- read_excel("", sheet = 1)
rownames(mite.env3) <- mite.env3[[1]]
mite.env3 <- mite.env3[, -1]

mite.env4 <- read_excel("", sheet = 1)
rownames(mite.env4) <- mite.env4[[1]]
mite.env4 <- mite.env4[, -1]

mite.env5 <- read_excel("", sheet = 1)
rownames(mite.env5) <- mite.env5[[1]]
mite.env5 <- mite.env5[, -1]

# 物种丰度数据的 Hellinger 转化
mite.hel <- decostand(mite, method = 'hellinger')

exp.list <- list(env1 = mite.env1, env2 = mite.env2, env3 = mite.env3, env4 = mite.env4, env5 = mite.env5)


# 基于 RDA 的方差分解和层次分割
mod <- rdacca.hp(mite.hel, exp.list, method = 'RDA', var.part = TRUE, type = 'adjR2', scale = FALSE)

# 生成 UpSet 图
upset_vp(mod, 
         plot.hp = TRUE,           # 是否显示高阶方差分解图
         order.part = "degree"     # 根据度排序图形
)


# Permutation 测试（去除重复的逗号）
permu.hp(mite.hel, exp.list, method = "RDA", type = "adjR2", permutations = 999)

