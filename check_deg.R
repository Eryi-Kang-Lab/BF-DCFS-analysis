library(tidyverse)

# 自动识别是否带.xls后缀
file2 <- list.files(
  "data",
  pattern = "^PreDC2LPS_vs_LPS(\\.xls)?$",
  full.names = TRUE
)[1]

file3 <- list.files(
  "data",
  pattern = "^PreDC3LPS_vs_LPS(\\.xls)?$",
  full.names = TRUE
)[1]

file_cor <- list.files(
  "data",
  pattern = "^cor_heatmap(\\.xls)?$",
  full.names = TRUE
)[1]

print(file2)
print(file3)
print(file_cor)

# 读取两个差异表
deg2 <- read.delim(file2, check.names = FALSE)
deg3 <- read.delim(file3, check.names = FALSE)

# 查看列名
print("PreDC2LPS vs LPS列名：")
print(colnames(deg2))

print("PreDC3LPS vs LPS列名：")
print(colnames(deg3))

# 看一下前几行
head(deg2)
head(deg3)