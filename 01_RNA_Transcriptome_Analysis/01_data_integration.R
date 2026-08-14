# ===========================
# 参数设置部分
# ===========================

# 设置工作目录
setwd("D:\\教程2025\\12.5分.113机器学习+shap\\14.数据合并去批次归一化")  # 设置工作目录

# 获取目录中所有的CSV文件
files = dir()  # 获取当前工作目录下的所有文件名
files = grep("\\.csv$", files, value = TRUE)  # 筛选出所有以 ".csv" 结尾的文件
cat("读取到以下文件:\n")
print(files)  # 打印文件列表，查看是否正确加载文件

# 判断是否找到符合条件的文件
if (length(files) == 0) {
  stop("没有找到任何符合条件的文件！")  # 如果没有找到符合条件的文件，终止执行
}

# ===========================
# 加载所需的R包
# ===========================

# 加载 `limma` 和 `sva` 包用于数据处理与批次效应校正
library(patchwork)
library(data.table)
library(limma)
library(ggplot2)
library(reshape2)
library(sva)   
library(tools)
library(ggpubr)
library(RColorBrewer)
# ===========================
# 初始化变量
# ===========================

# 创建一个空列表存储基因信息
geneList = list()  

# 进度条初始化
totalFiles = length(files)  # 计算总文件数
progressBar = txtProgressBar(min = 0, max = totalFiles, style = 3)  # 初始化进度条

# ===========================
# 读取文件并提取基因信息
# ===========================

# 遍历每个CSV文件，提取基因信息
for (i in 1:totalFiles) {
  
  file = files[i]  # 获取当前文件名
  
  # 跳过已处理的标准化前和标准化后的文件
  if (file %in% c("combined_raw_data.csv", "batch_corrected_data.csv")) next
  
  cat("正在处理文件:", file, "\n")  # 打印正在处理的文件
  
  # 读取CSV文件
  dataMatrix = read.csv(file, header = TRUE, check.names = FALSE)  
  geneNames = as.vector(dataMatrix[, 1])  # 提取基因名列
  uniqueGene = unique(geneNames)  # 去除重复的基因名
  
  # 从文件名中提取唯一标识符
  header = unlist(strsplit(file, "\\.|\\-"))
  geneList[[header[1]]] = uniqueGene  # 将基因名存入 geneList
  
  # 更新进度条
  setTxtProgressBar(progressBar, i)  # 更新进度条
  
}

# ===========================
# 计算共同基因
# ===========================

# 获取所有文件中的共同基因
commonGenes = Reduce(intersect, geneList)  # 获取交集基因
cat("共有", length(commonGenes), "个共同基因\n")

# ===========================
# 数据合并
# ===========================

# 创建数据框存储合并后的数据和批次信息
combinedData = data.frame()  
batchType = c()  

# 遍历每个文件，读取并合并数据
for (i in 1:totalFiles) {
  
  file = files[i]  # 获取当前文件名
  
  # 跳过已合并的标准化前和标准化后的文件
  if (file %in% c("combined_raw_data.csv", "batch_corrected_data.csv")) next
  
  # 从文件名中提取唯一标识符
  header = unlist(strsplit(file, "\\.|\\-"))
  
  # 读取表达矩阵数据
  rt = read.csv(file, header = TRUE, check.names = FALSE)
  rt = as.matrix(rt)  # 转换为矩阵格式
  rownames(rt) = rt[, 1]  # 设置行名为基因名
  expr = rt[, -1]  # 去除基因名列，仅保留表达数据
  dimnames = list(rownames(expr), colnames(expr))  # 设置行列名
  
  # 转换为数值矩阵并处理重复值
  numericData = matrix(as.numeric(as.matrix(expr)), nrow = nrow(expr), dimnames = dimnames)
  rt = avereps(numericData)  # 平均重复值处理
  
  # 修改列名，添加文件标识符
  colnames(rt) = paste0(header[1], "_", colnames(rt))
  
  # 合并当前数据到总数据框
  if (i == 1) {
    combinedData = rt[commonGenes, ]  # 第一个文件直接赋值
  } else {
    combinedData = cbind(combinedData, rt[commonGenes, ])  # 其余文件按列合并
  }
  
  batchType = c(batchType, rep(header[1], ncol(rt)))  # 用数据集名字
}

# ===========================
# 创建输出文件夹
# ===========================

# 创建一个名为 "Processed_Data" 的文件夹来存储输出文件
outputDir = "Processed_Data"
if (!dir.exists(outputDir)) {
  dir.create(outputDir)  # 如果文件夹不存在，则创建
  cat("已创建文件夹：", outputDir, "\n")
}

# ===========================
# 保存合并后的数据 - 合并前标准化
# ===========================

# 将合并后的数据保存为 CSV 文件
finalData = rbind(geneNames = colnames(combinedData), combinedData)
outputFileRaw = file.path(outputDir, "combined_raw_data.csv")
write.table(finalData, file = outputFileRaw, sep = ",", quote = FALSE, col.names = FALSE)
cat("标准化前数据已保存：", outputFileRaw, "\n")

# ===========================
# 批次效应校正 - 使用ComBat
# ===========================

# 对合并后的数据进行批次效应校正
correctedData = ComBat(combinedData, batchType, par.prior = TRUE)  # 使用ComBat进行批次效应校正
correctedData = rbind(geneNames = colnames(correctedData), correctedData)  # 添加基因名

# 保存批次效应校正后的数据
outputFileCorrected = file.path(outputDir, "batch_corrected_data.csv")
write.table(correctedData, file = outputFileCorrected, sep = ",", quote = FALSE, col.names = FALSE)
cat("批次效应校正后的数据已保存：", outputFileCorrected, "\n")




# 7. 高级PCA函数
pca_advanced_plot <- function(mat, batch_info, title, file=NULL){
  data_pca <- prcomp(t(mat), scale. = TRUE)
  pc_var   <- data_pca$sdev^2 / sum(data_pca$sdev^2)  # 方差解释比例
  pca_df <- data.frame(
    Sample = rownames(data_pca$x),
    PC1   = data_pca$x[,1],
    PC2   = data_pca$x[,2],
    Batch = factor(batch_info, levels=unique(batch_info))
  )
  n_batch <- length(unique(batch_info))
  mycol <- brewer.pal(min(n_batch, 8), "Set1")
  if(n_batch > 8) mycol <- colorRampPalette(brewer.pal(9,"Set1"))(n_batch)
  pc1_lab <- paste0("PC1 (", round(pc_var[1]*100, 1),"%)")
  pc2_lab <- paste0("PC2 (", round(pc_var[2]*100, 1),"%)")
  
  p <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Batch)) +
    geom_point(size=4, alpha=0.90) +
    stat_ellipse(aes(fill=Batch), geom="polygon", alpha=0.14, linetype=2, show.legend=FALSE) +
    scale_color_manual(values = mycol) +
    scale_fill_manual(values = mycol) +
    labs(title=title, x=pc1_lab, y=pc2_lab, color="Batch") +
    theme_bw(base_size=14) +
    theme(
      panel.grid.major = element_line(colour="gray90", linetype=2),
      legend.title = element_text(face="bold"),
      legend.background = element_rect(colour="black", fill=NA, size=0.25),
      plot.title = element_text(size=16, face="bold"),
      axis.title = element_text(face="bold")
    )
  if(!is.null(file)){
    ggsave(file, p, width=8, height=6)
  }
  return(p)
}

# 输出PCA PDF
# 为PCA分析准备数据
correctedDataForPCA <- as.matrix(correctedData[-1, ])  # 去除第一行基因名
mode(correctedDataForPCA) <- "numeric"  # 确保是数值矩阵

pca_advanced_plot(combinedData, batchType, "PCA Before Batch Effect Removal",
                  file.path(outputDir, "PCA_Advanced_Before_Batch_Removal.pdf"))
pca_advanced_plot(correctedDataForPCA, batchType, "PCA After Batch Effect Removal",
                  file.path(outputDir, "PCA_Advanced_After_Batch_Removal.pdf"))

# 8. 样本批次表
sample_batch_df <- data.frame(
  Sample = colnames(combinedData),  # 使用 combinedData
  Batch  = batchType,  # 使用 batchType
  stringsAsFactors = FALSE
)
write.table(
  sample_batch_df, file = file.path(outputDir, "sample_batch_info.txt"),  # 使用 outputDir
  sep = "\t", row.names = FALSE, quote = FALSE
)

# 9. PCA 得分表（合并前/后）
data_pca_before <- prcomp(t(combinedData), scale. = TRUE)  # 使用 combinedData
pca_score_before <- data.frame(
  Sample = colnames(combinedData),
  PC1 = data_pca_before$x[,1],
  PC2 = data_pca_before$x[,2],
  Batch = batchType
)
write.table(
  pca_score_before, file = file.path(outputDir, "PCA_scores_before.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

data_pca_after <- prcomp(t(correctedDataForPCA), scale. = TRUE)  # 使用处理后的校正数据
pca_score_after <- data.frame(
  Sample = colnames(combinedData),
  PC1 = data_pca_after$x[,1],
  PC2 = data_pca_after$x[,2],
  Batch = batchType
)
write.table(
  pca_score_after, file = file.path(outputDir, "PCA_scores_after.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
