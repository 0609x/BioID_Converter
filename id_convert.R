# ==============================================================================
# Script Name: BioID_Converter (Fixed Version)
# Author: Xi Qinggang
# Description: Fixed duplicate rowname error by using dataframe columns instead of rownames.
# ==============================================================================

# 检查并加载必要的包
packages <- c("clusterProfiler", "org.Hs.eg.db", "dplyr", "tibble")
for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (pkg == "clusterProfiler" || pkg == "org.Hs.eg.db") {
      BiocManager::install(pkg)
    } else {
      install.packages(pkg)
    }
  }
}

library(clusterProfiler)
library(org.Hs.eg.db)
library(dplyr)
library(tibble)

#' @title Ensembl ID 转 Gene Symbol (增强版)
trans_ID <- function(expr_matrix, method = "max") {
  
  message("[Info] 开始处理 ID 转换...")
  
  # --- [修复核心] 1. 先转为 Data Frame，避免直接修改行名导致的报错 ---
  # 矩阵行名不能重复，但 Data Frame 的列可以重复
  expr_df <- as.data.frame(expr_matrix)
  
  # 提取原始 ID (行名)
  raw_ids <- rownames(expr_df)
  
  # 正则表达式去除版本号
  clean_ids <- sapply(strsplit(raw_ids, "\\."), "[", 1)
  
  # 将清洗后的 ID 加为新的一列 "ENSEMBL"
  # 注意：这里我们不动 rownames，而是加一列，这样就允许重复了
  expr_df$ENSEMBL <- clean_ids
  
  # 2. ID 映射
  message("[Info] 正在查询数据库 org.Hs.eg.db ...")
  gene_map <- tryCatch({
    bitr(unique(clean_ids), # 只需要查不重复的 ID
         fromType = "ENSEMBL", 
         toType = "SYMBOL", 
         OrgDb = "org.Hs.eg.db")
  }, error = function(e) {
    stop("ID 映射失败，请检查输入的 ID 是否为人类 Ensembl ID。")
  })
  
  # 3. 合并数据
  # 此时 expr_df 里有一列叫 ENSEMBL，gene_map 里也有一列叫 ENSEMBL
  merged_df <- merge(expr_df, gene_map, by = "ENSEMBL")
  
  message(paste0("[Info] 成功匹配到 ", nrow(merged_df), " 行数据 (包含重复探针)。"))
  
  # 4. 聚合去重 (核心逻辑)
  # 移除 ENSEMBL 列，只保留数值列和 SYMBOL 列
  # 注意：原来的行名现在没用了，直接丢弃
  cols_to_keep <- colnames(merged_df)[!colnames(merged_df) %in% "ENSEMBL"]
  clean_df <- merged_df[, cols_to_keep]
  
  message(paste0("[Info] 执行聚合去重，策略: ", method, " ...这可能需要一点时间..."))
  
  if (method == "max") {
    clean_df <- clean_df %>%
      group_by(SYMBOL) %>%
      summarise_all(max) # 这里会自动把所有同名 Symbol (无论来源 ID 是否相同) 聚合
  } else if (method == "mean") {
    clean_df <- clean_df %>%
      group_by(SYMBOL) %>%
      summarise_all(mean)
  }
  
  # 5. 格式还原为矩阵
  final_matrix <- clean_df %>% 
    column_to_rownames("SYMBOL") %>%
    as.matrix()
  
  message("[Info] 转换完成！")
  return(final_matrix)
}