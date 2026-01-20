# ==============================================================================
# 脚本功能：调用 BioID_Converter 处理 TCGA 原始表达矩阵
# 输入文件：TCGA-ACC.star_tpm.tsv
# 输出文件：TCGA-ACC_Symbol_Max.csv
# ==============================================================================

# 1. 设置工作目录 (可选，如果你已经打开了 RStudio Project 则不需要)
# setwd("你的文件路径")

# 2. 加载你的“开发工具”
# ------------------------------------------------------------------------------
if (file.exists("id_convert.R")) {
  source("id_convert.R")
  message("✅ 成功加载本地工具库: id_convert.R")
} else {
  stop("❌ 错误：找不到 id_convert.R，请确认它在当前目录下！")
}

# 3. 读取数据 (关键步骤)
# ------------------------------------------------------------------------------
message("⏳ 正在读取 TCGA-ACC.star_tpm.tsv，文件较大请稍候...")

# 注意：TCGA 的 .tsv 文件通常带有表头，且第一列是 Ensembl ID
# sep = "\t" 指定分隔符为制表符
# check.names = FALSE 防止 R 把样本名里的横杠 "-" 变成点 "."
raw_data <- read.table("TCGA-ACC.star_tpm.tsv", 
                       header = TRUE, 
                       sep = "\t", 
                       row.names = 1, 
                       check.names = FALSE)

# 【自我检查】看一眼读进来了没
message("📊 原始数据概览：")
print(dim(raw_data))   # 看行数和列数
print(raw_data[1:5, 1:3]) #看前5行前3列，确认行名是不是 ENSG...

# 4. 调用你的工具进行转换
# ------------------------------------------------------------------------------
message("🚀 开始调用 trans_ID 函数进行转换...")

# 使用 "max" 策略（保留表达量最高的探针/转录本）
# 这一步会自动：去版本号 -> ID翻译 -> 取最大值去重
clean_data <- trans_ID(raw_data, method = "max")

# 5. 检查并保存结果
# ------------------------------------------------------------------------------
message("✅ 转换完成！")
message(paste0("原始基因数: ", nrow(raw_data), " -> 转换后 Gene Symbol 数: ", nrow(clean_data)))

# 看看转换后的样子（行名应该是 TP53, GAPDH 这种）
print(head(clean_data[, 1:3]))

# 保存为 CSV 格式，方便用 Excel 查看或进行后续差异分析
write.csv(clean_data, "TCGA-ACC_Symbol_Max.csv", quote = FALSE)

message("💾 结果已保存为: TCGA-ACC_Symbol_Max.csv")
