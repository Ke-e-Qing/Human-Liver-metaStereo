library(Seurat)
library(dplyr)
library(ggplot2)

setwd("d:/Rdata/cx-ensc-chol")

# ===================== 1. 读取全部数据（不设置行名，保留所有信息） =====================
# 先全部读成字符型，避免前三行非数值导致报错
count_data_all <- read.table(
  "CX-HBO-TPM.txt", 
  header = TRUE, 
  sep = "\t", 
  stringsAsFactors = FALSE,
  check.names = FALSE, # 保持列名原样
  colClasses = "character" # 全部读为字符，防止报错
)

message(paste0("✅ 数据读取完成！维度：", nrow(count_data_all), " 行 x ", ncol(count_data_all), " 列"))
message("前3行（非数值注释行）预览：")
print(head(count_data_all, 10))

# ===================== 2. 确定关键列的位置 =====================
# 假设：
# - 第2列是基因名 (Gene Symbol)，对应你之前的 row.names = 2
# - 从第4列开始才是数值表达量 (因为前三行/列可能是注释)
# 你可以根据上面的预览调整下面的数字！

gene_name_col <- 2          # 【请确认】基因名在第几列
exprs_start_col <- 4        # 【请确认】从第几列开始是表达量数值

# ===================== 3. 提取表达量并转换为数值 =====================
# 先把表达量部分提取出来，转换为数值矩阵
exprs_matrix <- count_data_all[, exprs_start_col:ncol(count_data_all)]
exprs_matrix <- apply(exprs_matrix, 2, as.numeric) # 强制转为数值
rownames(exprs_matrix) <- NULL # 先清空行名

# ===================== 4. 计算每行的平均表达量 =====================
# 计算每一行（基因）的平均表达量，忽略NA
row_means <- rowMeans(exprs_matrix, na.rm = TRUE)

# 把基因名、平均表达量、原始数据合并在一起
processed_data <- data.frame(
  Gene = count_data_all[[gene_name_col]], # 提取基因名
  MeanExpr = row_means,                   # 平均表达量
  count_data_all,                          # 保留原始所有列
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# ===================== 5. 【核心去重】按基因名分组，保留平均表达量最大的那一行 =====================
message(paste0("\n>>> 去重前：共有 ", nrow(processed_data), " 行，", length(unique(processed_data$Gene)), " 个唯一基因名"))

# 按 Gene 列分组，对每个基因只保留 MeanExpr 最大的那一行
# 使用 dplyr 的 slice_max，高效且直观
library(dplyr)

dedup_data <- processed_data %>%
  group_by(Gene) %>%
  slice_max(order_by = MeanExpr, n = 1, with_ties = FALSE) %>% # 保留平均最大的一行
  ungroup() %>%
  as.data.frame()

message(paste0("✅ 去重后：共有 ", nrow(dedup_data), " 行/基因"))

# ===================== 6. 整理成最终的 Count 矩阵 =====================
# 提取表达量部分（注意列的位置可能因为前面加了 Gene 和 MeanExpr 而变了，我们按列名匹配）
# 找出原始的表达量列名
original_exprs_colnames <- colnames(count_data_all)[exprs_start_col:ncol(count_data_all)]

# 构建最终矩阵
final_count_matrix <- dedup_data[, original_exprs_colnames]
rownames(final_count_matrix) <- dedup_data$Gene # 基因名作为行名

# 确保是矩阵
final_count_matrix <- as.matrix(final_count_matrix)

# ===================== 7. 检查结果并保存 =====================
message("\n✅ 处理完成！最终矩阵维度：", nrow(final_count_matrix), " 行 x ", ncol(final_count_matrix), " 列")
message("前5行前5列预览：")
print(final_count_matrix[1:5, 1:5])

# 保存去重后的矩阵（可选）
write.table(
  final_count_matrix, 
  "CX-HBO-TPM_deduplicated.txt", 
  sep = "\t", 
  quote = FALSE, 
  row.names = TRUE, 
  col.names = TRUE
)

#----------------------------------------------------------
message("✅ 去重后的矩阵已保存为：CX-HBO-Count_deduplicated.txt")

library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork) # 用于拼图
library(stringr)
library(harmony)
library(slingshot)

# 设置随机种子，保证结果可复现
set.seed(123)


# ===================== 1. 读取数据与初步检查 =====================
message(">>> 正在读取数据...")

# 读取数据
count_data <- read.table(
  "CX-HBO-TPM_deduplicated.txt", 
  header = TRUE, 
  sep = "\t", 
  stringsAsFactors = FALSE,
  check.names = FALSE
)

setwd("d:/Rdata/cx-ensc-chol/TPM")

# 转换为矩阵
count_data <- as.matrix(count_data)

# 【核心】从倒数第一个"_"前截取批次名
# 例子：ProliHH_P2_3D_Hep_1 -> ProliHH_P2_3D_Hep
cell_names <- colnames(count_data)
library(stringr)
batch_info <- str_remove(cell_names, "_[^_]*$") 
batch_info <- str_remove(batch_info, "_[^_]*$") 
message("✅ 批次提取结果：")
print(table(batch_info))

# 【核心】定义参考图中对应的6个关键群体
# 对应关系：hEnSC=Endoderm_Stem_Cell, HE=Hepatic_Endoderm, HB=Hepatoblast, IMH=Immature_Hepatocyte, E-hep=E_hep, E-cho=E_cho
selected_groups <- c(
  "Endoderm_Stem_Cell", 
  "Hepatic_Endoderm", 
  "Hepatoblast", 
  "Immature_Hepatocyte", 
  "E_hep", 
  "E_cho"
)

# 筛选细胞：只保留这6个群体
keep_cells <- batch_info %in% selected_groups
count_data_filtered <- count_data[, keep_cells]
batch_info_filtered <- batch_info[keep_cells]

print(table(batch_info_filtered))

options(warn=1)
# 创建Seurat对象并质控
seurat_obj <- CreateSeuratObject(
  counts = count_data_filtered, 
  min.cells = 3, 
  min.features = 200
)

seurat_obj$cell_type <- factor(batch_info_filtered, levels = selected_groups)

# 标准化+找高变基因+标准化（文献要求：基于高变基因做PCA）
seurat_obj <- NormalizeData(seurat_obj) %>% 
  FindVariableFeatures(nfeatures = 2000) %>% 
  ScaleData()

# ===================== 3. 【文献方法1】FactoMineR 主成分分析 =====================
message("\n>>> 正在使用 FactoMineR 进行主成分分析...")

# 提取标准化后的高变基因矩阵（文献要求）
variable_genes <- VariableFeatures(seurat_obj)
scaled_data <- t(as.matrix(GetAssayData(seurat_obj, layer = "scale.data")[variable_genes, ]))

library(FactoMineR)
# 运行FactoMineR PCA（与文献完全一致）
pca_result <- PCA(
  X = scaled_data,
  scale.unit = FALSE, # 已经用Seurat标准化过了
  ncp = 20,           # 取前15个主成分
  graph = FALSE       # 不自动画图
)

# 将PCA结果添加到Seurat对象中
seurat_obj[["pca"]] <- CreateDimReducObject(
  embeddings = pca_result$ind$coord,
  loadings = pca_result$var$coord,
  assay = DefaultAssay(seurat_obj),
  key = "PC_"
)

# ===================== 4. 【文献方法2】Slingshot 发育轨迹重建 =====================
message("\n>>> 正在使用 Slingshot 重建发育轨迹...")
message("    方法：基于最小生成树(MST)推断谱系结构，拟合同时主曲线")

# ===================== 修正后的完整流程 =====================

library(igraph)
library(Matrix)
library(FNN)
library(Seurat)
library(destiny)
library(slingshot)
library(ggplot2)
library(viridis)

# 1. 计算扩散坐标
# 明确指定使用前20个PCA（与destiny默认一致）
n_pca <- 20
pca_coords <- Embeddings(seurat_obj, "pca")[, 1:n_pca]

# 使用destiny官方包计算扩散图（推荐参数）
options(warn=2)
dm_destiny <- DiffusionMap(
  data = pca_coords,
  k = 30,  # 单细胞数据常用值：15-50
  n_eigs = 10  # 计算更多特征向量
)
options(warn=1)

# 选择前4个扩散成分（根据特征值衰减情况调整）
coords_destiny <- dm_destiny@eigenvectors[, 1:4]
colnames(coords_destiny) <- paste0("DC_", 1:4)

# 添加到Seurat对象
seurat_obj[["destiny"]] <- CreateDimReducObject(
  embeddings = coords_destiny,
  assay = DefaultAssay(seurat_obj),
  key = "DC_"
)

message("扩散图计算完成！")

# 2. 在扩散图空间运行Slingshot（使用所有4个扩散成分）
sling <- slingshot(
  data = coords_destiny,
  clusterLabels = seurat_obj$cell_type,
  start.clus = "Endoderm_Stem_Cell"
)

# 3. 安全提取伪时间
pseudotime <- slingPseudotime(sling)
if (is.matrix(pseudotime)) {
  for (i in 1:ncol(pseudotime)) {
    seurat_obj[[paste0("slingPseudotime_Lineage", i)]] <- pseudotime[, i]
  }
} else {
  seurat_obj$slingPseudotime_Lineage1 <- pseudotime
}

# 4. 提取曲线坐标
curves <- slingCurves(sling)

# 5. 基础扩散图
p1 <- DimPlot(
  seurat_obj, 
  reduction = "destiny",
  group.by = "cell_type", 
  cols = c("#00FF00", "#FF8C00", "#8B4513", "#9932CC", "#808080", "#FF69B4"),
  label = FALSE,
  repel = TRUE
) + 
  xlab("Diffusion Component 1") +
  ylab("Diffusion Component 2") +
  theme_classic() +
  theme(
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14),
    plot.title = element_blank()
  )

# 6. 添加Slingshot轨迹和箭头（完全修正版）
for (i in seq_along(curves)) {
  # 明确只取前2个维度用于绘图
  curve_coords <- curves[[i]]$s[, 1:2]
  curve_coords_ordered <- curve_coords[curves[[i]]$ord, ]
  curve_df <- as.data.frame(curve_coords_ordered)
  colnames(curve_df) <- c("DC_1", "DC_2")
  
  # 绘制轨迹线
  p1 <- p1 + 
    geom_path(
      data = curve_df, 
      aes(x = DC_1, y = DC_2), 
      color = "black", 
      linewidth = 1
    )
  
  # 添加箭头（正确方向）
  n_points <- nrow(curve_df)
  if (n_points >= 3) {
    # 取倒数第3和倒数第2个点计算方向（避免终点附近的波动）
    p_prev <- curve_df[n_points - 2, ]
    p_curr <- curve_df[n_points - 1, ]
    
    dx <- p_curr$DC_1 - p_prev$DC_1
    dy <- p_curr$DC_2 - p_prev$DC_2
    
    # 箭头从倒数第2个点指向终点方向
    p1 <- p1 + 
      annotate(
        "segment",
        x = p_curr$DC_1, 
        y = p_curr$DC_2, 
        xend = p_curr$DC_1 + dx * 0.8,
        yend = p_curr$DC_2 + dy * 0.8,
        arrow = arrow(length = unit(0.25, "cm"), type = "closed"),
        color = "black",
        linewidth = 1
      )
  }
}

# 显示轨迹图
print(p1)

# 7. 伪时间图
if (exists("slingPseudotime_Lineage1", where = seurat_obj@meta.data)) {
  p2 <- FeaturePlot(
    seurat_obj, 
    features = "slingPseudotime_Lineage1",
    reduction = "destiny"
  ) + 
    scale_color_viridis_c(option = "plasma") +
    ggtitle("Pseudotime (Lineage 1)") +
    theme_classic()
  print(p2)
}

if (exists("slingPseudotime_Lineage2", where = seurat_obj@meta.data)) {
  p2_2 <- FeaturePlot(
    seurat_obj, 
    features = "slingPseudotime_Lineage2",
    reduction = "destiny"
  ) + 
    scale_color_viridis_c(option = "plasma") +
    ggtitle("Pseudotime (Lineage 2)") +
    theme_classic()
  print(p2_2)
}

# 8. 简化版扩散图
p3 <- DimPlot(
  seurat_obj, 
  reduction = "destiny",
  group.by = "cell_type",
  cols = c("#00FF00", "#FF8C00", "#8B4513", "#9932CC", "#808080", "#FF69B4")
) + 
  ggtitle("Diffusion Map") +
  theme_classic()

print(p3)

# 保存图片
ggsave("Figure_B_CellType_Trajectory.pdf", p1, width = 6.5, height = 5, dpi = 300)
ggsave("Diffusion_Map.pdf", p3, width = 6.5, height = 5, dpi = 300)

# ===================== 7. 保存所有结果 =====================
saveRDS(seurat_obj, "Seurat_Literature_Methods.rds")
saveRDS(sling, "Slingshot_Result.rds")

Idents(seurat_obj) <- "cell_type"
# 你指定的基因列表（保持顺序不变）
target_genes <- c("SOX17","FH","DLK1","PROX1", "AFP", "ALB", "SOX9", "HES1", "ST14", "KRT7")
options(repr.plot.width = 5, repr.plot.height = 10)
DotPlot(seurat_obj, features = target_genes, cols = c("lightgrey", "red")) +
  theme(panel.grid = element_blank(),
        axis.text.x=element_text(angle = 60, hjust = 1))+
  labs(x=NULL,y=NULL)+coord_flip()
ggsave("Dotplot.pdf", width = 5, height = 5, dpi = 300)


# 加载必需包
suppressPackageStartupMessages({
  library(Seurat)
  library(pheatmap)
  library(RColorBrewer)
  library(grid)
})

# 【终极正确版】拟时序平滑热图
# 逻辑：先随机抽样细胞 → 再LOESS拟合 → 注释完全匹配
# ==========================================
plot_pseudotime_heatmap_with_celltype <- function(seurat_obj, 
                                                  genes_use,
                                                  pseudotime_col,
                                                  celltype_col = "cell_type",
                                                  celltype_colors = NULL,
                                                  assay_name = "RNA",
                                                  layer = "counts",
                                                  scale_max = 2.5, 
                                                  scale_min = -2.5,
                                                  span = 0.75,
                                                  n_cell = 200,  # 随机抽样的细胞数量
                                                  main_title = "Pseudotime Gene Expression",
                                                  save_path = NULL,
                                                  save_width = 6,
                                                  save_height = 3) {
  
  # 1. 提取拟时序 + 过滤NA + 按拟时序从小到大排序
  pseudotime <- seurat_obj@meta.data[[pseudotime_col]]
  names(pseudotime) <- rownames(seurat_obj@meta.data)
  pseudotime <- pseudotime[!is.na(pseudotime)]
  cell_order <- order(pseudotime)
  pseudotime_sorted <- pseudotime[cell_order]
  cells_sorted <- names(pseudotime_sorted)
  total_cells <- length(cells_sorted)
  
  # ===================== 核心步骤1：先随机抽样细胞 =====================
  sample_size <- min(n_cell, total_cells)
  set.seed(123) # 固定随机种子，结果可重复
  # 从排序好的细胞中随机抽取
  sample_idx <- sample(1:total_cells, size = sample_size, replace = FALSE)
  # 关键：抽样后重新按拟时序排序（保证热图分化顺序不变）
  sample_idx <- sort(sample_idx)
  
  # 最终用于分析的 细胞 + 拟时序
  cells_sampled <- cells_sorted[sample_idx]
  pseudo_sampled <- pseudotime_sorted[sample_idx]
  # =====================================================================
  
  # 2. 提取抽样后细胞的表达矩阵
  expr_mat <- as.matrix(GetAssayData(
    seurat_obj, assay = assay_name, layer = layer
  )[genes_use, cells_sampled, drop = FALSE])
  
  # ===================== 核心步骤2：用抽样细胞做LOESS拟合 =====================
  message("正在使用随机抽样细胞拟合曲线...")
  smooth_mat <- matrix(NA, nrow = length(genes_use), ncol = length(pseudo_sampled))
  rownames(smooth_mat) <- genes_use
  colnames(smooth_mat) <- cells_sampled
  
  for (i in 1:nrow(smooth_mat)) {
    gene_expr <- as.numeric(expr_mat[i, ])
    tryCatch({
      fit <- loess(gene_expr ~ pseudo_sampled, span = span, control = loess.control(surface = "direct"))
      smooth_mat[i, ] <- predict(fit, newdata = data.frame(pseudo_sampled = pseudo_sampled))
    }, error = function(e) {
      smooth_mat[i, ] <- 0
    })
  }
  # ===========================================================================
  
  # 3. 标准化
  smooth_mat[is.na(smooth_mat)] <- 0
  smooth_mat_scaled <- t(scale(t(smooth_mat)))
  smooth_mat_scaled[is.na(smooth_mat_scaled)] <- 0
  smooth_mat_scaled[smooth_mat_scaled > scale_max] <- scale_max
  smooth_mat_scaled[smooth_mat_scaled < scale_min] <- scale_min
  
  # ===================== 核心步骤3：注释 = 抽样细胞的真实类型（100%匹配） =====================
  annot_col_df <- data.frame(
    Pseudotime = pseudo_sampled,
    Cell_Type = seurat_obj@meta.data[cells_sampled, celltype_col],
    row.names = colnames(smooth_mat_scaled)
  )
  
  # 配色
  ann_colors <- list(
    Pseudotime = colorRampPalette(brewer.pal(9, "Blues"))(100)
  )
  if (!is.null(celltype_colors)) {
    ann_colors$Cell_Type <- celltype_colors
  } else {
    ct <- unique(annot_col_df$Cell_Type)
    pal <- brewer.pal(max(3, length(ct)), "Set2")[1:length(ct)]
    names(pal) <- ct
    ann_colors$Cell_Type <- pal
  }
  # ========================================================================================
  
  # 4. 绘制热图（列严格保持拟时序顺序，不聚类）
  bks <- seq(scale_min - 0.1, scale_max + 0.1, by = 0.1)
  hmcols <- colorRampPalette(c("#4575B4", "white", "#D73027"))(length(bks)-1)
  
  ph_res <- pheatmap(
    smooth_mat_scaled, 
    useRaster = TRUE, 
    cluster_cols = FALSE, 
    cluster_rows = FALSE,
    show_rownames = TRUE, 
    show_colnames = FALSE,
    annotation_col = annot_col_df,
    annotation_colors = ann_colors,
    treeheight_row = 0, 
    breaks = bks, 
    color = hmcols, 
    border_color = NA,
    fontsize_row = 12,
    main = main_title,
    silent = TRUE
  )
  
  # 保存
  if (!is.null(save_path)) {
    ggsave(save_path, ph_res, width = save_width, height = save_height, dpi = 300)
    grid::grid.draw(ph_res$gtable)
    dev.off()
    message("✅ 热图已保存：", save_path)
  }
  
  grid::grid.draw(ph_res$gtable)
  return(invisible(ph_res))
}

# ==========================================
# 主程序：绘制并保存两个谱系的热图
# ==========================================

# 【已更新】你提供的细胞类型与对应配色（严格一一对应）
selected_groups <- c(
  "Endoderm_Stem_Cell", 
  "Hepatic_Endoderm", 
  "Hepatoblast", 
  "Immature_Hepatocyte", 
  "E_hep", 
  "E_cho"
)

celltype_colors <- c(
  "#00FF00",  # Endoderm_Stem_Cell
  "#FF8C00",  # Hepatic_Endoderm
  "#8B4513",  # Hepatoblast
  "#9932CC",  # Immature_Hepatocyte
  "#808080",  # E_hep
  "#FF69B4"   # E_cho
)
names(celltype_colors) <- selected_groups

# 自动检测存在的谱系
lineage_cols <- grep("^slingPseudotime_Lineage", colnames(seurat_obj@meta.data), value = TRUE)

if (length(lineage_cols) == 0) {
  stop("❌ 未找到任何Slingshot拟时序列，请先运行轨迹推断代码")
}

message(paste("检测到", length(lineage_cols), "个谱系，开始绘制并保存热图..."))

# 为每个谱系绘制并保存热图
for (i in seq_along(lineage_cols)) {
  lineage_name <- gsub("slingPseudotime_", "", lineage_cols[i])
  save_filename <- paste0(lineage_name, "_gene_expression_heatmap.pdf")
  
   data <- plot_pseudotime_heatmap_with_celltype(
    seurat_obj = seurat_obj,
    genes_use = target_genes,
    pseudotime_col = lineage_cols[i],
    celltype_col = "cell_type",
    celltype_colors = celltype_colors,
    main_title = paste("Gene Expression along", lineage_name),
    save_path = save_filename,
    scale_max = 2.5,
    scale_min = -2.5,
    span = 0.75
  )
}

matrix <- data$smooth_matrix

message("🎉 所有谱系热图绘制并保存完成！")
message("📂 保存的文件：")
for (i in seq_along(lineage_cols)) {
  lineage_name <- gsub("slingPseudotime_", "", lineage_cols[i])
  message("   - ", paste0(lineage_name, "_gene_expression_heatmap.pdf"))
}

# 加载必需包
suppressPackageStartupMessages({
  library(Seurat)
  library(pheatmap)
  library(RColorBrewer)
  library(grid)
  library(dplyr)
})

# ==========================================
# 【无重复细胞版】双谱系合并拟时序热图
# 核心修正：Lineage2只保留特有细胞 | 无重复 | 2在后 | 无拟时注释 | 基因聚类
# ==========================================
plot_combined_lineage_heatmap_no_duplicates <- function(seurat_obj,
                                                        genes_use,
                                                        lineage1_col = "slingPseudotime_Lineage1",
                                                        lineage2_col = "slingPseudotime_Lineage2",
                                                        celltype_col = "cell_type",
                                                        celltype_colors = NULL,
                                                        assay_name = "RNA",
                                                        layer = "counts",
                                                        scale_max = 2.5,
                                                        scale_min = -2.5,
                                                        span = 0.75,
                                                        n_cell_lineage1 = 200,  # Lineage1抽样数
                                                        n_cell_lineage2 = 100,  # Lineage2特有细胞抽样数
                                                        save_path = "Combined_Lineage_Heatmap_NoDuplicates.pdf",
                                                        save_width = 10,
                                                        save_height = 4) {
  
  # ===================== 1. 提取两个谱系的细胞并去重 =====================
  # 提取Lineage1所有细胞
  pseudo1 <- seurat_obj@meta.data[[lineage1_col]]
  names(pseudo1) <- rownames(seurat_obj@meta.data)
  cells_lineage1_all <- names(pseudo1)[!is.na(pseudo1)]
  
  # 提取Lineage2所有细胞
  pseudo2 <- seurat_obj@meta.data[[lineage2_col]]
  names(pseudo2) <- rownames(seurat_obj@meta.data)
  cells_lineage2_all <- names(pseudo2)[!is.na(pseudo2)]
  
  # 【核心修正】计算Lineage2特有的细胞（减去与Lineage1的交集）
  cells_lineage2_unique <- setdiff(cells_lineage2_all, cells_lineage1_all)
  
  message("细胞统计：")
  message("  Lineage1总细胞数：", length(cells_lineage1_all))
  message("  Lineage2总细胞数：", length(cells_lineage2_all))
  message("  重叠细胞数：", length(intersect(cells_lineage1_all, cells_lineage2_all)))
  message("  Lineage2特有细胞数：", length(cells_lineage2_unique))
  
  if (length(cells_lineage2_unique) == 0) {
    stop("❌ Lineage2没有特有细胞，无法合并！")
  }
  
  # ===================== 2. 分别处理两个谱系：随机抽样 + 按拟时序排序 =====================
  # 处理Lineage1
  pseudo1_filtered <- pseudo1[cells_lineage1_all]
  cell_order1 <- order(pseudo1_filtered)
  pseudo1_sorted <- pseudo1_filtered[cell_order1]
  cells1_sorted <- names(pseudo1_sorted)
  
  sample_size1 <- min(n_cell_lineage1, length(cells1_sorted))
  set.seed(123)
  sample_idx1 <- sample(1:length(cells1_sorted), sample_size1, replace = FALSE)
  sample_idx1 <- sort(sample_idx1)
  cells1_final <- cells1_sorted[sample_idx1]
  pseudo1_final <- pseudo1_sorted[sample_idx1]
  
  # 处理Lineage2特有细胞
  pseudo2_filtered <- pseudo2[cells_lineage2_unique]
  cell_order2 <- order(pseudo2_filtered)
  pseudo2_sorted <- pseudo2_filtered[cell_order2]
  cells2_sorted <- names(pseudo2_sorted)
  
  sample_size2 <- min(n_cell_lineage2, length(cells2_sorted))
  set.seed(456)
  sample_idx2 <- sample(1:length(cells2_sorted), sample_size2, replace = FALSE)
  sample_idx2 <- sort(sample_idx2)
  cells2_final <- cells2_sorted[sample_idx2]
  pseudo2_final <- pseudo2_sorted[sample_idx2]
  
  # ===================== 3. 拼接：Lineage1在前 → Lineage2特有细胞在后 =====================
  all_cells_final <- c(cells1_final, cells2_final)
  all_pseudo_final <- c(pseudo1_final, pseudo2_final)
  
  message("\n最终合并：")
  message("  Lineage1抽样细胞：", length(cells1_final))
  message("  Lineage2特有抽样细胞：", length(cells2_final))
  message("  总细胞数：", length(all_cells_final))
  message("  无重复细胞：", length(unique(all_cells_final)) == length(all_cells_final))
  
  # ===================== 4. 提取表达矩阵 =====================
  expr_mat <- as.matrix(GetAssayData(
    seurat_obj, assay = assay_name, layer = layer
  )[genes_use, all_cells_final, drop = FALSE])
  
  # ===================== 5. LOESS拟合 =====================
  message("\n正在拟合基因表达曲线...")
  smooth_mat <- matrix(NA, nrow = length(genes_use), ncol = length(all_cells_final))
  rownames(smooth_mat) <- genes_use
  colnames(smooth_mat) <- all_cells_final
  
  for (i in 1:nrow(smooth_mat)) {
    gene_expr <- as.numeric(expr_mat[i, ])
    tryCatch({
      fit <- loess(gene_expr ~ all_pseudo_final, span = span, control = loess.control(surface = "direct"))
      smooth_mat[i, ] <- predict(fit, newdata = data.frame(all_pseudo_final = all_pseudo_final))
    }, error = function(e) {
      smooth_mat[i, ] <- 0
    })
  }
  
  # 标准化
  smooth_mat[is.na(smooth_mat)] <- 0
  smooth_mat_scaled <- t(scale(t(smooth_mat)))
  smooth_mat_scaled[is.na(smooth_mat_scaled)] <- 0
  smooth_mat_scaled[smooth_mat_scaled > scale_max] <- scale_max
  smooth_mat_scaled[smooth_mat_scaled < scale_min] <- scale_min
  
  # ===================== 6. 注释：仅保留细胞类型（无拟时序） =====================
  annot_col_df <- data.frame(
    Cell_Type = seurat_obj@meta.data[all_cells_final, celltype_col],
    row.names = colnames(smooth_mat_scaled)
  )
  
  # 细胞类型配色
  ann_colors <- list()
  if (!is.null(celltype_colors)) {
    ann_colors$Cell_Type <- celltype_colors
  } else {
    ct <- unique(annot_col_df$Cell_Type)
    pal <- brewer.pal(max(3, length(ct)), "Set2")[1:length(ct)]
    names(pal) <- ct
    ann_colors$Cell_Type <- pal
  }
  
  # ===================== 7. 绘制热图 =====================
  bks <- seq(scale_min - 0.1, scale_max + 0.1, by = 0.1)
  hmcols <- colorRampPalette(c("#4575B4", "white", "#D73027"))(length(bks)-1)
  
  # 保存PDF矢量图
  pdf(save_path, width = save_width, height = save_height)
  ph_res <- pheatmap(
    smooth_mat_scaled,
    useRaster = TRUE,
    cluster_cols = FALSE,   # 列固定顺序：Lineage1 → Lineage2特有
    cluster_rows = FALSE,    # 基因行聚类
    clustering_method = "ward.D2",
    show_rownames = TRUE,
    show_colnames = FALSE,
    annotation_col = annot_col_df,
    annotation_colors = ann_colors,
    treeheight_row = 15,
    treeheight_col = 0,
    breaks = bks,
    color = hmcols,
    border_color = NA,
    fontsize_row = 11,
    main = "Combined Lineage Gene Expression (No Duplicates)",
    silent = FALSE
  )
  dev.off()
  
  # 控制台显示
  grid::grid.draw(ph_res$gtable)
  
  # 返回结果
  return(list(
    heatmap = ph_res,
    smooth_matrix = smooth_mat_scaled,
    lineage1_cells = cells1_final,
    lineage2_unique_cells = cells2_final,
    all_cells = all_cells_final
  ))
}

# ==========================================
# 主程序
# ==========================================
# 目标基因
target_genes <- c("SOX17","FH","DLK1","PROX1", "AFP", "ALB", "SOX9", "HES1", "ST14", "KRT7")

# 细胞类型与配色
selected_groups <- c(
  "Endoderm_Stem_Cell", 
  "Hepatic_Endoderm", 
  "Hepatoblast", 
  "Immature_Hepatocyte", 
  "E_hep", 
  "E_cho"
)
celltype_colors <- c("#00FF00", "#FF8C00", "#8B4513", "#9932CC", "#808080", "#FF69B4")
names(celltype_colors) <- selected_groups

# 运行无重复细胞的合并热图
combined_data <- plot_combined_lineage_heatmap_no_duplicates(
  seurat_obj = seurat_obj,
  genes_use = target_genes,
  lineage1_col = "slingPseudotime_Lineage1",
  lineage2_col = "slingPseudotime_Lineage2",
  celltype_col = "cell_type",
  celltype_colors = celltype_colors,
  layer = "counts",
  n_cell_lineage1 = 200,
  n_cell_lineage2 = 200,
  save_path = "Combined_Lineage_Heatmap_NoDuplicates.pdf"
)

# 提取合并后的平滑矩阵
combined_matrix <- combined_data$smooth_matrix

message("\n✅ 无重复细胞的合并热图已保存：Combined_Lineage_Heatmap_NoDuplicates.pdf")
message("✅ 合并后的表达矩阵已生成：combined_matrix")

#-------------------
library(Seurat)
library(pheatmap)
library(dplyr)
library(tibble)

# ========== 沿用你的配置 ==========
selected_groups <- c(
  "Hepatoblast", 
  "Immature_Hepatocyte", 
  "E_hep", 
  "E_cho"
)
celltype_colors <- c("#8B4513", "#9932CC", "#808080", "#FF69B4")
names(celltype_colors) <- selected_groups

# ========== 1. 提取FH表达数据 ==========
fh_expr <- FetchData(seurat_obj, vars = c("FH", "cell_type")) %>%
  filter(cell_type %in% selected_groups) %>%
  mutate(cell_type = factor(cell_type, levels = selected_groups))

# ========== 2. 组间统计检验（Wilcoxon秩和检验 + FDR校正） ==========
pw_result <- pairwise.wilcox.test(
  x = fh_expr$FH,
  g = fh_expr$cell_type,
  p.adjust.method = "fdr",
  exact = FALSE
)
# 提取校正后p值矩阵
p_mat <- as.matrix(pw_result$p.value)

# 显著性标记规则
sig_mark <- function(p) {
  dplyr::case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ "ns"
  )
}

# ========== 3. 构建热图矩阵（行=基因，列=细胞类型） ==========
mean_expr <- fh_expr %>%
  group_by(cell_type) %>%
  summarise(FH = mean(FH)) %>%
  tibble::deframe() %>%
  t() %>%
  as.data.frame()
# 保持细胞类型顺序
mean_expr <- mean_expr[, selected_groups]

# ========== 4. 绘制pheatmap ==========
# 列注释配色
ann_col <- data.frame(Cell_Type = factor(selected_groups, levels = selected_groups))
rownames(ann_col) <- selected_groups
ann_colors <- list(Cell_Type = celltype_colors)

library(pheatmap)

p <- pheatmap(
  mat = mean_expr,
  color = colorRampPalette(c("lightgrey", "red"))(100), # 沿用Dotplot配色逻辑
  annotation_col = ann_col,       # 顶部细胞类型注释条
  annotation_colors = ann_colors,
  scale = "none",                 # 单基因不做归一化，展示原始均值
  cluster_rows = FALSE,           # 不聚类，保持基因顺序
  cluster_cols = FALSE,           # 不聚类，保持分组顺序
  show_rownames = TRUE,
  show_colnames = TRUE,
  border_color = NA,              # 去掉格子边框
  cellwidth = 45,
  cellheight = 35,
  main = "FH Gene Expression",
  filename = "FH_group_pheatmap.pdf",
  width = 5,
  height = 3.5
)
ggsave("Pheatmap_FH.pdf", p, width = 8, height = 5, dpi = 300)
