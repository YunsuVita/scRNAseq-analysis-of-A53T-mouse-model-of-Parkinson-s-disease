############################################################
# scRNA-seq analysis of A53T mouse model of Parkinson's disease
# This script contains the bioinformatics analysis code used in the associated manuscript.
# Please update the input and output paths before running this script.
# Required packages should be installed before running this script.
#
# Main steps:
# 1. Load scRNA-seq data
# 2. Quality control and filtering
# 3. Normalization and integration
# 4. Dimensionality reduction and clustering
# 5. Cell type annotation
# 6. Differential analysis
# 7. Visualization
#
# Required input objects:
# - metadata: cell-level metadata table(# Note: The object `metadata` should be prepared from the cell-level metadata file
# downloaded from GEO before running this script.)
# - blood_cellanno: annotated Seurat object for peripheral blood
# - PDHCsce: Seurat object containing PD and control blood samples
# - scPD_AllCells_Annotated: annotated public PD brain scRNA-seq object
#
# Author: Vita
# Date: 2026-06-26
############################################################

library(Seurat)
library(data.table)
library(writexl)
library(dplyr)
library(ggplot2)
library(clustree)
library(cowplot)
library(SingleCellExperiment)

normalized <- readRDS("data/processed/normalized.rds")
sce <- CreateSeuratObject(counts = normalized, meta.data = metadata)
sce@meta.data <- metadata
rownames(sce@meta.data) <- sce@meta.data$cell

sce <- NormalizeData(
  object = sce,
  normalization.method = "LogNormalize",
  scale.factor = 1e4
)

sce <- FindVariableFeatures(sce, selection.method = "vst", nfeatures = 2000)


sce <- ScaleData(sce, verbose = FALSE)
sce <- RunPCA(sce, features = VariableFeatures(object = sce))


sce <- JackStraw(sce, num.replicate = 100,dims = 30)
sce <- ScoreJackStraw(sce, dims = 1:30)

dim.use <- 1:15 
sce<- sce%>%FindNeighbors(reduction = "pca", dims = dim.use)

for (res in c(0.1, 0.2, 0.3, 0.4,0.5,0.6,0.7,0.8,0.9,1)) {
  sce=FindClusters(sce, #graph.name = "CCA_snn", 
                       resolution = res, algorithm = 1)
}

p1_dim=plot_grid(ncol = 3, DimPlot(sce, reduction = "umap", group.by = "RNA_snn_res.0.4") + 
                   ggtitle("louvain_0.4"), DimPlot(sce, reduction = "umap", group.by = "RNA_snn_res.0.5") + 
                   ggtitle("louvain_0.5"), DimPlot(sce, reduction = "umap", group.by = "RNA_snn_res.0.6") + 
                   ggtitle("louvain_0.6"))
ggsave(plot=p1_dim, filename="Dimplot_diff_resolution_high.pdf",height = 10,width = 8)

p2_tree=clustree(sce@meta.data, prefix = "RNA_snn_res.")
ggsave(plot=p2_tree, filename="Tree_diff_resolution.pdf",height = 10,width = 8)


sce <- sce%>%FindClusters(resolution = 0.6)
sce<- sce%>%RunUMAP(dims = dim.use)


Idents(sce) <- sce@meta.data$clusterAnno
p3_umap=DimPlot(sce, pt.size=0.5,label = F,reduction = 'umap',raster=FALSE)

sce@meta.data$seurat_clusters <- metadata$clusterID
save(sce, file="sce.annotated.Rdata")

 
unique(blood_cellanno@meta.data$orig.ident)

library(dplyr)

sample_stats <- blood_cellanno@meta.data %>%
  group_by(orig.ident) %>%
  summarise(
    Total_UMI = sum(nCount_RNA),
    Median_UMI_per_cell = median(nCount_RNA),
    Total_genes = sum(nFeature_RNA),
    Median_genes_per_cell = median(nFeature_RNA),
    Median_pct_MT = median(percent.mt),
    Median_pct_HB = median(percent.hb)
  )


knitr::kable(sample_stats, digits = 2)
write.csv(sample_stats, file = "sample_stats.csv", row.names = FALSE)

# install.packages("openxlsx")
library(openxlsx)
write.xlsx(sample_stats, file = "sample_stats.xlsx", rowNames = FALSE)




sce$celltype <- plyr::mapvalues(sce$seurat_clusters,
                                    from = c("C1","C2","C3","C4","C5","C6","C7","C8","C9","C10","C11","C12","C13","C14","C15","C16","C17","C18","C19","C20","C21"),
                                    to=c("CD4+ T",
                                         "CD4+ T",
                                         "CD8+ T",
                                         "CD4+ T",
                                         "CD8+ T",
                                         "CD8+ T",
                                         "CD4+ T",
                                         "CD4+ T",
                                         "CD4+ T",
                                         "gdT",
                                         "CD8+ T",
                                         "CD4+ T",
                                         "CD4+ T",
                                         "MAIT",
                                         "CD8+ T",
                                         "DNT",
                                         "CD4+ T",
                                         "CD4+ T",
                                         "CD4+ T",
                                         "CD4+ T",
                                         "CD4+ T"
                                    ))



table(sce@meta.data$cellType2)

table(sce@meta.data$cellType2)

mycolors <-c('#E64A35','#4DBBD4' ,'#01A187'  ,'#6BD66B','#3C5588'  ,'#F29F80'  ,
             '#8491B6','#91D0C1','#7F5F48','#AF9E85','#4F4FFF','#CE3D33',
             '#739B57','#EFE685','#446983','#BB6239','#5DB1DC','#7F2268','#800202','#D8D8CD'
)

p4_umap_celltype <- DimPlot(sce,reduction = "umap",group.by = "celltype", 
              label = T,pt.size = 0.1,raster=FALSE,cols = mycolors)    
 
p5_umap_group <- DimPlot(sce,reduction = "umap",group.by = "group", 
              label = T,pt.size = 0.1,raster=FALSE,cols = c('#800202','skyblue') ) 

p6_umap_sampleType <- DimPlot(sce,reduction = "umap",group.by = "sampleType", 
              label = F,pt.size = 0.1,raster=FALSE,cols = c("#F8766D", "#91D0C1" ,"#5DB1DC") ) 
ggsave(plot=p6_umap_sampleType, filename="p6_umap_sampleType.pdf",height = 8,width = 10)

ggplot(PDHCsce@meta.data, aes(x = cellType2, 
                              fill = sampleType)) +
  geom_bar() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Cell Type", y = "Count", title = "Cell Type Distribution")

# 2025.6.8 cell proportion
meta_data <- sce@meta.data

prop_data <- meta_data %>%
  group_by(sampleType, cellType2) %>%
  summarise(count = n()) %>%
  group_by(sampleType) %>%
  mutate(proportion = count / sum(count))
library(writexl)
write_xlsx(prop_data, path = "cell_type_proportions.xlsx")

p <- ggplot(prop_data, aes(x = sampleType, y = proportion, fill = cellType2)) +
  geom_col(position = "fill") +
  labs(x = "Sample group", 
       y = "Cell proportion (%)", 
       fill = "Cell type",
       title = "Cell Type Composition Across Groups") +
  theme_minimal() +
  theme(
    # 调整X轴文本
    axis.text.x = element_text(angle = 45, hjust = 1, 
                               color = "black", size = 12),  # 黑色，14号字
    
    # 调整Y轴文本
    axis.text.y = element_text(color = "black", size = 12),  # 黑色，14号字
    
    # 调整X轴标题
    axis.title.x = element_text(color = "black", size = 12),  # 黑色，14号字
    
    # 调整Y轴标题
    axis.title.y = element_text(color = "black", size = 12),  # 黑色，14号字
    
    # 调整图标题
    plot.title = element_text(hjust = 0.5, color = "black", size = 14),  # 标题稍大
    
    # 调整图例文本
    legend.text = element_text(color = "black", size = 12),  # 图例文字
    legend.title = element_text(color = "black", size = 12)  # 图例标题
  ) +
  scale_y_continuous(labels = scales::percent_format())

# 显示图形
print(p)

# 导出为PDF
ggsave("cell_type_proportions.pdf", 
       plot = p, 
       device = "pdf",  # 使用基本PDF设备替代cairo_pdf
       width = 6, 
       height = 6)


# 使用ComplexHeatmap包绘制兴趣基因表达热图
# 1. 提取感兴趣的基因
genes_of_interest <- c("Ifit1", "Ifit2", "Ifit3", "Ifitm3", 
                       "Irf7", "Irgm1", "Isg15", "Oasl2", "Stat1", "Stat2")
genes_of_interest <- c("IFIT1", "IFIT2", "IFIT3", "IFITM3", 
                       "IRF7", "IRGM1", "ISG15", "OASL2", "IFNA", "IFNB", "IFNG", "IFNAR1", "IFNGR1", "STAT1", "STAT2")
# 2. 确保基因存在于数据中
genes_present <- genes_of_interest[genes_of_interest %in% rownames(blood_cellanno)]
if(length(genes_present) < length(genes_of_interest)) {
  warning("以下基因不存在于数据中: ", 
          paste(setdiff(genes_of_interest, genes_present), collapse = ", "))
}

library(ComplexHeatmap)
# 准备矩阵数据
mat <- blood_cellanno@assays$RNA@data[genes_present, ]
#或者 mat <- layerData(sce, assay = "RNA", layer = "data")[genes_present, ]
group_info <- blood_cellanno@meta.data$orig.ident
# 计算每组平均表达
avg_mat <- sapply(split(colnames(mat), group_info), function(cells){
  rowMeans(mat[, cells, drop = FALSE])
})
# Z-score标准化
scaled_mat <- t(scale(t(avg_mat)))
# 绘制热图
Heatmap(scaled_mat,
        name = "Z-score",
        col = circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red")),
        row_names_gp = gpar(fontsize = 10),
        column_names_gp = gpar(fontsize = 10),
        column_title = "基因表达热图（按样本分组）",
        cluster_columns = FALSE,
        heatmap_legend_param = list(title_position = "topcenter"))

pdf("Gene_Expression_Heatmap.pdf", width=10, height=6)  # 设置输出尺寸
Heatmap(t(scaled_mat),  # 关键修改：转置矩阵
        name = "Z-score",
        col = circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red")),
        row_names_gp = gpar(
          fontsize = 12,        # 样本名称大小
          col = "black"     # 字体颜色
        ),
        column_names_gp = gpar(
          fontsize = 12,         # 基因名称大小
          col = "black"        # 字体颜色
        ),
        column_title = "Interested DEGs",
        cluster_rows = FALSE,  # 现在控制样本的聚类
        cluster_columns = TRUE,  # 现在控制基因的聚类
        heatmap_legend_param = list(title_position = "topcenter"))
dev.off()  # 关闭图形设备



# 绘制兴趣基因表达FeaturePlot图
# 提取metadata中的样本信息
subset_data <- subset(blood_cellanno, 
                      subset = orig.ident %in% c("Blood_PD_12m", "Blood_WT_12m"))

sample_types <- unique(blood_cellanno@meta.data$orig.ident)

# 创建分面绘图函数
plot_list <- lapply(sample_types, function(sample){
  subset_cells <- subset(blood_cellanno, subset = orig.ident == sample)
  FeaturePlot(subset_cells, 
              features = genes_present,
              ncol = ceiling(sqrt(length(genes_present))),
              pt.size = 0.5) +
    ggtitle(sample) +  # 添加样本类型标题
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
})

# 使用patchwork包组合图形
library(patchwork)
wrap_plots(plot_list, ncol = 1)  # 垂直排列不同样本的图

# 生成组合图形
combined_plot <- wrap_plots(plot_list, ncol = 1)

# 保存为PDF（矢量图，适合发表）
ggsave("12mFeaturePlots_by_Sample.pdf", 
       plot = combined_plot,
       width = 16, 
       height = 6 * length(sample_types),  # 根据样本数量调整高度
       device = "pdf")



#绘制markergene热图
# 确保你的 marker_genes 是按你想要的顺序排列???
marker_genes <- c("CD3D", 
                  "CD3E", 
                  "CD8A", 
                  "CD8B", 
                  "CD4", 
                  "CCR7", 
                  "LEF1", 
                  "SELL", 
                  "TCF7", 
                  "CD27", 
                  "GZMA", 
                  "GZMB", 
                  "PRF1", 
                  "NKG7", 
                  "GZMK", 
                  "CXCR3", 
                  "GATA3", 
                  "CCR6", 
                  "CXCR5", 
                  "FOXP3", 
                  "CTLA4", 
                  "TIGIT", 
                  "IL2RA", 
                  "TRDV2", 
                  "TRGV9", 
                  "SLC4A10", 
                  "KLRB1") 
# 提取表达数据时，只保留这些基因并按顺序排???
avg_exp <- AverageExpression(
  sce,
  assays = "RNA", # 根据你的数据修改assay名称
  features = marker_genes,  # 这里已经按指定顺序传???
  group.by = "cellType2",
  slot = "data"
)$RNA

# 转换为长格式数据???
avg_exp_df <- as.data.frame(avg_exp) %>%
  tibble::rownames_to_column(var = "Gene") %>%
  tidyr::pivot_longer(cols = -Gene, names_to = "CellType", values_to = "AvgExp")

# 调整marker gene顺序：将 Gene 列转换为因子，并??? marker_genes 的顺序排???
avg_exp_df$Gene <- factor(avg_exp_df$Gene, levels = rev(marker_genes))  # rev() 可反转顺???,levels = rev(marker_genes)：默认情况下，ggplot2 ??? Y 轴是从下往上排列的，所以如果想让第一个基因出现在最上面，可以用 rev() 反转顺序???

# 调整细胞类型顺序
desired_order <- c("Naive CD4+ T cells", 
                  "Central memory CD4+ T cells", 
                  "Cytotoxic CD4+ T cells", 
                  "Th1 cells", 
                  "Th2 cells",
                  "Th17 cells",
                  "Tfh cells",
                  "CD4+ T cells",
                  "Regulatory T cells",
                  "Naive CD8+ T cells",
                  "Central memory CD8+ T cells",
                  "Transitional CD8+ T cells",
                  "Terminal effector CD8+ T cells",
                  "MAIT cells",
                  "Gamma delta T cells",
                  "Double-Negative T cells")

# 将CellType转换为因子并指定顺序
avg_exp_df$CellType <- factor(avg_exp_df$CellType, levels = desired_order)

# 绘制热图
ggplot(avg_exp_df, aes(x = CellType, y = Gene, fill = AvgExp)) +
  geom_tile() +
  scale_fill_gradient(
    low = "lightblue",   # 低表??? = 浅蓝
    high = "darkblue",   # 高表??? = 深蓝
    name = "Average\nexpression"  #名称中的 \n 表示换行（如 "Average\nexpression" 会显示为两行???
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(color = "black"),  # 统一设置所有坐标轴文本为黑???
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_blank(),
    panel.grid = element_blank()
  )


# 2025.06.03
load("data/processed/sce_only.Rdata")

sce@meta.data <- sce@meta.data %>%
    mutate(
      cellType2 = case_when(
          celltype == "CD8_T_Cells" ~ "CD8_T cells",
         celltype == "CD4_T_Cells" ~ "CD4_T cells",
          celltype == "NK_Cells" ~ "NK cells",
         celltype == "B_cells" ~ "B cells",
           celltype == "Monocyte" ~ "Monocytes",
           celltype == "Granulocytes" ~ "Granulocytes",
            # 其他情况保留原分类（或指定为"Unknown"）
             TRUE ~ as.character(celltype)  # 或 TRUE ~ "Unknown"
         )  )
View(sce)
# 检查新列的分布
table(sce@meta.data$cellType2)

# AUcell
library(AUCell)
library(clusterProfiler)
library(ggplot2)

#选取通路
library("msigdbr")

#列出物种支持情况
msigdbr_species()

#拉取人类 GO 基因??? (C5) 或自行定义兴趣基因集
goC5 <- msigdbr(species = "Homo sapiens", category = "C5")

#如果需要转换成 list 形式
genesets <- goC5 %>%
  split(.$gene_symbol, f = .$gs_name)

INTERFERON_genesets <- genesets[c("GOBP_CELLULAR_RESPONSE_TO_INTERFERON_ALPHA",
                       "GOBP_CELLULAR_RESPONSE_TO_INTERFERON_BETA",
                       "GOBP_CELLULAR_RESPONSE_TO_INTERFERON_GAMMA"
                       )]

#查看INTERFERON_genesets的结构（可能是数据框（data.frame）或列表（list），??? AUCell 要求 genesets 是纯基因列表（每个条目是一个基因集，包含基因符号向量）
str(INTERFERON_genesets[[1]]) 

# 如果 genesets 是数据框（data.frame）的列表，需转换格式
INTERFERON_genesets_clean <- lapply(INTERFERON_genesets, function(gs) {
  gs_genes <- gs[["gene_symbol"]]  # 提取 gene_symbol 基因符号???
  gs_genes <- gs_genes[!is.na(gs_genes)]  # 去除NA
  unique(gs_genes)  # 去重（如果存在重复基因）
})

#检查基因匹配情况，确保 genesets_clean 中的基因??? cells_rankings 的基因一???
all_genes_in_genesets <- unique(unlist(INTERFERON_genesets_clean))
genes_in_rankings <- rownames(cells_rankings)
matched_genes <- intersect(all_genes_in_genesets, genes_in_rankings)

cat(
  "Total genes in genesets:", length(all_genes_in_genesets), "\n",
  "Genes in rankings:", length(genes_in_rankings), "\n",
  "Overlapping genes:", length(matched_genes), "\n",
  "Overlap ratio:", round(length(matched_genes) / length(all_genes_in_genesets) * 100, 2), "%\n"
)
#如果匹配??? >20%，继续下一???

# 保存基因集到Excel
# install.packages("writexl")
writexl::write_xlsx(
  as.data.frame(INTERFERON_genesets),  # 确保是数据框格式
  path = "INTERFERON_genesets.xlsx"
)

#获取基因表达矩阵
exprMatrix = GetAssayData(sce, assay = "RNA", layer = "counts")
plotGeneCount(exprMatrix)

#AUCell_buildRankings函数构建细胞排名（AUCell必要步骤???
cells_rankings <- AUCell_buildRankings(exprMatrix, splitByBlocks = TRUE)
#显示细胞的排名结???
cells_rankings
View(cells_rankings@assays@data@listData$ranking)

#计算基因集AUC值（只有每个细胞表达量最高的???5%???10%的基因参与计算；aucMaxRank用于计算AUC的最大排名阈值，默认设置为细胞总数5%???
top_genes <- ceiling(0.1 * nrow(cells_rankings)) #使用???10%基因
cells_AUC <- AUCell_calcAUC(INTERFERON_genesets_clean, cells_rankings, aucMaxRank = top_genes)

# 提取AUC矩阵（行：基因集，列：细胞）
auc_matrix <- getAUC(cells_AUC)

# 将AUC矩阵添加到Seurat对象的metadata
sce <- AddMetaData(sce, metadata = as.data.frame(t(auc_matrix)))
save(sce, file="sce_AUCell_INTERFERON.Rdata")
#至此AUCell分析结束

# 提取仅包含帕金森和对照组的数???
selected_groups <- c("Parkinson(Blood)", "Control(Blood)")
PDHCsce <- sce[, sce$sampleType %in% selected_groups]

# 检查结???
table(PDHCsce$sampleType)
save(PDHCsce, file="PDHCsce.AUCell.Rdata")

#可视化组间基因集活性的差异（箱线图???
ggplot(PDHCsce@meta.data, aes(x = cellType2, y = GOBP_CELLULAR_RESPONSE_TO_INTERFERON_ALPHA, fill = sampleType)) +
  geom_boxplot() +
  theme_classic() +
  labs(title = "CELLULAR_RESPONSE_TO_INTERFERON_ALPHA", y = "AUC score")
#同上代码（只是调整x轴斜???45展示???
ggplot(PDHCsce@meta.data, 
       aes(x = cellType2, 
           y = GOBP_CELLULAR_RESPONSE_TO_INTERFERON_ALPHA, 
           fill = sampleType)) +
  geom_boxplot() +
  theme_classic() +
  labs(title = "CELLULAR_RESPONSE_TO_INTERFERON_ALPHA", y = "AUC score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  # 旋转45度，右对???

# 查看所有唯一的细胞类???
unique(sce@meta.data$cellType2)
#定义你想要的细胞类型顺序（按需修改???
custom_order <- c("CD4_T cells", 
                  "CD8_T cells", 
                  "NK cells", 
                  "Monocytes", 
                  "B cells",
                  "Granulocytes")  # 替换为你的实际细胞类型名???
#将cellType2转换为因子并指定顺序
sce@meta.data$cellType2 <- factor(PDHCsce@meta.data$cellType2, 
                                      levels = custom_order)
#绘图（保持你的原始代码）
ggplot(sce@meta.data, 
       aes(x = cellType2, 
           y = GOBP_CELLULAR_RESPONSE_TO_INTERFERON_ALPHA, 
           fill = sampleType)) +
  geom_boxplot() +
  theme_classic() +
  labs(title = "CELLULAR_RESPONSE_TO_INTERFERON_ALPHA", y = "AUC score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


# 2025.06.03 Statistical analysis
library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)

# fen bu jian yan
stat_results <- list()
cell_types <- unique(sce$cellType2)

for (ct in cell_types) {
  # 提取当前细胞类型数据
  df <- sce@meta.data %>% 
    filter(cellType2 == ct) %>%
    select(sampleType, GOBP_CELLULAR_RESPONSE_TO_INTERFERON_GAMMA) %>%
    mutate(sampleType = droplevels(as.factor(sampleType)))  # 移除未使用的因子水平
  
  # 1. PD-Early vs Healthy control
  res_early <- wilcox.test(
    GOBP_CELLULAR_RESPONSE_TO_INTERFERON_GAMMA ~ sampleType,
    data = df %>% filter(sampleType %in% c("PD-Early", "Healthy control")),
    alternative = "two.sided"
  )
  
  # 2. PD-Late vs Healthy control
  res_late <- wilcox.test(
    GOBP_CELLULAR_RESPONSE_TO_INTERFERON_GAMMA ~ sampleType,
    data = df %>% filter(sampleType %in% c("PD-Late", "Healthy control")),
    alternative = "two.sided"
  )
  
  # 3. PD-Early vs PD-Late (新增)
  res_early_vs_late <- wilcox.test(
    GOBP_CELLULAR_RESPONSE_TO_INTERFERON_GAMMA ~ sampleType,
    data = df %>% filter(sampleType %in% c("PD-Early", "PD-Late")),
    alternative = "two.sided"
  )
  
  stat_results[[ct]] <- data.frame(
    cellType = ct,
    comparison = c("PD-Early_vs_Healthy", "PD-Late_vs_Healthy", "PD-Early_vs_PD-Late"),
    p.value = c(res_early$p.value, res_late$p.value, res_early_vs_late$p.value)
  )
}

# 合并结果并校正p值
final_results <- do.call(rbind, stat_results) %>%
  mutate(p.adj = p.adjust(p.value, method = "fdr"))

# 查看结果
print(final_results, row.names = FALSE)

final_results <- final_results %>%
  mutate(
    # 从comparison列提取组别信息
    group1 = sapply(strsplit(comparison, "_vs_"), `[`, 1),
    group2 = sapply(strsplit(comparison, "_vs_"), `[`, 2),
    # 定义显著性标记
    significance = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01 ~ "**",
      p.adj < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

# openxlsx
# 导出为Excel（可自定义格式）
openxlsx::write.xlsx(
  final_results,
  file = "interferon_GAMMA_response_stats.xlsx",
  colNames = TRUE,      # 保留列名
  rowNames = FALSE,     # 不保留行名
  overwrite = TRUE      # 覆盖已有文件
)

# Barplot
ggplot(sce@meta.data, 
       aes(x = cellType2, 
           y = GOBP_CELLULAR_RESPONSE_TO_INTERFERON_GAMMA, 
           fill = sampleType)) +
  geom_boxplot() +
  scale_fill_manual(values = c("#F8766D", "#91D0C1" ,"#5DB1DC")) +
  labs(title = "CELLULAR_RESPONSE_TO_INTERFERON_GAMMA", y = "AUC score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_cartesian(ylim = c(0, 0.5)) +  # 关键修改：设置Y轴范围为0-0.5
  theme_classic() +
  theme(
    axis.text = element_text(color = "black"),  # 统一设置所有坐标轴文本为黑???
    axis.text.x = element_text(angle = 50, hjust = 1, size = 10),
    axis.title.y = element_text(color = "black"),  # 特别确保Y轴标题为黑色
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )

mycolors <-c('#E64A35','#4DBBD4' ,'#01A187'  ,'#6BD66B','#3C5588'  ,'#F29F80'  ,
             '#8491B6','#91D0C1','#7F5F48','#AF9E85','#4F4FFF','#CE3D33',
             '#739B57','#EFE685','#446983','#BB6239','#5DB1DC','#7F2268','#800202','#D8D8CD'
)



# 2025.06.03 shibai
library(ggplot2)
library(ggpubr)
library(dplyr)
# 1. 准备统计结果数据（添加group1和group2列）
final_results <- final_results %>%
  mutate(
    # 从comparison列提取组别信息
    group1 = sapply(strsplit(comparison, "_vs_"), `[`, 1),
    group2 = sapply(strsplit(comparison, "_vs_"), `[`, 2),
    # 定义显著性标记
    significance = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01 ~ "**",
      p.adj < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

# 2. 定义比较组和y轴位置
comparisons <- list(
  c("Healthy_control", "PD-Early"),
  c("Healthy_control", "PD-Late"),
  c("PD-Early", "PD-Late")
)

y_max <- max(sce@meta.data$GOBP_CELLULAR_RESPONSE_TO_INTERFERON_ALPHA, na.rm = TRUE)
y_positions <- seq(y_max * 1.05, y_max * 1.25, length.out = length(comparisons))

# 3. 绘制箱线图
p <- ggplot(sce@meta.data, 
            aes(x = cellType2, 
                y = GOBP_CELLULAR_RESPONSE_TO_INTERFERON_ALPHA,
                fill = sampleType)) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  geom_point(position = position_jitterdodge(jitter.width = 0.2), 
             size = 0.5, alpha = 0.3) +
  scale_fill_manual(values = c("#1b9e77", "#d95f02", "#7570b3")) +
  labs(x = "Cell Type", y = "AUC Score") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# 4. 添加统计标注
for (i in seq_along(comparisons)) {
  comp <- comparisons[[i]]
  p <- p + stat_pvalue_manual(
    data = final_results %>% 
      filter(group1 == comp[1] & group2 == comp[2]),
    label = "significance",
    y.position = y_positions[i],
    tip.length = 0.01,
    size = 4,
    bracket.size = 0.5
  )
}

print(p)



# 定义比较组
my_comparisons <- list(
  c("Healthy control", "PD-Early"), 
  c("Healthy control", "PD-Late"),
  c("PD-Early", "PD-Late")
)

# 绘图
ggplot(sce@meta.data, 
       aes(x = cellType2, 
           y = GOBP_CELLULAR_RESPONSE_TO_INTERFERON_ALPHA,
           fill = sampleType)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_jitterdodge(), size = 0.5, alpha = 0.3) +
  stat_compare_means(
    comparisons = my_comparisons,
    method = "wilcox.test",
    label = "p.signif",           # 显示星号标记
    symnum.args = list(
      cutpoints = c(0, 0.001, 0.01, 0.05, 1),
      symbols = c("***", "**", "*", "ns")
    )
  ) +
  scale_fill_manual(values = c("#1b9e77", "#d95f02", "#7570b3")) +  # 自定义颜色
  labs(title = "Interferon-alpha Response Activity",
       x = "Cell Type",
       y = "AUC Score") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))



# 2025.05 以下为统计分析组间基因集活性差???!!!!!
library(dplyr)
library(ggplot2)
library(ggpubr)  # 用于添加统计检验结???
# 提取数据（Seurat版本???
plot_data <- PDHCsce@meta.data %>%
  select(cellType2, sampleType, GOBP_CELLULAR_RESPONSE_TO_INTERFERON_ALPHA) %>%
  filter(complete.cases(.))  # 等价于na.omit()

# AUCell评分通常不严格服从正态分布，推荐使用非参数检验（如Wilcoxon???

# 对每种细胞类型分别检???
celltype_stats <- plot_data %>%
  group_by(cellType2) %>%
  summarise(
    p_value = wilcox.test(
      GOBP_CELLULAR_RESPONSE_TO_INTERFERON_ALPHA ~ sampleType,
      exact = FALSE  # 避免小样本时的精确计算警???
    )$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH"),  # 多重检验校???
    significance = case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01 ~ "**",
      p_adj < 0.05 ~ "*",
      TRUE ~ "NS"
    )
  )
print(celltype_stats)
#使用 openxlsx 包导出为excel表格
# install.packages("openxlsx")
library(openxlsx)
wb <- createWorkbook()
addWorksheet(wb, "Statistics")
writeData(wb, "Statistics", celltype_stats)
setColWidths(wb, "Statistics", cols = 1:ncol(celltype_stats), widths = "auto")  # 自动列宽
saveWorkbook(wb, "response to gamma celltype_stat_results.xlsx", overwrite = TRUE)

# 合并校正后p值到原始数据
plot_data <- PDHCsce@meta.data %>%
  left_join(celltype_stats, by = "cellType2")
# 保存plotdata
write.csv(
  plot_data,
  file = "plot_data_with_stats_alpha.csv",
  row.names = FALSE,  # 不保存行???
  quote = FALSE,      # 文本不加引号
  na = ""             # 缺失值显示为???
)

ggplot(plot_data, 
       aes(x = cellType2, y = GOBP_CELLULAR_RESPONSE_TO_INTERFERON_ALPHA)) +
  geom_boxplot(aes(fill = sampleType), width = 0.7, outlier.shape = NA) +
  geom_text(
    data = distinct(plot_data, cellType2, p_adj, significance),
    aes(x = cellType2, 
        y = max(plot_data$GOBP_CELLULAR_RESPONSE_TO_INTERFERON_ALPHA, na.rm = TRUE) * 1.1,
        label = paste0("p.adj = ", round(p_adj, 3), " ", significance)),
    size = 3.5, color = "black", angle = 45, hjust = 1, vjust = 1
  ) +
  scale_fill_manual(
    values = c("Control(Blood)" = "#F8766D", "Parkinson(Blood)" = "#00BFC4"),
    name = "Group"
  ) +
  labs(
    title = "CELLULAR_RESPONSE_TO_INTERFERON_ALPHA",
    y = "AUC score",
    x = NULL,
    caption = "NS: p ??? 0.05, *: p < 0.05, **: p < 0.01, ***: p < 0.001"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.caption = element_text(size = 9),
    legend.position = "right",  # 关键修改：图例位置改为右???
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )

#对比上一段代码，只显???*号，不显示p???
ggplot(plot_data, 
       aes(x = cellType2, y = GOBP_CELLULAR_RESPONSE_TO_INTERFERON_ALPHA)) +
  geom_boxplot(aes(fill = sampleType), width = 0.7, outlier.shape = NA) +
  geom_text(
    data = distinct(plot_data, cellType2, significance),
    aes(x = cellType2, 
        y = max(plot_data$GOBP_CELLULAR_RESPONSE_TO_INTERFERON_ALPHA, na.rm = TRUE) * 0.82,
        label = significance),  # 仅显示星???
    size = 5, color = "black", vjust = 0.5  # 调整大小和位???
  ) +
  scale_fill_manual(
    values = c("Control(Blood)" = "#F8766D", "Parkinson(Blood)" = "#00BFC4"),
    name = "Group"
  ) +
  labs(
    title = "CELLULAR_RESPONSE_TO_INTERFERON_ALPHA",
    y = "AUC score",
    x = NULL,
    caption = "NS: p ??? 0.05, *: p < 0.05, **: p < 0.01, ***: p < 0.001"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 50, hjust = 1, size = 10, color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.caption = element_text(size = 9),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )
#最终出图：对比上一段代码，调整Y轴最大值为0.5，且不展???*解读图例
ggplot(plot_data, 
       aes(x = cellType2, y = GOBP_CELLULAR_RESPONSE_TO_INTERFERON_BETA)) +
  geom_boxplot(aes(fill = sampleType), width = 0.7, outlier.shape = NA) +
  geom_text(
    data = distinct(plot_data, cellType2, significance),
    aes(x = cellType2, 
        y = 0.5 * 0.8,  # 根据新Y轴最大值调整星号位置（0.5*0.82=0.41???
        label = significance),
    size = 5, color = "black", vjust = 0.5
  ) +
  scale_fill_manual(
    values = c("Control(Blood)" = "#F8766D", "Parkinson(Blood)" = "#00BFC4"),
    name = "Group"
  ) +
  labs(
    title = "CELLULAR_RESPONSE_TO_INTERFERON_BETA",
    y = "AUC score",
    x = NULL,
  ) +
  coord_cartesian(ylim = c(0, 0.5)) +  # 关键修改：设置Y轴范围为0-0.5
  theme_classic() +
  theme(
    axis.text = element_text(color = "black"),  # 统一设置所有坐标轴文本为黑???
    axis.text.x = element_text(angle = 50, hjust = 1, size = 10),
    axis.title.y = element_text(color = "black"),  # 特别确保Y轴标题为黑色
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )


#2025.7.7 subgroups of PD monocytes
table(sce$celltype)
monocytes <- subset(sce, subset = celltype == "Monocyte")

# 重新标准化和聚类
monocytes <- NormalizeData(monocytes)
monocytes <- FindVariableFeatures(monocytes)
monocytes <- ScaleData(monocytes)
monocytes <- RunPCA(monocytes, npcs = 15)
# dims取JackStraw显著PCs和Elbow拐点的较小值(12)
monocytes <- JackStraw(monocytes, num.replicate = 100,dims = 15)
monocytes <- ScoreJackStraw(monocytes, dims = 1:15)
JackStrawPlot(monocytes, dims = 1:15) +
  geom_hline(yintercept = 0.05, linetype = 2, color = "red")
ElbowPlot(monocytes, ndims = 30)  # 视觉判断拐点位置

# PCA后有需要可运行Harmony去批???
# 根据JackStraw选定dims(12)用于后面的FindNeighbors函数和RunUMAP
monocytes <- FindNeighbors(monocytes, dims = 1:12)

# 测试不同resolution分群效果，结合亚群marker表达分布，选定resolution
for (res in c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6)) {
  monocytes=FindClusters(monocytes, #graph.name = "CCA_snn", 
                   resolution = res, algorithm = 1)
}

p1_dim=plot_grid(ncol = 3, DimPlot(monocytes, label = TRUE, reduction = "umap", group.by = "RNA_snn_res.0.1") + 
                   ggtitle("louvain_0.1"), DimPlot(monocytes, label = TRUE, reduction = "umap", group.by = "RNA_snn_res.0.2") + 
                   ggtitle("louvain_0.2"), DimPlot(monocytes, label = TRUE, reduction = "umap", group.by = "RNA_snn_res.0.3") + 
                   ggtitle("louvain_0.3"), DimPlot(monocytes, label = TRUE, reduction = "umap", group.by = "RNA_snn_res.0.4") + 
                   ggtitle("louvain_0.4"), DimPlot(monocytes, label = TRUE, reduction = "umap", group.by = "RNA_snn_res.0.5") + 
                   ggtitle("louvain_0.5"), DimPlot(monocytes, label = TRUE, reduction = "umap", group.by = "RNA_snn_res.0.6") + 
                   ggtitle("louvain_0.6"))
ggsave(plot=p1_dim, filename="Dimplot_diff_resolution_high.pdf",height = 10,width = 20)
# 可视化关键标记基因
p2_FeaturePlot <- FeaturePlot(monocytes, features = c("CD14", "FCGR3A", "S100A8", "S100A9"))
ggsave(plot=p2_FeaturePlot, filename="FeaturePlot.pdf",height = 6,width = 8)

p3_tree=clustree(monocytes@meta.data, prefix = "RNA_snn_res.")
ggsave(plot=p3_tree, filename="Tree_diff_resolution.pdf",height = 10,width = 8)
# 选定resolution为0.3
monocytes <- FindClusters(monocytes, resolution = 0.3)
monocytes <- RunUMAP(monocytes, dims = 1:12)

p1_umap_total <- DimPlot(monocytes,reduction = "umap", label = T,pt.size = 0.1,raster=FALSE)    
ggsave(plot=p1_umap_total, filename="UMAP_Monocytes.pdf",height = 8,width = 10)

p2_umap_sampleType <- DimPlot(monocytes,reduction = "umap",group.by = "sampleType", 
                              label = F,pt.size = 0.1,raster=FALSE,cols = c("#F8766D", "#91D0C1" ,"#5DB1DC") ) 
ggsave(plot=p2_umap_sampleType, filename="UMAP_Monocytes_sampleType.pdf",height = 8,width = 10)

library(dplyr)
# 创建包含样本信息的详细统计
cell_counts <- monocytes@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(
    cell_number = n(),
    percent = round(n()/nrow(monocytes@meta.data)*100, 2)
  ) %>%
  arrange(desc(cell_number))
# 查看结果
print(cell_counts)

# 运行FindAllMarkers函数
markers <- FindAllMarkers(
  monocytes,
  only.pos = TRUE,      # 只保留在各亚群中高表达的基因
  min.pct = 0.25,       # 基因至少在25%的亚群细胞中表达
  logfc.threshold = 0.25, # 最小log2 fold change为0.25
  test.use = "wilcox"   # 使用Wilcoxon秩和检验
)
# 添加更严格的筛选条件
significant_markers <- markers %>%
  filter(
    p_val_adj < 0.05,    # 调整后的p值小于0.05
    avg_log2FC > 0.5,    # 平均log2 fold change大于0.5
    pct.1 > 0.5          # 在目标亚群中表达比例>50%
  ) %>%
  group_by(cluster) %>%  # 按亚群分组
  top_n(n = 20, wt = avg_log2FC)  # 每个亚群取log2FC最高的20个基因

library(writexl)
# 将两个数据框保存到同一个Excel文件的不同工作表
write_xlsx(
  list(
    "All_Markers" = markers,
    "Significant_Markers" = significant_markers
  ),
  path = "monocyte_markers.xlsx"
)

top3 <- significant_markers %>%
  group_by(cluster) %>%
  top_n(n = 3, wt = avg_log2FC)

p3_DotPlot <- DotPlot(
  monocytes,
  features = unique(top3$gene),
  group.by = "seurat_clusters"
) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(plot=p3_DotPlot, filename="DotPlot_specific_markers.pdf",height = 5,width = 10)

p4_Heatmap <- DoHeatmap(
  monocytes,
  features = top3$gene,
  group.by = "seurat_clusters",
  size = 3
) + theme(axis.text.y = element_text(size = 6))
ggsave(plot=p4_Heatmap, filename="Heatmap_specific_markers.pdf",height = 5,width = 10)

# 将已经鉴别好的细胞类型的ID输入进去即可
monocytes$subclusters <- plyr::mapvalues(monocytes$seurat_clusters,
                                from = c("0","1","2","3","4","5","6","7","8"),
                                to=c("Classical_C0",
                                     "Classical_C1",
                                     "Non-classical_C2",
                                     "Classical_C3",
                                     "Non-classical_C4",
                                     "Classical_C5",
                                     "Intermediate_C6",
                                     "Classical_C7",
                                     "Non-classical_C8"
                                ))

mycolors <-c('#F29F80','#E64A35','#91D0C1','#01A187','#6BD66B','#5DB1DC','#4DBBD4' ,
             '#8491B6','#446983','#7F2268','#7F5F48','#AF9E85','#4F4FFF','#CE3D33',
             '#739B57','#EFE685','#BB6239','#800202','#D8D8CD','#3C5588'
)
# 出几张关键性的figure
p1_2_umap_total <- DimPlot(monocytes,reduction = "umap", group.by = "subclusters", label = T,pt.size = 0.1,raster=FALSE,cols = mycolors)    
ggsave(plot=p1_2_umap_total, filename="UMAP_Monocytes_annotated.pdf",height = 8,width = 10)

p3_2_DotPlot <- DotPlot(
  monocytes,
  features = unique(top3$gene),
  group.by = "subclusters"
) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(plot=p3_2_DotPlot, filename="DotPlot_specific_markers_annotated.pdf",height = 5,width = 10)

p4_2_Heatmap <- DoHeatmap(
  monocytes,
  features = top3$gene,
  group.by = "subclusters",
  size = 3
) + theme(axis.text.y = element_text(size = 6))
ggsave(plot=p4_2_Heatmap, filename="Heatmap_specific_markers_annotated.pdf",height = 5,width = 10)
save(monocytes, file="Monocytes_annotated.Rdata")

#堆叠直方图展示细胞比例
library(ggplot2)
library(dplyr)

meta_data <- monocytes@meta.data
prop_data <- meta_data %>%
  group_by(sampleType, subclusters) %>%
  summarise(count = n()) %>%
  group_by(sampleType) %>%
  mutate(percentage = count / sum(count) * 100) %>%
  ungroup()
write_xlsx(prop_data, path = "monocyte_subcluster_proportions.xlsx")

# 为每个亚群指定颜色
subcluster_colors <- c(
  "Classical_C0" = "#F29F80",  
  "Classical_C1" = "#E64A35",  
  "Non-classical_C2" = "#91D0C1",  
  "Classical_C3" = "#01A187",  
  "Non-classical_C4" = "#6BD66B",  
  "Classical_C5" = "#5DB1DC",  
  "Intermediate_C6" = "#4DBBD4", 
  "Classical_C7" = "#8491B6",  
  "Non-classical_C8" = "#446983" 
)

existing_subclusters <- unique(prop_data$subclusters)
subcluster_colors <- subcluster_colors[names(subcluster_colors) %in% existing_subclusters]

ggplot(prop_data, aes(x = sampleType, y = percentage, fill = subclusters)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  
  # 使用自定义颜色
  scale_fill_manual(values = subcluster_colors) +
  
  # 添加百分比标签
  geom_text(aes(label = sprintf("%.1f%%", percentage)),
            position = position_stack(vjust = 0.5),
            size = 3, color = "black") +
  
  # 坐标轴和标题
  labs(x = "Sample Type", 
       y = "Percentage of sub-clusters (%)",
       fill = "Monocyte sub-clusters",
       title = "Composition of Monocyte Sub-clusters by Sample Type") +
  
  # 主题设置 - 添加黑色坐标轴线
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.line = element_line(color = "black", size = 0.5),  # 添加坐标轴线
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),  # 可选：移除次要网格线
    # 确保坐标轴从0开始
    plot.margin = margin(10, 10, 10, 10)  # 调整边距防止标签被截断
  ) +
  # 确保y轴从0开始
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))  # 顶部留5%空白

p5_FeaturePlot <- FeaturePlot(monocytes, features = c("IFITM1", "IFITM2", "IFITM3", "IFIT1", "IFIT3", "IRF7", "ISG15"))
ggsave(plot=p5_FeaturePlot, filename="FeaturePlot_soecific_markers.pdf",height = 6,width = 8)

p6_DotPlot <- DotPlot(
  monocytes,
  features = c("IFITM1", "IFITM2", "IFITM3", "IFIT1", "IFIT3", "IRF7", "ISG15"),
  group.by = "subclusters"
) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(plot=p6_DotPlot, filename="DotPlot_specific_IFN_markers.pdf",height = 5,width = 10)


library(Seurat)
library(patchwork)
# 定义感兴趣的基因列表
genes_of_interest <- c("CD14", "S100A8", "FCER1A", "FCGR3A", 
                       "IFIT3", "IFITM3", "IRF7", "ISG15")
# 创建FeaturePlot列表（使用默认蓝灰色阶）
plot_list <- lapply(genes_of_interest, function(gene) {
  FeaturePlot(monocytes, 
              features = gene,
              cols = c("lightgrey", "blue"),  # Seurat默认蓝灰色阶
              order = TRUE,                   # 高表达细胞在上层
              pt.size = 0.5) +               # 点大小
    ggtitle(gene) +                          # 添加基因名作为标题
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "right")
})
# 使用patchwork组合图形（2行4列）
combined_plot <- wrap_plots(plot_list, nrow = 2, ncol = 4) + 
  plot_annotation(title = "Gene Expression in Monocyte Subclusters",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold")))
# 显示图形
print(combined_plot)

# 保存图形
ggsave("FeaturePlot_IFN_specific_markers.pdf", 
       plot = combined_plot,
       width = 18, height = 8)

library(Seurat)
library(patchwork)
# 定义感兴趣的基因列表
genes_of_interest <- c("CD14", "S100A8", "FCER1A", "FCGR3A", 
                       "IFIT3", "IFITM3", "IRF7", "ISG15")
# 计算所有基因的表达范围
expr_matrix <- FetchData(monocytes, vars = genes_of_interest)
# 计算所有基因的表达分位数
q05 <- quantile(as.matrix(expr_matrix), probs = 0.05)
q95 <- quantile(as.matrix(expr_matrix), probs = 0.95)
# 使用scale_color_gradient统一色阶
plot_list <- lapply(genes_of_interest, function(gene) {
  p <- FeaturePlot(monocytes, 
                   features = gene,
                   order = TRUE,
                   pt.size = 0.1) +
    ggtitle(gene) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "right")
  
  # 覆盖默认颜色标度
  p + scale_color_gradient(low = "lightgrey", 
                           high = "blue",
                           limits = c(q05, q95))  # 统一范围
})

# 组合图形
wrap_plots(plot_list, nrow = 2, ncol = 4)



# 2025.7.8  C1C4亚群功能注释
# 找出所有亚群相对于其余亚群的差异基因
all_markers <- FindAllMarkers(
  monocytes,
  only.pos = TRUE,      # 只保留在目标亚群中高表达的基因
  min.pct = 0.25,       # 在至少25%的细胞中表达
  logfc.threshold = 0.5, # 最小log2 fold change为0.5
  test.use = "wilcox"   # 使用Wilcoxon秩和检验
)
# 筛选显著差异基因 (调整后p<0.05, logFC>1)
significant_markers <- all_markers %>%
  filter(p_val_adj < 0.05 & avg_log2FC > 1)
# 保存结果
write.csv(significant_markers, "monocyte_subcluster_specific_markers.csv", row.names = FALSE)

# 提取Classical_C1亚群的标记基因
classical_c1_markers <- significant_markers %>%
  filter(cluster == "1") %>%
  arrange(desc(avg_log2FC))
# 提取Non-classical_C4亚群的标记基因
nonclassical_c4_markers <- significant_markers %>%
  filter(cluster == "4") %>%
  arrange(desc(avg_log2FC))

classical_genes <- classical_c1_markers$gene
nonclassical_genes <- nonclassical_c4_markers$gene

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot) 
# 转换基因ID（Symbol转EntrezID）
classical_entrez <- bitr(classical_genes, 
                         fromType = "SYMBOL", 
                         toType = "ENTREZID", 
                         OrgDb = org.Hs.eg.db)

nonclassical_entrez <- bitr(nonclassical_genes, 
                            fromType = "SYMBOL", 
                            toType = "ENTREZID", 
                            OrgDb = org.Hs.eg.db)
# Classical_C1亚群GO分析
go_classical <- enrichGO(
  gene = classical_entrez$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",  # 生物学过程，可改为"MF"(分子功能)或"CC"(细胞组分)
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE  # 结果中显示基因符号
)

# Non-classical_C4亚群GO分析
go_nonclassical <- enrichGO(
  gene = nonclassical_entrez$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)
# 创建结果目录
if(!dir.exists("GO_results")) dir.create("GO_results")
# 保存Classical_C1结果
write.csv(as.data.frame(go_classical), 
          "GO_results/Classical_C1_GO_enrichment.csv", 
          row.names = FALSE)
# 保存Non-classical_C4结果
write.csv(as.data.frame(go_nonclassical), 
          "GO_results/Nonclassical_C4_GO_enrichment.csv", 
          row.names = FALSE)

# 关联网络图可视化
# 计算GO terms相似性矩阵
go_classical_sim <- pairwise_termsim(go_classical)
go_nonclassical_sim <- pairwise_termsim(go_nonclassical)

# Classical_C1网络图
p_classical <- emapplot(go_classical_sim, 
                        showCategory = 20, #showCategory控制显示的GO terms数量
                        color = "p.adjust",
                        layout = "fr") +
  ggtitle("Classical_C1 GO Network") +
  theme(plot.title = element_text(hjust = 0.5, face="bold"))

# Non-classical_C4网络图
p_nonclassical <- emapplot(go_nonclassical_sim, 
                           showCategory = 20,
                           color = "p.adjust",
                           layout = "fr") +
  ggtitle("Non-classical_C4 GO Network") +
  theme(plot.title = element_text(hjust = 0.5, face="bold"))

# 保存网络图
ggsave("GO_results/Classical_C1_GO_network.pdf", 
       p_classical, width=12, height=6)
ggsave("GO_results/Nonclassical_C4_GO_network.pdf", 
       p_nonclassical, width=12, height=6)


#GO通路-基因网络图
# Classical_C1通路-基因网络
cnetplot(go_classical, 
         showCategory = 10,
         foldChange = classical_c1_markers$avg_log2FC,
         circular = FALSE)

# Non-classical_C4通路-基因网络
cnetplot(go_nonclassical, 
         showCategory = 10,
         foldChange = nonclassical_c4_markers$avg_log2FC,
         circular = FALSE)

# GO富集弦图/Chord Diagram
library(dplyr)
library(tidyr)
# 准备Classical_C1数据
go_classical <- as.data.frame(go_classical)
c1_data <- go_classical %>%
  dplyr::mutate(
    category = "Classical_C1",
    logP = -log10(p.adjust)
  ) %>%
  dplyr::select(ID, Description, geneID, logP, category) %>%
  tidyr::separate_rows(geneID, sep = "/")

# 准备Non-classical_C4数据
go_nonclassical <- as.data.frame(go_nonclassical)
c4_data <- go_nonclassical %>%
  dplyr::mutate(
    category = "Non-classical_C4",
    logP = -log10(p.adjust)
  ) %>%
  dplyr::select(ID, Description, geneID, logP, category) %>%
  tidyr::separate_rows(geneID, sep = "/")

# 合并数据
combined_data <- bind_rows(c1_data, c4_data) %>%
  rename(term = Description, genes = geneID)

library(GOplot)
# 创建弦图输入对象
chord_data <- chord_dat(
  data = combined_data,
  process = unique(combined_data$term),
  genes = unique(combined_data$genes)
)

# 绘制基础弦图
GOChord(
  data = chord_data,
  title = "Monocyte Subclusters GO Enrichment",
  space = 0.02,          # 元素间距
  gene.order = 'logFC',  # 按logFC排序
  gene.size = 3,         # 基因标签大小
  gene.space = 0.25,     # 基因标签间距
  lfc.col = c('red', 'white', 'blue')  # 颜色梯度
)

library(dplyr)
library(tidyr)
library(GOplot)
library(circlize)
# 准备数据
c1_data <- as.data.frame(go_classical) %>%
  arrange(p.adjust) %>%
  head(10) %>%
  dplyr::select(term = Description, genes = geneID) %>%
  tidyr::separate_rows(genes, sep = "/")

# 创建矩阵
term_genes <- table(c1_data$term, c1_data$genes)

# 设置图形参数
par(mar = c(1, 1, 3, 1))  # 增加顶部边距放标题

# 绘制弦图
chordDiagram(
  term_genes,
  grid.col = c(
    setNames(rep("#E64A35", nrow(term_genes)), rownames(term_genes)),
    setNames(rep("grey70", ncol(term_genes)), colnames(term_genes))
  ),
  annotationTrack = c("grid", "axis"),
  preAllocateTracks = list(track.height = 0.2)
)

# 添加标签和标题
circos.trackPlotRegion(
  track.index = 1,
  panel.fun = function(x, y) {
    sector.index = get.cell.meta.data("sector.index")
    circos.text(CELL_META$xcenter, CELL_META$ylim[1], 
                sector.index, facing = "clockwise",
                niceFacing = TRUE, adj = c(0, 0.5), cex = 0.7)
  },
  bg.border = NA
)

title("Classical_C1 Top 10 GO Pathways", cex.main = 1.2)
legend("right", pch = 15, col = c("#E64A35", "grey70"), 
       legend = c("GO Terms", "Genes"), title = "Elements")

pdf("Chord_C1_GO.pdf", width = 10, height = 10)
# 绘图代码
dev.off()
  

# 三组间C4亚群干扰素相关基因表达
DotPlot(
  subset(monocytes, subset = subclusters == "Non-classical_C4"),
  features = c("IFIT2", "IFIT3","IFITM3", "IRF7", "IRGM1", "ISG15", "IFNA", "IFNB", "IFNG", "IFNAR1", "IFNGR1", "JAK1", "JAK2", "STAT1", "STAT2"),
  group.by = "sampleType",
  cols = c("lightgrey", "#E41A1C"),  # 低-高表达颜色
  dot.scale = 6                    # 点大小缩放因子
) +
  labs(
    x = "",
    y = "Sample Type",
    title = "Non-classical_C4"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )
pdf("DotPlot_IFN_markers_C4_between_groups.pdf", width = 5.5, height = 3.5)

DotPlot(
  subset(monocytes, subset = subclusters == "Classical_C1"),
  features = c("IFITM3", "ISG15"),
  group.by = "sampleType",
  cols = c("lightgrey", "#E41A1C"),  # 低-高表达颜色
  dot.scale = 6                    # 点大小缩放因子
) +
  labs(
    x = "",
    y = "Sample Type",
    title = "Classical_C1"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )
pdf("DotPlot_IFN_markers_C1_between_groups.pdf", width = 5.5, height = 3.5)



# 2025.8.1 Brain scRNA-seq of PD PBMCs
# 检查细胞注释列（metadata 中的 Simplified_Idents）
head(scPD_AllCells_Annotated@meta.data$Simplified_Idents)
# 检查细胞类型名称
print(unique(scPD_AllCells_Annotated@meta.data$Simplified_Idents))
# 查看一下各组细胞的数量
table(scPD_AllCells_Annotated@meta.data$Group)
table(scPD_AllCells_Annotated@meta.data$Simplified_Idents)

mycolors <-c('#91D0C1','#739B57','#7F5F48','#AF9E85','#BB6239','#446983','#D8D8CD','#800202','#CE3D33','#EFE685','#5DB1DC','#7F2268','#4F4FFF','#3A5FCD','#6B8CAF'
)
# 出几张关键性的figure
p1_umap_celltype <- DimPlot(scPD_AllCells_Annotated,reduction = "umap",group.by = "Simplified_Idents", 
                            label = T,pt.size = 0.1,raster=FALSE,cols = mycolors)    

p2_umap_group <- DimPlot(scPD_AllCells_Annotated,reduction = "umap",group.by = "Group", 
                         label = T,pt.size = 0.1,raster=FALSE,cols = c("#F8766D", "#5DB1DC", "#4F4FFF", "#6B8CAF") ) 
ggsave(plot=p2_umap_group, filename="UMAP_group_810.pdf",height = 8,width = 10)

# 检查目标基因是否在数据中
marker_genes <- c("CD3D", "CD8B", "CD4", "CD79A", "BANK1", "NKG7", "GNLY", "S100A9", "LYZ", "CD14", "FCER1A", "GP9", "TMEM40", "SOX4", "CYTL1")
# 检查哪些基因在数据中
missing_genes <- setdiff(marker_genes, rownames(scPD_AllCells_Annotated))
if (length(missing_genes) > 0) {
  warning("以下基因不在数据中: ", paste(missing_genes, collapse = ", "))
} else {
  print("所有基因均存在！")
}
# 设置细胞类型列（Simplified_Idents）
Idents(scPD_AllCells_Annotated) <- "Simplified_Idents"

# 绘制 DotPlot
p <- DotPlot(
  scPD_AllCells_Annotated,
  features = marker_genes,
  cols = c("lightgrey", "blue"),
  dot.scale = 6
) + 
  scale_y_discrete(limits = c("T cells", "B cells", "NK cells", "Monocytes", "Dendritic cells", "Other myeloïd", "HSC")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p)
ggsave("DotPlot_MarkerGenes_96.pdf", plot = p, width = 9, height = 6)

# 提取 PD 和 CTRL 组的细胞
subset_data <- subset(scPD_AllCells_Annotated, subset = Group %in% c("PD", "CTRL"))
save(subset_data, file="sce_PD.Rdata")
# 检查提取后的 Group 分布
table(subset_data@meta.data$Group)

# 计算各组中细胞类型的比例
cell_prop <- subset_data@meta.data %>%
  group_by(Group, Simplified_Idents) %>%
  summarise(n = n()) %>%
  mutate(proportion = n / sum(n))  # 计算比例
# 查看计算结果
print(cell_prop)
write_xlsx(cell_prop, path = "Celltype_proportions_PD_MSA_PSP_CTRL.xlsx")

# 定义细胞类型顺序（必须与数据中的名称完全一致）
cell_order <- c(
  "T cells", 
  "B cells", 
  "NK cells", 
  "Monocytes", 
  "Dendritic cells", 
  "Other myeloïd", 
  "HSC"
)
# 定义每种细胞类型的颜色（按顺序匹配）
cell_colors <- c(
  "T cells" = "#D8D8CD",        
  "B cells" = "#91D0C1",        
  "NK cells" = "#BB6239",       
  "Monocytes" = "#AF9E85",      
  "Dendritic cells" = "#739B57", 
  "Other myeloid" = "#446983",  
  "HSC" = "#7F5F48"            
)
# 强制细胞类型顺序
cell_prop$Simplified_Idents <- factor(
  cell_prop$Simplified_Idents,
  levels = cell_order)

p <- ggplot(cell_prop, aes(x = Group, y = proportion, fill = Simplified_Idents)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +  # width 调整柱宽
  scale_fill_manual(values = cell_colors) +                       # 应用自定义颜色
  labs(
    title = "Cell Type Proportion",
    x = "",
    y = "Cell proportion (%)",
    fill = "Cell type"
  ) +
  # 主题设置 - 添加黑色坐标轴线
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.line = element_line(color = "black", size = 0.5),  # 添加坐标轴线
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),  # 可选：移除次要网格线
    # 确保坐标轴从0开始
    plot.margin = margin(10, 10, 10, 10)  # 调整边距防止标签被截断
  ) +
  # 确保y轴从0开始
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))
  )

# 显示图形
print(p)
# 保存高清图
ggsave(
  "Celltype_proportions_PD_CTRL_56.pdf",
  plot = p,
  width = 5,
  height = 6)


# 精简对象（保留必需的层）
scPD_AllCells_Annotated <- DietSeurat(
  scPD_AllCells_Annotated,
  counts = TRUE,          # 保留原始计数
  data = TRUE,            # 保留标准化数据
  scale.data = FALSE,     # 删除缩放数据（占用大）
  assays = "RNA"          # 仅保留 RNA assay
)
save(scPD_AllCells_Annotated, file="sce_ALL.Rdata")
# 尝试提取子集
subset_data <- subset(scPD_AllCells_Annotated, subset = Group %in% c("PD", "CTRL"))
save(subset_data, file="sce_PD.Rdata")

p <- DotPlot(
  scPD_AllCells_Annotated,
  features = c("IFIT1", "IFIT2", "IFIT3", "IFITM3", "IRF7", "ISG15", "IFNAR1", "IFNGR1",  "STAT1", "STAT2"),
  group.by = "Group"
) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p)
ggsave(plot=p, filename="DotPlot_specific_IFN_markers.pdf",height = 5,width = 10)

# 使用ComplexHeatmap包绘制兴趣基因表达热图
# 1. 提取感兴趣的基因
genes_of_interest <- c("IFIT1", "IFIT2", "IFIT3", "IFITM3", "IRF7", "IRGM1", "ISG15", "IFNA", "IFNB", "IFNG", "IFNAR1", "IFNGR1", "JAK1", "JAk2", "STAT1", "STAT2")
# 2. 确保基因存在于数据中
genes_present <- genes_of_interest[genes_of_interest %in% rownames(scPD_AllCells_Annotated)]
if(length(genes_present) < length(genes_of_interest)) {
  warning("以下基因不存在于数据中: ", 
          paste(setdiff(genes_of_interest, genes_present), collapse = ", "))
}

library(ComplexHeatmap)
# 准备矩阵数据
mat <- scPD_AllCells_Annotated@assays$RNA@data[genes_present, ]
#或者 mat <- layerData(sce, assay = "RNA", layer = "data")[genes_present, ]
group_info <- scPD_AllCells_Annotated@meta.data$Group
# 计算每组平均表达
avg_mat <- sapply(split(colnames(mat), group_info), function(cells){
  rowMeans(mat[, cells, drop = FALSE])
})
# Z-score标准化
scaled_mat <- t(scale(t(avg_mat)))
# 绘制热图
ht <- Heatmap(t(scaled_mat),  # 关键修改：转置矩阵
        name = "Z-score",
        col = circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red")),
        row_names_gp = gpar(
          fontsize = 12,        # 样本名称大小
          col = "black"     # 字体颜色
        ),
        column_names_gp = gpar(
          fontsize = 12,         # 基因名称大小
          col = "black"        # 字体颜色
        ),
        column_title = "Interested interferon-response genes in PBMCs ",
        cluster_rows = FALSE,  # 现在控制样本的聚类
        cluster_columns = TRUE,  # 现在控制基因的聚类
        heatmap_legend_param = list(title_position = "topcenter"))
pdf("Heatmap_specific_IFN_markers_PBMCs.pdf", width=10, height=6)
draw(ht)  
dev.off()

#
mono_data <- subset(scPD_AllCells_Annotated, 
                    subset = Simplified_Idents == "Monocytes")
table(mono_data@meta.data$Simplified_Idents)
saveRDS(mono_data, file = "sce_Monocytes.rds")
p <- DotPlot(
  sce_Monocytes,
  features = c("IFIT1", "IFIT2", "IFIT3", "IFITM3", "IRF7", "ISG15", "IFNAR1", "IFNGR1",  "STAT1", "STAT2"),
  group.by = "Group"
) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p)
ggsave(plot=p, filename="DotPlot_specific_IFN_markers_monocytes.pdf",height = 5,width = 10)

# 1. 提取感兴趣的基因
genes_of_interest <- c("IFIT1", "IFIT2", "IFIT3", "IFITM3", "IRF7", "IRGM1", "ISG15", "IFNA", "IFNB", "IFNG", "IFNAR1", "IFNGR1", "JAK1", "JAk2", "STAT1", "STAT2")
# 2. 确保基因存在于数据中
genes_present <- genes_of_interest[genes_of_interest %in% rownames(scPD_AllCells_Annotated)]
if(length(genes_present) < length(genes_of_interest)) {
  warning("以下基因不存在于数据中: ", 
          paste(setdiff(genes_of_interest, genes_present), collapse = ", "))
}
library(ComplexHeatmap)
# 准备矩阵数据
mat <- sce_Monocytes@assays$RNA@data[genes_present, ]
#或者 mat <- layerData(sce, assay = "RNA", layer = "data")[genes_present, ]
group_info <- sce_Monocytes@meta.data$Group
# 计算每组平均表达
avg_mat <- sapply(split(colnames(mat), group_info), function(cells){
  rowMeans(mat[, cells, drop = FALSE])
})
# Z-score标准化
scaled_mat <- t(scale(t(avg_mat)))
# 绘制热图
ht <- Heatmap(t(scaled_mat),  # 关键修改：转置矩阵
              name = "Z-score",
              col = circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red")),
              row_names_gp = gpar(
                fontsize = 12,        # 样本名称大小
                col = "black"     # 字体颜色
              ),
              column_names_gp = gpar(
                fontsize = 12,         # 基因名称大小
                col = "black"        # 字体颜色
              ),
              column_title = "Interested interferon-response genes in PBMCs ",
              cluster_rows = FALSE,  # 现在控制样本的聚类
              cluster_columns = TRUE,  # 现在控制基因的聚类
              heatmap_legend_param = list(title_position = "topcenter"))
pdf("Heatmap_specific_IFN_markers_Monocytes.pdf", width=10, height=6)
draw(ht)  
dev.off()



# 2025.8.2  AUcell
library(AUCell)
library(clusterProfiler)
library(ggplot2)
#选取通路
library("msigdbr")
#列出物种支持情况
msigdbr_species()
#拉取人类 GO 基因??? (C5) 
goC5 <- msigdbr(species = "Homo sapiens", category = "C5")
#如果需要转换成 list 形式
genesets <- goC5 %>%
  split(.$gene_symbol, f = .$gs_name)

INTERFERON_genesets <- genesets[c("GOBP_CELLULAR_RESPONSE_TO_INTERFERON_ALPHA",
                                  "GOBP_CELLULAR_RESPONSE_TO_INTERFERON_BETA",
                                  "GOBP_CELLULAR_RESPONSE_TO_TYPE_II_INTERFERON")]

#查看INTERFERON_genesets的结构（可能是数据框（data.frame）或列表（list），??? AUCell 要求 genesets 是纯基因列表（每个条目是一个基因集，包含基因符号向量）
str(INTERFERON_genesets[[1]]) 

# 如果 genesets 是数据框（data.frame）的列表，需转换格式
INTERFERON_genesets_clean <- lapply(INTERFERON_genesets, function(gs) {
  gs_genes <- gs[["gene_symbol"]]  # 提取 gene_symbol 基因符号???
  gs_genes <- gs_genes[!is.na(gs_genes)]  # 去除NA
  unique(gs_genes)  # 去重（如果存在重复基因）
})

#获取基因表达矩阵
exprMatrix = GetAssayData(subset_data, assay = "RNA", layer = "counts")
plotGeneCount(exprMatrix)

#AUCell_buildRankings函数构建细胞排名（AUCell必要步骤???
cells_rankings <- AUCell_buildRankings(exprMatrix, splitByBlocks = TRUE)
#显示细胞的排名结???
cells_rankings
View(cells_rankings@assays@data@listData$ranking)

#计算基因集AUC值（只有每个细胞表达量最高的???5%???10%的基因参与计算；aucMaxRank用于计算AUC的最大排名阈值，默认设置为细胞总数5%???
top_genes <- ceiling(0.1 * nrow(cells_rankings)) #使用???10%基因
cells_AUC <- AUCell_calcAUC(INTERFERON_genesets_clean, cells_rankings, aucMaxRank = top_genes)

# 提取AUC矩阵（行：基因集，列：细胞）
auc_matrix <- getAUC(cells_AUC)

# 将AUC矩阵添加到Seurat对象的metadata
sce <- AddMetaData(subset_data, metadata = as.data.frame(t(auc_matrix)))
save(sce, file="sce_PD_INTERFERON.Rdata")
#至此AUCell分析结束

# Statistical analysis
library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)

# 定义要分析的通路名称
pathway <- "GOBP_CELLULAR_RESPONSE_TO_TYPE_II_INTERFERON"
# 提取需要的metadata数据
meta_data <- sce@meta.data[, c("Simplified_Idents", "Group", pathway)]
# 获取所有细胞类型
cell_types <- unique(meta_data$Simplified_Idents)
# 创建结果数据框
results_df <- data.frame(
  cell_type = character(),
  p_value = numeric(),
  test_used = character(),
  mean_PD = numeric(),
  mean_CTRL = numeric(),
  n_PD = integer(),
  n_CTRL = integer(),
  stringsAsFactors = FALSE
)

# 对每个细胞类型进行检验
for(ct in cell_types) {
  # 筛选当前细胞类型的数据
  ct_data <- meta_data[meta_data$Simplified_Idents == ct, ]
  
  # 提取PD和CTRL组的得分
  pd_scores <- na.omit(ct_data[ct_data$Group == "PD", pathway])
  ctrl_scores <- na.omit(ct_data[ct_data$Group == "CTRL", pathway])
  
  # 处理超大样本情况
  if(length(pd_scores) > 5000 | length(ctrl_scores) > 5000) {
    set.seed(123)
    max_samples <- min(5000, length(pd_scores), length(ctrl_scores))
    pd_scores <- sample(pd_scores, max_samples)
    ctrl_scores <- sample(ctrl_scores, max_samples)
    message(paste("Subsampled", ct, "to", max_samples, "cells per group"))
    
    # 对大样本使用渐进性检验
    test_result <- wilcox.test(pd_scores, ctrl_scores, exact = FALSE)
    test_used <- "Asymptotic Wilcoxon (subsampled)"
    
  } else if(length(pd_scores) >= 3 & length(ctrl_scores) >= 3) {
    # 正态性检验
    norm_test_pd <- tryCatch(shapiro.test(pd_scores), error = function(e) list(p.value = NA))
    norm_test_ctrl <- tryCatch(shapiro.test(ctrl_scores), error = function(e) list(p.value = NA))
    
    # 根据正态性结果选择检验方法
    if(!is.na(norm_test_pd$p.value) && !is.na(norm_test_ctrl$p.value) &&
       norm_test_pd$p.value > 0.05 && norm_test_ctrl$p.value > 0.05) {
      
      # 方差齐性检验
      var_test <- var.test(pd_scores, ctrl_scores)
      
      if(var_test$p.value > 0.05) {
        # t检验
        test_result <- t.test(pd_scores, ctrl_scores)
        test_used <- "Student's t-test"
      } else {
        # Welch t检验
        test_result <- t.test(pd_scores, ctrl_scores, var.equal = FALSE)
        test_used <- "Welch's t-test"
      }
    } else {
      # Wilcoxon秩和检验
      test_result <- wilcox.test(pd_scores, ctrl_scores)
      test_used <- "Wilcoxon rank-sum test"
    }
  } else {
    message(paste("Skipping", ct, "- insufficient samples (PD:", 
                  length(pd_scores), "CTRL:", length(ctrl_scores), ")"))
    next
  }
  
  # 存储结果
  results_df <- rbind(results_df, data.frame(
    cell_type = ct,
    p_value = test_result$p.value,
    test_used = test_used,
    mean_PD = mean(pd_scores),
    mean_CTRL = mean(ctrl_scores),
    n_PD = length(pd_scores),
    n_CTRL = length(ctrl_scores),
    stringsAsFactors = FALSE
  ))
}

# 多重检验校正
results_df$adj_p_value <- p.adjust(results_df$p_value, method = "BH")
# 按校正后p值排序
results_df <- results_df[order(results_df$adj_p_value), ]
# 输出结果
print(results_df)
# 保存结果
write.csv(results_df, "PD_vs_CTRL_INTERFERON_GAMMA_pathway_results.csv", row.names = FALSE)


library(ggplot2)
library(ggpubr)

# 设置分组颜色（PD = 蓝色, CTRL = 红色）
group_colors <- c("PD" = "#5DB1DC", "CTRL" = "#F8766D")

# 创建绘图数据（仅包含有统计结果的细胞类型）
plot_data <- meta_data[meta_data$Simplified_Idents %in% results_df$cell_type, ]

# 绘制箱线图
p <- ggplot(plot_data, 
            aes(x = Simplified_Idents, 
                y = GOBP_CELLULAR_RESPONSE_TO_TYPE_II_INTERFERON, 
                fill = Group)) +
  
  # 箱线图主体
  geom_boxplot(outlier.shape = NA, width = 0.7, alpha = 0.8) +
  
  # 数据点（添加轻微抖动避免重叠）
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.7), 
              size = 0.8, alpha = 0.4, aes(color = Group)) +
  
  # 添加统计显著性标记
  stat_compare_means(
    aes(group = Group),
    method = "wilcox.test",
    label = "p.signif",  # 显示星号标记
    symnum.args = list(
      cutpoints = c(0, 0.001, 0.01, 0.05, 1),
      symbols = c("***", "**", "*", "ns")
    ),
    size = 4,
    vjust = 0.5,
    label.y = max(plot_data$GOBP_CELLULAR_RESPONSE_TO_TYPE_II_INTERFERON, na.rm = TRUE) * 1.05
  ) +
  
  # 设置颜色
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  
  # 标题和坐标轴标签
  labs(title = "GOBP_CELLULAR_RESPONSE_TO_TYPE_II_INTERFERON Activity",
       subtitle = "Comparison between PD and CTRL groups",
       x = "Cell Type",
       y = "AUCell Score",
       fill = "Group") +
  
  # 主题设置
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    legend.position = "right",
    panel.grid.major = element_line(colour = "grey90", linewidth = 0.2),
    panel.grid.minor = element_blank()
  ) +
  
  # 调整y轴范围
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))  # 为显著性标记留出空间

# 显示图形
print(p)

ggsave("INTERFERON_GAMMA_pathway_boxplot.pdf", 
       plot = p, 
       width = 10, 
       height = 6)



# 2025.8.25 A53T mice peripheral blood monocyte subsets
blood_cellanno <- readRDS("data/processed/normalized.rds")
table(blood_cellanno$cell_type_20_0.8)
monocytes <- subset(blood_cellanno, subset = cell_type_20_0.8 == "Monocytes")
save(monocytes, file="Monocytes.Rdata")

# 重新标准化和聚类
monocytes <- NormalizeData(monocytes)
monocytes <- FindVariableFeatures(monocytes)
monocytes <- ScaleData(monocytes)
monocytes <- RunPCA(monocytes, npcs = 15)
# dims取JackStraw显著PCs和Elbow拐点的较小值(12)
monocytes <- JackStraw(monocytes, num.replicate = 100,dims = 15)
monocytes <- ScoreJackStraw(monocytes, dims = 1:15)
JackStrawPlot(monocytes, dims = 1:15) +
  geom_hline(yintercept = 0.05, linetype = 2, color = "red")
ElbowPlot(monocytes, ndims = 30)  # 视觉判断拐点位置

# PCA后有需要可运行Harmony去批???
# 根据JackStraw选定dims(12)用于后面的FindNeighbors函数和RunUMAP
monocytes <- FindNeighbors(monocytes, dims = 1:12)

# 测试不同resolution分群效果，结合亚群marker表达分布，选定resolution
for (res in c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6)) {
  monocytes=FindClusters(monocytes, #graph.name = "CCA_snn", 
                         resolution = res, algorithm = 1)
}

p1_dim=plot_grid(ncol = 3, DimPlot(monocytes, label = TRUE, reduction = "umap", group.by = "RNA_snn_res.0.1") + 
                   ggtitle("louvain_0.1"), DimPlot(monocytes, label = TRUE, reduction = "umap", group.by = "RNA_snn_res.0.2") + 
                   ggtitle("louvain_0.2"), DimPlot(monocytes, label = TRUE, reduction = "umap", group.by = "RNA_snn_res.0.3") + 
                   ggtitle("louvain_0.3"), DimPlot(monocytes, label = TRUE, reduction = "umap", group.by = "RNA_snn_res.0.4") + 
                   ggtitle("louvain_0.4"), DimPlot(monocytes, label = TRUE, reduction = "umap", group.by = "RNA_snn_res.0.5") + 
                   ggtitle("louvain_0.5"), DimPlot(monocytes, label = TRUE, reduction = "umap", group.by = "RNA_snn_res.0.6") + 
                   ggtitle("louvain_0.6"))
ggsave(plot=p1_dim, filename="Dimplot_diff_resolution_high.pdf",height = 10,width = 20)
# 可视化关键标记基因
p2_FeaturePlot <- FeaturePlot(monocytes, features = c("CD14", "FCGR3A", "S100A8", "S100A9"))
ggsave(plot=p2_FeaturePlot, filename="FeaturePlot.pdf",height = 6,width = 8)

p3_tree=clustree(monocytes@meta.data, prefix = "RNA_snn_res.")
ggsave(plot=p3_tree, filename="Tree_diff_resolution.pdf",height = 10,width = 8)
# 选定resolution为0.3
monocytes <- FindClusters(monocytes, resolution = 0.3)
monocytes <- RunUMAP(monocytes, dims = 1:12)

p1_umap_total <- DimPlot(monocytes,reduction = "umap", label = T,pt.size = 0.1,raster=FALSE)    
ggsave(plot=p1_umap_total, filename="UMAP_Monocytes.pdf",height = 8,width = 10)

p2_umap_sampleType <- DimPlot(monocytes,reduction = "umap",group.by = "sampleType", 
                              label = F,pt.size = 0.1,raster=FALSE,cols = c("#F8766D", "#91D0C1" ,"#5DB1DC") ) 
ggsave(plot=p2_umap_sampleType, filename="UMAP_Monocytes_sampleType.pdf",height = 8,width = 10)

library(dplyr)
# 创建包含样本信息的详细统计
cell_counts <- monocytes@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(
    cell_number = n(),
    percent = round(n()/nrow(monocytes@meta.data)*100, 2)
  ) %>%
  arrange(desc(cell_number))
# 查看结果
print(cell_counts)

# 运行FindAllMarkers函数
markers <- FindAllMarkers(
  monocytes,
  only.pos = TRUE,      # 只保留在各亚群中高表达的基因
  min.pct = 0.25,       # 基因至少在25%的亚群细胞中表达
  logfc.threshold = 0.25, # 最小log2 fold change为0.25
  test.use = "wilcox"   # 使用Wilcoxon秩和检验
)
# 添加更严格的筛选条件
significant_markers <- markers %>%
  filter(
    p_val_adj < 0.05,    # 调整后的p值小于0.05
    avg_log2FC > 0.5,    # 平均log2 fold change大于0.5
    pct.1 > 0.5          # 在目标亚群中表达比例>50%
  ) %>%
  group_by(cluster) %>%  # 按亚群分组
  top_n(n = 20, wt = avg_log2FC)  # 每个亚群取log2FC最高的20个基因

library(writexl)
# 将两个数据框保存到同一个Excel文件的不同工作表
write_xlsx(
  list(
    "All_Markers" = markers,
    "Significant_Markers" = significant_markers
  ),
  path = "monocyte_markers.xlsx"
)

top3 <- significant_markers %>%
  group_by(cluster) %>%
  top_n(n = 3, wt = avg_log2FC)

p3_DotPlot <- DotPlot(
  monocytes,
  features = unique(top3$gene),
  group.by = "seurat_clusters"
) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(plot=p3_DotPlot, filename="DotPlot_specific_markers.pdf",height = 5,width = 10)

p4_Heatmap <- DoHeatmap(
  monocytes,
  features = top3$gene,
  group.by = "seurat_clusters",
  size = 3
) + theme(axis.text.y = element_text(size = 6))
ggsave(plot=p4_Heatmap, filename="Heatmap_specific_markers.pdf",height = 5,width = 10)

# 将已经鉴别好的细胞类型的ID输入进去即可
monocytes$subclusters <- plyr::mapvalues(monocytes$seurat_clusters,
                                         from = c("0","1","2","3","4","5","6","7","8"),
                                         to=c("Classical_C0",
                                              "Classical_C1",
                                              "Non-classical_C2",
                                              "Classical_C3",
                                              "Non-classical_C4",
                                              "Classical_C5",
                                              "Intermediate_C6",
                                              "Classical_C7",
                                              "Non-classical_C8"
                                         ))

mycolors <-c('#F29F80','#E64A35','#91D0C1','#01A187','#6BD66B','#5DB1DC','#4DBBD4' ,
             '#8491B6','#446983','#7F2268','#7F5F48','#AF9E85','#4F4FFF','#CE3D33',
             '#739B57','#EFE685','#BB6239','#800202','#D8D8CD','#3C5588'
)
# 出几张关键性的figure
p1_2_umap_total <- DimPlot(monocytes,reduction = "umap", group.by = "subclusters", label = T,pt.size = 0.1,raster=FALSE,cols = mycolors)    
ggsave(plot=p1_2_umap_total, filename="UMAP_Monocytes_annotated.pdf",height = 8,width = 10)

p3_2_DotPlot <- DotPlot(
  monocytes,
  features = unique(top3$gene),
  group.by = "subclusters"
) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(plot=p3_2_DotPlot, filename="DotPlot_specific_markers_annotated.pdf",height = 5,width = 10)

p4_2_Heatmap <- DoHeatmap(
  monocytes,
  features = top3$gene,
  group.by = "subclusters",
  size = 3
) + theme(axis.text.y = element_text(size = 6))
ggsave(plot=p4_2_Heatmap, filename="Heatmap_specific_markers_annotated.pdf",height = 5,width = 10)
save(monocytes, file="Monocytes_annotated.Rdata")

#堆叠直方图展示细胞比例
library(ggplot2)
library(dplyr)

meta_data <- monocytes@meta.data
prop_data <- meta_data %>%
  group_by(sampleType, subclusters) %>%
  summarise(count = n()) %>%
  group_by(sampleType) %>%
  mutate(percentage = count / sum(count) * 100) %>%
  ungroup()
write_xlsx(prop_data, path = "monocyte_subcluster_proportions.xlsx")

# 为每个亚群指定颜色
subcluster_colors <- c(
  "Classical_C0" = "#F29F80",  
  "Classical_C1" = "#E64A35",  
  "Non-classical_C2" = "#91D0C1",  
  "Classical_C3" = "#01A187",  
  "Non-classical_C4" = "#6BD66B",  
  "Classical_C5" = "#5DB1DC",  
  "Intermediate_C6" = "#4DBBD4", 
  "Classical_C7" = "#8491B6",  
  "Non-classical_C8" = "#446983" 
)

existing_subclusters <- unique(prop_data$subclusters)
subcluster_colors <- subcluster_colors[names(subcluster_colors) %in% existing_subclusters]

ggplot(prop_data, aes(x = sampleType, y = percentage, fill = subclusters)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  
  # 使用自定义颜色
  scale_fill_manual(values = subcluster_colors) +
  
  # 添加百分比标签
  geom_text(aes(label = sprintf("%.1f%%", percentage)),
            position = position_stack(vjust = 0.5),
            size = 3, color = "black") +
  
  # 坐标轴和标题
  labs(x = "Sample Type", 
       y = "Percentage of sub-clusters (%)",
       fill = "Monocyte sub-clusters",
       title = "Composition of Monocyte Sub-clusters by Sample Type") +
  
  # 主题设置 - 添加黑色坐标轴线
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.line = element_line(color = "black", size = 0.5),  # 添加坐标轴线
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),  # 可选：移除次要网格线
    # 确保坐标轴从0开始
    plot.margin = margin(10, 10, 10, 10)  # 调整边距防止标签被截断
  ) +
  # 确保y轴从0开始
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))  # 顶部留5%空白

p5_FeaturePlot <- FeaturePlot(monocytes, features = c("IFITM1", "IFITM2", "IFITM3", "IFIT1", "IFIT3", "IRF7", "ISG15"))
ggsave(plot=p5_FeaturePlot, filename="FeaturePlot_soecific_markers.pdf",height = 6,width = 8)

p6_DotPlot <- DotPlot(
  monocytes,
  features = c("IFITM1", "IFITM2", "IFITM3", "IFIT1", "IFIT3", "IRF7", "ISG15"),
  group.by = "subclusters"
) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(plot=p6_DotPlot, filename="DotPlot_specific_IFN_markers.pdf",height = 5,width = 10)


library(Seurat)
library(patchwork)
# 定义感兴趣的基因列表
genes_of_interest <- c("CD14", "S100A8", "FCER1A", "FCGR3A", 
                       "IFIT3", "IFITM3", "IRF7", "ISG15")
# 创建FeaturePlot列表（使用默认蓝灰色阶）
plot_list <- lapply(genes_of_interest, function(gene) {
  FeaturePlot(monocytes, 
              features = gene,
              cols = c("lightgrey", "blue"),  # Seurat默认蓝灰色阶
              order = TRUE,                   # 高表达细胞在上层
              pt.size = 0.5) +               # 点大小
    ggtitle(gene) +                          # 添加基因名作为标题
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "right")
})
# 使用patchwork组合图形（2行4列）
combined_plot <- wrap_plots(plot_list, nrow = 2, ncol = 4) + 
  plot_annotation(title = "Gene Expression in Monocyte Subclusters",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold")))
# 显示图形
print(combined_plot)

# 保存图形
ggsave("FeaturePlot_IFN_specific_markers.pdf", 
       plot = combined_plot,
       width = 18, height = 8)

library(Seurat)
library(patchwork)
# 定义感兴趣的基因列表
genes_of_interest <- c("CD14", "S100A8", "FCER1A", "FCGR3A", 
                       "IFIT3", "IFITM3", "IRF7", "ISG15")
# 计算所有基因的表达范围
expr_matrix <- FetchData(monocytes, vars = genes_of_interest)
# 计算所有基因的表达分位数
q05 <- quantile(as.matrix(expr_matrix), probs = 0.05)
q95 <- quantile(as.matrix(expr_matrix), probs = 0.95)
# 使用scale_color_gradient统一色阶
plot_list <- lapply(genes_of_interest, function(gene) {
  p <- FeaturePlot(monocytes, 
                   features = gene,
                   order = TRUE,
                   pt.size = 0.1) +
    ggtitle(gene) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "right")
  
  # 覆盖默认颜色标度
  p + scale_color_gradient(low = "lightgrey", 
                           high = "blue",
                           limits = c(q05, q95))  # 统一范围
})

# 组合图形
wrap_plots(plot_list, nrow = 2, ncol = 4)


# 2025.8.28
# 将已经鉴别好的细胞类型的ID输入进去即可
monocytes_clean$subclusters <- plyr::mapvalues(monocytes_clean$seurat_clusters,
                                               from = c("0","1","2","3","4"),
                                               to=c("Ly6c2_high_C0",
                                                    "Ly6c2_high_C1",
                                                    "Ly6c2_low_C2",
                                                    "Ly6c2_low_C3",
                                                    "Monocyte-derived macropahges"
                                               ))

mycolors <-c('#F29F80','#E64A35','#91D0C1','#01A187','#6BD66B','#5DB1DC','#4DBBD4' ,
             '#8491B6','#446983','#7F2268','#7F5F48','#AF9E85','#4F4FFF','#CE3D33',
             '#739B57','#EFE685','#BB6239','#800202','#D8D8CD','#3C5588'
)
# 出几张关键性的figure
p1_2_umap_total <- DimPlot(monocytes_clean,reduction = "umap_harmony", group.by = "subclusters", label = T,pt.size = 0.1,raster=FALSE,cols = mycolors)    
ggsave(plot=p1_2_umap_total, filename="UMAP_Monocytes_annotated.pdf",height = 8,width = 10)

p3_2_DotPlot <- DotPlot(
  monocytes_clean,
  features = unique(top3$gene),
  group.by = "subclusters"
) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(plot=p3_2_DotPlot, filename="DotPlot_monocyte_markers_annotated.pdf",height = 5,width = 10)

p4_2_Heatmap <- DoHeatmap(
  monocytes_clean,
  features = top3$gene,
  group.by = "subclusters",
  size = 3
) + theme(axis.text.y = element_text(size = 6))
ggsave(plot=p4_2_Heatmap, filename="Heatmap_specific_markers_annotated.pdf",height = 5,width = 10)
save(monocytes_clean, file="Monocytes_clean_annotated.Rdata")

#堆叠直方图展示细胞比例
library(ggplot2)
library(dplyr)

meta_data <- monocytes_clean@meta.data
prop_data <- meta_data %>%
  group_by(sample_num, subclusters) %>%
  summarise(count = n()) %>%
  group_by(sample_num) %>%
  mutate(percentage = count / sum(count) * 100) %>%
  ungroup()
write_xlsx(prop_data, path = "monocyte_subcluster_proportions.xlsx")

# 为每个亚群指定颜色
subcluster_colors <- c(
  "Ly6c2_high_C0" = "#F29F80",  
  "Ly6c2_high_C1" = "#E64A35",  
  "Ly6c2_low_C2" = "#91D0C1",  
  "Ly6c2_low_C3" = "#01A187",  
  "Monocyte-derived macropahges" = "#6BD66B"
)
# 筛选实际存在的亚群颜色
existing_subclusters <- unique(prop_data$subclusters)
subcluster_colors <- subcluster_colors[names(subcluster_colors) %in% existing_subclusters]
# 指定sample_num的顺序（根据您的实际情况调整）
unique_samples <- unique(prop_data$sample_num)
print(unique_samples)
sample_order <- c("Blood_PD_12m (16651)", "Blood_WT_12m (20384)", "Blood_PD_4m (15105)", "Blood_WT_4m (19151)") # 替换为您的实际样本名称
prop_data$sample_num <- factor(prop_data$sample_num, levels = sample_order)

ggplot(prop_data, aes(x = sample_num, y = percentage, fill = subclusters)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  
  # 使用自定义颜色
  scale_fill_manual(values = subcluster_colors) +
  
  # 添加百分比标签
  geom_text(aes(label = sprintf("%.1f%%", percentage)),
            position = position_stack(vjust = 0.5),
            size = 3, color = "black") +
  
  # 坐标轴和标题
  labs(x = "Sample Type", 
       y = "Percentage of sub-clusters (%)",
       fill = "Monocyte sub-clusters",
       title = "Composition of Monocyte Sub-clusters by Sample Type") +
  
  # 主题设置 - 添加黑色坐标轴线
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.line = element_line(color = "black", size = 0.5),  # 添加坐标轴线
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),  # 可选：移除次要网格线
    # 确保坐标轴从0开始
    plot.margin = margin(10, 10, 10, 10)  # 调整边距防止标签被截断
  ) +
  # 确保y轴从0开始
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))  # 顶部留5%空白


prop_data <- meta_data %>%
  group_by(sample_num, subclusters) %>%
  summarise(count = n()) %>%
  group_by(subclusters) %>%
  mutate(percentage = count / sum(count) * 100) %>%
  ungroup()
write_xlsx(prop_data, path = "monocyte_subcluster_proportions_by_sample.xlsx")

# 为每个亚群指定颜色
subcluster_colors <- c(
  "Ly6c2_high_C0" = "#F29F80",  
  "Ly6c2_high_C1" = "#E64A35",  
  "Ly6c2_low_C2" = "#91D0C1",  
  "Ly6c2_low_C3" = "#01A187",  
  "Monocyte-derived macropahges" = "#6BD66B"
)
# 筛选实际存在的亚群颜色
existing_subclusters <- unique(prop_data$subclusters)
subcluster_colors <- subcluster_colors[names(subcluster_colors) %in% existing_subclusters]

ggplot(prop_data, aes(x = subclusters, y = percentage, fill = sample_num)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  
  # 添加百分比标签
  geom_text(aes(label = sprintf("%.1f%%", percentage)),
            position = position_stack(vjust = 0.5),
            size = 3, color = "black") +
  
  # 坐标轴和标题
  labs(x = "Subclusters", 
       y = "Percentage of sample (%)",
       fill = "Sample type",
       title = "Composition of sample type") +
  
  # 主题设置 - 添加黑色坐标轴线
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.line = element_line(color = "black", size = 0.5),  # 添加坐标轴线
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),  # 可选：移除次要网格线
    # 确保坐标轴从0开始
    plot.margin = margin(10, 10, 10, 10)  # 调整边距防止标签被截断
  ) +
  # 确保y轴从0开始
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))  # 顶部留5%空白


p5_FeaturePlot <- FeaturePlot(monocytes_clean, features = c("Ifit1", "Ifit2", "Ifit3", "Ifitm3", "Irf7", "Irgm1", "Isg15"), reduction = "umap_harmony")
ggsave(plot=p5_FeaturePlot, filename="FeaturePlot_specific_IFN_markers.pdf",height = 6,width = 8)

p6_DotPlot <- DotPlot(
  monocytes_clean,
  features = c("Ifit1", "Ifit2", "Ifit3", "Ifitm3", "Irf7", "Irgm1", "Isg15"),
  group.by = "subclusters"
) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(plot=p6_DotPlot, filename="DotPlot_specific_IFN_markers.pdf",height = 5,width = 10)


library(ggplot2)
library(Seurat)
library(patchwork)

# 选择要可视化的marker基因
markers <- c("Ly6c2", "Ccr2", "Cx3cr1", "Cd74", "Cd209a")

# 提取表达矩阵和metadata
expr_matrix <- GetAssayData(monocytes_clean, assay = "RNA", slot = "data")
metadata <- monocytes_clean@meta.data

# 创建绘图数据
plot_data <- data.frame()
for (marker in markers) {
  if (marker %in% rownames(expr_matrix)) {
    temp_data <- data.frame(
      expression = as.numeric(expr_matrix[marker, ]),
      subcluster = metadata$subclusters,
      gene = marker
    )
    plot_data <- rbind(plot_data, temp_data)
  } else {
    warning(paste("Gene", marker, "not found in the expression matrix"))
  }
}

# 确保亚群顺序（如果需要可以调整顺序）
plot_data$subcluster <- factor(plot_data$subcluster)
plot_data$gene <- factor(plot_data$gene, levels = markers)

# 绘制合并小提琴图
ggplot(plot_data, aes(x = subcluster, y = expression, fill = subcluster)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.7) +
  geom_boxplot(width = 0.1, fill = "white", alpha = 0.7, outlier.size = 0.5) +
  facet_grid(rows = vars(gene), scales = "free_y") +
  
  # 设置颜色（使用您之前定义的颜色）
  scale_fill_manual(values = subcluster_colors) +
  
  # 坐标轴和标题
  labs(x = "Monocyte Subclusters",
       y = "Expression Level",
       title = "Marker Gene Expression across Monocyte Subclusters") +
  
  # 主题设置
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14, color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10, color = "black"),  # 亚群字体改为黑色
    axis.text.y = element_text(size = 8, color = "black"),  # 表达水平数值改为黑色
    axis.title = element_text(color = "black"),  # 坐标轴标题改为黑色
    strip.text = element_text(face = "bold", size = 10, color = "black"),  # 基因名称改为黑色
    legend.position = "none",
    panel.spacing = unit(0.5, "lines"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    # 确保所有文本都是黑色
    text = element_text(color = "black"),  # 全局文本颜色
    line = element_line(color = "black")   # 线条颜色
  )



# 2025.8.28  单核亚群功能注释
# 找出所有亚群相对于其余亚群的差异基因
all_markers <- FindAllMarkers(
  monocytes_clean,
  only.pos = TRUE,      # 只保留在目标亚群中高表达的基因
  min.pct = 0.25,       # 在至少25%的细胞中表达
  logfc.threshold = 0.5, # 最小log2 fold change为0.5
  test.use = "wilcox"   # 使用Wilcoxon秩和检验
)
# 筛选显著差异基因 (调整后p<0.05, logFC>1)
significant_markers <- all_markers %>%
  filter(p_val_adj < 0.05 & avg_log2FC > 1)
# 保存结果
write.csv(significant_markers, "monocyte_subcluster_markers_for GO.csv", row.names = FALSE)

# 提取Ly6c2_high_C0亚群的标记基因
Ly6c2_high_C0_markers <- significant_markers %>%
  filter(cluster == "0") %>%
  arrange(desc(avg_log2FC))
# 提取Ly6c2_high_C1亚群的标记基因
Ly6c2_high_C1_markers <- significant_markers %>%
  filter(cluster == "1") %>%
  arrange(desc(avg_log2FC))

C0_genes <- Ly6c2_high_C0_markers$gene
C1_genes <- Ly6c2_high_C1_markers$gene

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot) 
# 确保已安装并加载小鼠的注释数据库

library(org.Mm.eg.db)
# 转换基因ID（Symbol转EntrezID）
C0_entrez <- bitr(C0_genes, 
                  fromType = "SYMBOL", 
                  toType = "ENTREZID", 
                  OrgDb = org.Mm.eg.db)

C1_entrez <- bitr(C1_genes, 
                  fromType = "SYMBOL", 
                  toType = "ENTREZID", 
                  OrgDb = org.Mm.eg.db)
# C0亚群GO分析
go_C0 <- enrichGO(
  gene = C0_entrez$ENTREZID,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "BP",  # 生物学过程，可改为"MF"(分子功能)或"CC"(细胞组分)
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE  # 结果中显示基因符号
)

# C1亚群GO分析
go_C1 <- enrichGO(
  gene = C1_entrez$ENTREZID,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)
# 创建结果目录
if(!dir.exists("GO_results")) dir.create("GO_results")
# 保存C0结果
write.csv(as.data.frame(go_C0), 
          "GO_results/C0_GO_enrichment.csv", 
          row.names = FALSE)
# 保存C1结果
write.csv(as.data.frame(go_C1), 
          "GO_results/C1_GO_enrichment.csv", 
          row.names = FALSE)

# 关联网络图可视化
# 计算GO terms相似性矩阵
go_C0_sim <- pairwise_termsim(go_C0)
go_C1_sim <- pairwise_termsim(go_C1)

# C0网络图
p_C0 <- emapplot(go_C0_sim, 
                 showCategory = 10, #showCategory控制显示的GO terms数量
                 color = "p.adjust",
                 layout = "fr") +
  ggtitle("C0 GO Network") +
  theme(plot.title = element_text(hjust = 0.5, face="bold"))

# C1网络图
p_C1 <- emapplot(go_C1_sim, 
                 showCategory = 10,
                 color = "p.adjust",
                 layout = "fr") +
  ggtitle("C1 GO Network") +
  theme(plot.title = element_text(hjust = 0.5, face="bold"))

# 保存网络图
ggsave("GO_results/C0_GO_network.pdf", 
       p_C0, width=12, height=6)
ggsave("GO_results/C1_GO_network.pdf", 
       p_C1, width=12, height=6)


#GO通路-基因网络图
# C0通路-基因网络
cnetplot(go_C0, 
         showCategory = 5,
         foldChange = Ly6c2_high_C0_markers$avg_log2FC,
         circular = FALSE)

# Non-classical_C4通路-基因网络
cnetplot(go_C1, 
         showCategory = 5,
         foldChange = Ly6c2_high_C1_markers$avg_log2FC,
         circular = FALSE)


library(Seurat)
library(patchwork)
# 定义感兴趣的基因列表
genes_of_interest <- c("Ifit1", "Ifit2", "Ifit3", "Ifitm3", 
                       "Irf7", "Irgm1", "Isg15")
# 创建FeaturePlot列表（使用默认蓝灰色阶）
plot_list <- lapply(genes_of_interest, function(gene) {
  FeaturePlot(monocytes_clean, 
              features = gene,
              cols = c("lightgrey", "blue"),  # Seurat默认蓝灰色阶
              order = TRUE,                   # 高表达细胞在上层
              pt.size = 0.5,
              reduction = "umap_harmony") +         
    ggtitle(gene) +                          # 添加基因名作为标题
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "right")
})
# 使用patchwork组合图形（2行4列）
combined_plot <- wrap_plots(plot_list, nrow = 2, ncol = 4) + 
  plot_annotation(title = "Gene Expression in Monocyte Subclusters",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold")))
# 显示图形
print(combined_plot)

# 保存图形
ggsave("FeaturePlot_IFN_specific_markers.pdf", 
       plot = combined_plot,
       width = 18, height = 8)


# 2025.8.29 
library(Seurat)
library(biomaRt)
library(clusterProfiler)
library(ggplot2)
library(pheatmap)
library(ggvenn)
library(dplyr)

# 提取小鼠实验组（Blood_PD_12m）中Ly6c2_high_C1亚群的细胞
mouse_cells <- subset(monocytes_clean, 
                      subset = (subclusters == "Ly6c2_high_C1" & sample_num == "Blood_PD_12m (16651)"))
mouse_expr <- GetAssayData(mouse_cells, slot = "data")  # 使用log归一化数据

# 提取人患者组（PD-Late）中Classical_C1和Non-classical_C4亚群的细胞
human_classical_cells <- subset(monocytes, 
                                subset = (subclusters == "Classical_C1" & sampleType == "PD-Late"))
human_classical_expr <- GetAssayData(human_classical_cells, slot = "data")



human_nonclassical_cells <- subset(monocytes, 
                                   subset = (subclusters == "Non-classical_C4" & sampleType == "PD-Late"))
human_nonclassical_expr <- GetAssayData(human_nonclassical_cells, slot = "data")

library(biomaRt)
# 创建小鼠和人基因的映射
# 注意：可能需要根据最新数据库调整mart的选择
human_mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl", host = "https://dec2021.archive.ensembl.org/")
mouse_mart <- useMart("ensembl", dataset = "mmusculus_gene_ensembl", host = "https://dec2021.archive.ensembl.org/")

# 获取同源基因映射
mouse_to_human <- getLDS(
  attributes = c("mgi_symbol"),
  filters = "mgi_symbol",
  values = rownames(mouse_expr),
  mart = mouse_mart,
  attributesL = c("hgnc_symbol", "chromosome_name", "start_position"),
  martL = human_mart,
  uniqueRows = TRUE
)
# 重命名列
colnames(mouse_to_human) <- c("mouse_gene", "human_gene")
# 将小鼠表达矩阵的基因转换为对应的人同源基因
mouse_expr_mapped <- mouse_expr[mouse_to_human$mouse_gene, ]
rownames(mouse_expr_mapped) <- mouse_to_human$human_gene

# 获取共同基因
common_classical_genes <- intersect(rownames(mouse_expr_mapped), rownames(human_classical_expr))
common_nonclassical_genes <- intersect(rownames(mouse_expr_mapped), rownames(human_nonclassical_expr))

# 提取共同基因的表达矩阵
mouse_classical_common <- mouse_expr_mapped[common_classical_genes, ]
mouse_nonclassical_common <- mouse_expr_mapped[common_nonclassical_genes, ]
human_classical_common <- human_classical_expr[common_classical_genes, ]
human_nonclassical_common <- human_nonclassical_expr[common_nonclassical_genes, ]

# 合并表达矩阵（列为细胞，行为基因）
combined_classical_expr <- cbind(mouse_classical_common, human_classical_common)
combined_nonclassical_expr <- cbind(mouse_nonclassical_common, human_nonclassical_common)

# 小鼠亚群平均表达
mouse_classical_avg <- rowMeans(mouse_classical_common)
mouse_nonclassical_avg <- rowMeans(mouse_nonclassical_common)

# 人两个亚群平均表达
human_avg_classical <- rowMeans(human_classical_common)
human_avg_nonclassical <- rowMeans(human_nonclassical_common)

# 计算相关系数
cor_classical <- cor(mouse_classical_avg, human_avg_classical, method = "spearman")
cor_nonclassical <- cor(mouse_nonclassical_avg, human_avg_nonclassical, method = "spearman")

print(paste("Correlation with Classical_C1:", cor_classical))
print(paste("Correlation with Non-classical_C4:", cor_nonclassical))

# 计算与Classical_C1相关性的p值
cor_test_classical <- cor.test(mouse_classical_avg, human_avg_classical, 
                               method = "spearman", 
                               exact = FALSE)  # exact = FALSE用于大样本

# 计算与Non-classical_C4相关性的p值
cor_test_nonclassical <- cor.test(mouse_nonclassical_avg, human_avg_nonclassical, 
                                  method = "spearman", 
                                  exact = FALSE)

# 输出结果
cat("=== STATISTICAL SIGNIFICANCE ===\n")
cat("Classical_C1 correlation:\n")
cat("  Rho =", round(cor_test_classical$estimate, 4), "\n")
cat("  p-value =", format.pval(cor_test_classical$p.value, digits = 3), "\n\n")

cat("Non-classical_C4 correlation:\n")
cat("  Rho =", round(cor_test_nonclassical$estimate, 4), "\n")
cat("  p-value =", format.pval(cor_test_nonclassical$p.value, digits = 3), "\n")


# 创建数据框
plot_data <- data.frame(
  Mouse_Expression = mouse_classical_avg,
  Human_Expression = human_avg_classical
)

# 创建适合发表的图形
plot_classical <- ggplot(plot_data, aes(x = Mouse_Expression, y = Human_Expression)) +
  geom_point(alpha = 0.7, color = "steelblue", size = 2) +
  geom_smooth(method = "lm", color = "red", se = TRUE, fill = "pink", alpha = 0.2) +
  labs(x = "Mouse Ly6c2_high_C1 (Average Expression)",
       y = "Human Classical_C1 (Average Expression)",
       title = "Cross-Species Correlation of Monocyte Subsets") +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10)
  ) +
  # 添加统计信息
  annotate("text", 
           x = quantile(plot_data$Mouse_Expression, 0.05, na.rm = TRUE),
           y = quantile(plot_data$Human_Expression, 0.95, na.rm = TRUE),
           label = paste("Spearman's ρ =", round(cor_classical, 3), 
                         "\nP =", format.pval(cor_test_classical$p.value, digits = 3),
                         "\nGenes =", length(mouse_classical_avg)),
           hjust = 0, vjust = 1, size = 4.5, color = "darkred", fontface = "bold",
           lineheight = 0.85)

print(plot_classical)

# 保存高质量图片
ggsave("correlation_plot_between C1 and c1(2).pdf", plot_classical, 
       width = 8, height = 6, device = cairo_pdf)
ggsave("correlation_plot_between C1 and c1(2).tiff", plot_classical, 
       width = 8, height = 6, dpi = 600, compression = "lzw")


# 创建数据框
plot_data <- data.frame(
  Mouse_Expression = mouse_nonclassical_avg,
  Human_Expression = human_avg_nonclassical
)

# 创建适合发表的图形
plot_classical <- ggplot(plot_data, aes(x = Mouse_Expression, y = Human_Expression)) +
  geom_point(alpha = 0.7, color = "steelblue", size = 2) +
  geom_smooth(method = "lm", color = "red", se = TRUE, fill = "pink", alpha = 0.2) +
  labs(x = "Mouse Ly6c2_high_C1 (Average Expression)",
       y = "Human Non-classical_C4 (Average Expression)",
       title = "Cross-Species Correlation of Monocyte Subsets") +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10)
  ) +
  # 添加统计信息
  annotate("text", 
           x = quantile(plot_data$Mouse_Expression, 0.05, na.rm = TRUE),
           y = quantile(plot_data$Human_Expression, 0.95, na.rm = TRUE),
           label = paste("Spearman's ρ =", round(cor_nonclassical, 3), 
                         "\nP =", format.pval(cor_test_nonclassical$p.value, digits = 3),
                         "\nGenes =", length(mouse_nonclassical_avg)),
           hjust = 0, vjust = 1, size = 4.5, color = "darkred", fontface = "bold",
           lineheight = 0.85)

print(plot_classical)

# 保存高质量图片
ggsave("correlation_plot_between C4 and c1(2).pdf", plot_classical, 
       width = 8, height = 6, device = cairo_pdf)
ggsave("correlation_plot_between C4 and c1(2).tiff", plot_classical, 
       width = 8, height = 6, dpi = 600, compression = "lzw")



# 2025.10.09 A53T microglia subsets
Brain_cellanno <- readRDS("data/processed/normalized.rds")

library(Seurat)
library(data.table)
library(writexl)
library(dplyr)
library(ggplot2)
library(clustree)
library(cowplot)
library(SingleCellExperiment)

table(Brain_cellanno$cell_type_20_0.8)
Microglia <- subset(Brain_cellanno, subset = cell_type_20_0.8 == "Microglia")

# 重新标准化和聚类
Microglia <- NormalizeData(Microglia)
Microglia <- FindVariableFeatures(Microglia)
Microglia <- ScaleData(Microglia)
Microglia <- RunPCA(Microglia, npcs = 15)
# dims取JackStraw显著PCs和Elbow拐点的较小值(12)
Microglia <- JackStraw(Microglia, num.replicate = 100,dims = 15)
Microglia <- ScoreJackStraw(Microglia, dims = 1:15)
JackStrawPlot(Microglia, dims = 1:15) +
  geom_hline(yintercept = 0.05, linetype = 2, color = "red")
ElbowPlot(Microglia, ndims = 30)  # 视觉判断拐点位置

# PCA后有需要可运行Harmony去批???
# 根据JackStraw选定dims(12)用于后面的FindNeighbors函数和RunUMAP
Microglia <- FindNeighbors(Microglia, dims = 1:12)

# 测试不同resolution分群效果，结合亚群marker表达分布，选定resolution
for (res in c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6)) {
  Microglia=FindClusters(Microglia, #graph.name = "CCA_snn", 
                         resolution = res, algorithm = 1)
}

p1_dim=plot_grid(ncol = 3, DimPlot(Microglia, label = TRUE, reduction = "umap", group.by = "integrated_snn_res.0.1") + 
                   ggtitle("louvain_0.1"), DimPlot(Microglia, label = TRUE, reduction = "umap", group.by = "integrated_snn_res.0.2") + 
                   ggtitle("louvain_0.2"), DimPlot(Microglia, label = TRUE, reduction = "umap", group.by = "integrated_snn_res.0.3") + 
                   ggtitle("louvain_0.3"), DimPlot(Microglia, label = TRUE, reduction = "umap", group.by = "integrated_snn_res.0.4") + 
                   ggtitle("louvain_0.4"), DimPlot(Microglia, label = TRUE, reduction = "umap", group.by = "integrated_snn_res.0.5") + 
                   ggtitle("louvain_0.5"), DimPlot(Microglia, label = TRUE, reduction = "umap", group.by = "integrated_snn_res.0.6") + 
                   ggtitle("louvain_0.6"))
ggsave(plot=p1_dim, filename="Dimplot_diff_resolution_high.pdf",height = 10,width = 20)

# 可视化关键标记基因
p2_FeaturePlot <- FeaturePlot(Microglia, features = c("Csf1r", "Cx3cr1", "P2ry12", "Tmem119"))
ggsave(plot=p2_FeaturePlot, filename="FeaturePlot.pdf",height = 6,width = 8)

p3_tree=clustree(Microglia@meta.data, prefix = "integrated_snn_res.")
ggsave(plot=p3_tree, filename="Tree_diff_resolution.pdf",height = 10,width = 8)

# 选定resolution为0.4
Microglia <- FindClusters(Microglia, resolution = 0.4)
Microglia <- RunUMAP(Microglia, dims = 1:12)

p1_umap_total <- DimPlot(Microglia,reduction = "umap", label = T,pt.size = 0.1,raster=FALSE)    
ggsave(plot=p1_umap_total, filename="UMAP_Microglia.pdf",height = 8,width = 10)

p2_umap_sampleType <- DimPlot(Microglia,reduction = "umap",group.by = "stim", 
                              label = F,pt.size = 0.1,raster=FALSE) 
ggsave(plot=p2_umap_sampleType, filename="UMAP_Microglia_sampleType.pdf",height = 8,width = 10)
save(Microglia, file="Microglia.Rdata")

# 运行FindAllMarkers函数
markers <- FindAllMarkers(
  Microglia,
  only.pos = TRUE,      # 只保留在各亚群中高表达的基因
  min.pct = 0.25,       # 基因至少在25%的亚群细胞中表达
  logfc.threshold = 0.25, # 最小log2 fold change为0.25
  test.use = "wilcox"   # 使用Wilcoxon秩和检验
)

# 添加更严格的筛选条件
significant_markers <- markers %>%
  filter(
    p_val_adj < 0.05,    # 调整后的p值小于0.05
    avg_log2FC > 0.5,    # 平均log2 fold change大于0.5
    pct.1 > 0.5          # 在目标亚群中表达比例>50%
  ) %>%
  group_by(cluster) %>%  # 按亚群分组
  top_n(n = 20, wt = avg_log2FC)  # 每个亚群取log2FC最高的20个基因

library(writexl)
# 将两个数据框保存到同一个Excel文件的不同工作表
write_xlsx(
  list(
    "All_Markers" = markers,
    "Significant_Markers" = significant_markers
  ),
  path = "Microglia_subset_markers.xlsx"
)

top3 <- significant_markers %>%
  group_by(cluster) %>%
  top_n(n = 3, wt = avg_log2FC)

p3_DotPlot <- DotPlot(
  Microglia,
  features = unique(top3$gene),
  group.by = "seurat_clusters"
) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(plot=p3_DotPlot, filename="DotPlot_specific_markers.pdf",height = 5,width = 10)

p4_Heatmap <- DoHeatmap(
  Microglia,
  features = top3$gene,
  group.by = "seurat_clusters",
  size = 3
) + theme(axis.text.y = element_text(size = 6))
ggsave(plot=p4_Heatmap, filename="Heatmap_specific_markers.pdf",height = 5,width = 10)



# 2025.10.10 Annotation of microglia subsets
library(Seurat)
library(ggplot2)
library(dplyr)
library(clusterProfiler)
library(org.Mm.eg.db)  # 如果是小鼠数据
# 如果是人类数据使用：library(org.Hs.eg.db)
library(enrichplot)
library(DOSE)

setwd("C:/Users/sy/Desktop/A53T annotated/Brain/Microglia subsets/")
output_dir <- "Microglia_GO_Analysis"
if (!dir.exists(output_dir)) {
  dir.create(output_dir)
}

# 1. 寻找每个亚群的差异表达基因
all_markers <- list()

for (cluster in 0:7) {
  cat("正在分析cluster", cluster, "...\n")
  
  # 找出该cluster相对于其他所有cluster的差异基因
  cluster_markers <- FindMarkers(
    Microglia,
    ident.1 = cluster,  # 目标cluster
    ident.2 = NULL,     # 与所有其他cluster比较
    min.pct = 0.25,      # 在至少25%的细胞中表达
    logfc.threshold = 0.25,  # logFC阈值
    test.use = "wilcox" # 使用Wilcoxon秩和检验
  )
  
  # 添加基因名列
  cluster_markers$gene <- rownames(cluster_markers)
  
  # 筛选显著差异基因 (可根据需要调整阈值)
  significant_markers <- cluster_markers %>%
    filter(p_val_adj < 0.05 & abs(avg_log2FC) > 0.5)
  
  all_markers[[as.character(cluster)]] <- significant_markers
  
  # 保存差异基因结果
  write.csv(significant_markers, 
            file = paste0(output_dir, "/cluster_", cluster, "_markers.csv"),
            row.names = FALSE)
}

# 2. 对每个亚群进行GO富集分析
go_results <- list()

for (cluster in 0:7) {
  cat("正在进行cluster", cluster, "的GO富集分析...\n")
  
  cluster_markers <- all_markers[[as.character(cluster)]]
  
  if (nrow(cluster_markers) > 0) {
    # 获取显著上调的基因 (log2FC > 0)
    up_genes <- cluster_markers %>%
      filter(avg_log2FC > 0) %>%
      pull(gene)
    
    if (length(up_genes) > 5) {  # 至少需要5个基因进行富集分析
      # GO生物过程(BP)富集分析
      go_bp <- enrichGO(
        gene = up_genes,
        OrgDb = org.Mm.eg.db,  # 小鼠数据库，如果是人类改为org.Hs.eg.db
        keyType = "SYMBOL",     # 基因符号
        ont = "BP",             # 生物过程
        pAdjustMethod = "BH",   # p值校正方法
        pvalueCutoff = 0.05,    # p值阈值
        qvalueCutoff = 0.2,     # q值阈值
        readable = TRUE
      )
      
      # GO分子功能(MF)富集分析
      go_mf <- enrichGO(
        gene = up_genes,
        OrgDb = org.Mm.eg.db,
        keyType = "SYMBOL",
        ont = "MF",             # 分子功能
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.2,
        readable = TRUE
      )
      
      # 保存GO结果
      go_results[[paste0("cluster_", cluster, "_BP")]] <- go_bp
      go_results[[paste0("cluster_", cluster, "_MF")]] <- go_mf
      
      # 输出显著的GO term
      if (nrow(go_bp) > 0) {
        write.csv(go_bp@result, 
                  file = paste0(output_dir, "/cluster_", cluster, "_GO_BP.csv"),
                  row.names = FALSE)
      }
      
      if (nrow(go_mf) > 0) {
        write.csv(go_mf@result, 
                  file = paste0(output_dir, "/cluster_", cluster, "_GO_MF.csv"),
                  row.names = FALSE)
      }


# 3. 可视化 - 绘制GO富集分析图
      if (nrow(go_bp) > 0) {
        # 点图
        p1 <- dotplot(go_bp, showCategory=15, title=paste("Cluster", cluster, "GO Biological Process"))
        ggsave(paste0(output_dir, "/cluster_", cluster, "_GO_BP_dotplot.pdf"), 
               p1, width=10, height=8)
        
        # 网络图 (显示前10个term)
        if (nrow(go_bp) >= 5) {
          p2 <- enrichplot::cnetplot(go_bp, categorySize="pvalue", 
                                     showCategory = 10,
                                     colorEdge = TRUE,
                                     cex_label_category = 0.8)
          ggsave(paste0(output_dir, "/cluster_", cluster, "_GO_BP_network.pdf"), 
                 p2, width=12, height=10)
        }
      }
      
      if (nrow(go_mf) > 0) {
        p3 <- dotplot(go_mf, showCategory=15, title=paste("Cluster", cluster, "GO Molecular Function"))
        ggsave(paste0(output_dir, "/cluster_", cluster, "_GO_MF_dotplot.pdf"), 
               p3, width=10, height=8)
      }
    }
  }
}      

# 将已经鉴别好的细胞类型的ID输入进去即可
Microglia$subclusters <- plyr::mapvalues(Microglia$seurat_clusters,
                                         from = c("0","1","2","3","4","5","6","7"),
                                         to=c("C0:Foxf2_high",
                                              "C1:Hsp90aa1_high",
                                              "C2:Fitm1_high",
                                              "C3:Fosb_high",
                                              "C4:Ifit3_high",
                                              "C5:Tnf_high",
                                              "C6:Lrmda_high",
                                              "C7:Enpp2_high"))

mycolors <-c('#D8D8CD','#EFE685','#BB6239','#7F5F48','#CE3D33','#AF9E85','#4F4FFF','#739B57',
             '#800202','#3C5588','#7F2268',
             '#F29F80','#E64A35','#91D0C1','#01A187','#6BD66B','#5DB1DC','#4DBBD4' ,
             '#8491B6','#446983')
# 出几张关键性的figure
p1_2_umap_total <- DimPlot(Microglia,reduction = "umap", group.by = "subclusters", label = T,pt.size = 0.1,raster=FALSE,cols = mycolors)    
ggsave(plot=p1_2_umap_total, filename="UMAP_Microglia_annotated.pdf",height = 8,width = 10)

save(Microglia, file="Microglia_annotated.Rdata")

# 堆叠直方图展示细胞比例
library(ggplot2)
library(dplyr)
library(openxlsx)  # 用于write.xlsx函数

meta_data <- Microglia@meta.data

# 指定stim的顺序
desired_stim_order <- c("Brain_WT_4m", "Brain_PD_4m", "Brain_WT_12m", "Brain_PD_12m")

# 将stim转换为因子并指定顺序
meta_data$stim <- factor(meta_data$stim, levels = desired_stim_order)

prop_data <- meta_data %>%
  group_by(stim, subclusters) %>%
  summarise(count = n()) %>%
  group_by(stim) %>%
  mutate(percentage = count / sum(count) * 100) %>%
  ungroup()
write.xlsx(prop_data, file = "Microglia_subcluster_proportions.xlsx")

# 为每个亚群指定颜色
subcluster_colors <- c(
  "C0:Foxf2_high" = "#D8D8CD",  
  "C1:Hsp90aa1_high" = "#EFE685",  
  "C2:Fitm1_high" = "#BB6239",  
  "C3:Fosb_high" = "#7F5F48",  
  "C4:Ifit3_high" = "#CE3D33",  
  "C5:Tnf_high" = "#AF9E85",  
  "C6:Lrmda_high" = "#4F4FFF", 
  "C7:Enpp2_high" = "#739B57"
)

existing_subclusters <- unique(prop_data$subclusters)
subcluster_colors <- subcluster_colors[names(subcluster_colors) %in% existing_subclusters]

# 创建堆叠柱状图
p <- ggplot(prop_data, aes(x = stim, y = percentage, fill = subclusters)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  
  # 使用自定义颜色
  scale_fill_manual(values = subcluster_colors) +
  
  # 添加百分比标签
  geom_text(aes(label = sprintf("%.1f%%", percentage)),
            position = position_stack(vjust = 0.5),
            size = 3, color = "black") +
  
  # 坐标轴和标题
  labs(x = "Sample Type", 
       y = "Percentage of subclusters (%)",
       fill = "Microglia subclusters",
       title = "Composition of Microglia Subclusters by Sample Type") +
  
  # 主题设置
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.line = element_line(color = "black", size = 0.5),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))

# 显示图形
print(p)
# 保存图形
ggsave("Microglia_subcluster_composition.pdf", p, width = 8, height = 6)



# 2025.10.12 
library(ggplot2)
library(Seurat)
library(patchwork)

# 选择要可视化的marker基因
markers <- c("Csf1r", "Foxf2", "Hsp90aa1", "Fitm1", "Fosb", "Ifit3", "Tnf", "Lrmda", "Enpp2")

# 提取表达矩阵和metadata
expr_matrix <- GetAssayData(Microglia, assay = "RNA", slot = "data")
metadata <- Microglia@meta.data

# 创建绘图数据
plot_data <- data.frame()
for (marker in markers) {
  if (marker %in% rownames(expr_matrix)) {
    temp_data <- data.frame(
      expression = as.numeric(expr_matrix[marker, ]),
      subcluster = metadata$subclusters,
      gene = marker
    )
    plot_data <- rbind(plot_data, temp_data)
  } else {
    warning(paste("Gene", marker, "not found in the expression matrix"))
  }
}

# 确保亚群顺序（如果需要可以调整顺序）
plot_data$subcluster <- factor(plot_data$subcluster)
plot_data$gene <- factor(plot_data$gene, levels = markers)
subcluster_colors <- c(
  "C0:Foxf2_high" = "#D8D8CD",  
  "C1:Hsp90aa1_high" = "#EFE685",  
  "C2:Fitm1_high" = "#BB6239",  
  "C3:Fosb_high" = "#7F5F48",  
  "C4:Ifit3_high" = "#CE3D33",  
  "C5:Tnf_high" = "#AF9E85",  
  "C6:Lrmda_high" = "#4F4FFF", 
  "C7:Enpp2_high" = "#739B57"
)

# 绘制合并小提琴图
ggplot(plot_data, aes(x = subcluster, y = expression, fill = subcluster)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.7) +
  geom_boxplot(width = 0.1, fill = "white", alpha = 0.7, outlier.size = 0.5) +
  facet_grid(rows = vars(gene), scales = "free_y") +
  
  # 设置颜色（使用您之前定义的颜色）
  scale_fill_manual(values = subcluster_colors) +
  
  # 坐标轴和标题
  labs(x = "Monocyte Subclusters",
       y = "Expression Level",
       title = "Marker Gene Expression across Monocyte Subclusters") +
  
  # 主题设置
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14, color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10, color = "black"),  # 亚群字体改为黑色
    axis.text.y = element_text(size = 8, color = "black"),  # 表达水平数值改为黑色
    axis.title = element_text(color = "black"),  # 坐标轴标题改为黑色
    strip.text = element_text(face = "bold", size = 10, color = "black"),  # 基因名称改为黑色
    legend.position = "none",
    panel.spacing = unit(0.5, "lines"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    # 确保所有文本都是黑色
    text = element_text(color = "black"),  # 全局文本颜色
    line = element_line(color = "black")   # 线条颜色
  )

p6_DotPlot <- DotPlot(
  Microglia,
  features = c("Foxf2", "Hsp90aa1", "Fitm1", "Fosb", "Ifit3", "Tnf", "Lrmda", "Enpp2"),
  group.by = "subclusters"
) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(plot=p6_DotPlot, filename="DotPlot_subcluster_specific.pdf",height = 6,width = 10)


# 2025.10.13 DGEs
# 组间差异表达分析
library(Seurat)
library(dplyr)
library(openxlsx)

# 设置输出目录
output_dir <- "Microglia_DE_Analysis"
if (!dir.exists(output_dir)) {
  dir.create(output_dir)
}

# 提取metadata确认分组
meta_data <- Microglia@meta.data
print("所有stim分组：")
print(table(meta_data$stim))

# 设置细胞标识为亚群
Idents(Microglia) <- Microglia$subclusters

# 获取所有亚群
subclusters <- unique(Microglia$subclusters)
print("所有亚群：")
print(subclusters)

# 创建存储结果的列表
all_de_results <- list()

# 对每个亚群进行差异表达分析
for (cluster in subclusters) {
  cat("正在分析亚群:", cluster, "\n")
  
  # 提取该亚群的细胞
  cluster_cells <- WhichCells(Microglia, idents = cluster)
  
  # 创建该亚群的子集
  cluster_subset <- subset(Microglia, cells = cluster_cells)
  
  # 设置该子集的标识为stim
  Idents(cluster_subset) <- cluster_subset$stim

# 1. 4个月比较：Brain_PD_4m vs Brain_WT_4m
if (all(c("Brain_PD_4m", "Brain_WT_4m") %in% unique(cluster_subset$stim))) {
    cat("  进行4个月比较: Brain_PD_4m vs Brain_WT_4m\n")
    
    de_4m <- FindMarkers(
      cluster_subset,
      ident.1 = "Brain_PD_4m",
      ident.2 = "Brain_WT_4m",
      min.pct = 0.25,
      logfc.threshold = 0.25,
      test.use = "wilcox"
    )
    
    if (nrow(de_4m) > 0) {
      de_4m$gene <- rownames(de_4m)
      de_4m$cluster <- cluster
      de_4m$comparison <- "PD_4m_vs_WT_4m"
      de_4m$direction <- ifelse(de_4m$avg_log2FC > 0, "up", "down")
      
      all_de_results[[paste0(cluster, "_4m")]] <- de_4m
    }
  }

# 2. 12个月比较：Brain_PD_12m vs Brain_WT_12m
if (all(c("Brain_PD_12m", "Brain_WT_12m") %in% unique(cluster_subset$stim))) {
    cat("  进行12个月比较: Brain_PD_12m vs Brain_WT_12m\n")
    
    de_12m <- FindMarkers(
      cluster_subset,
      ident.1 = "Brain_PD_12m",
      ident.2 = "Brain_WT_12m",
      min.pct = 0.25,
      logfc.threshold = 0.25,
      test.use = "wilcox"
    )
    
    if (nrow(de_12m) > 0) {
      de_12m$gene <- rownames(de_12m)
      de_12m$cluster <- cluster
      de_12m$comparison <- "PD_12m_vs_WT_12m"
      de_12m$direction <- ifelse(de_12m$avg_log2FC > 0, "up", "down")
      
      all_de_results[[paste0(cluster, "_12m")]] <- de_12m
    }
  }
}

# 合并所有结果并保存
if (length(all_de_results) > 0) {
  # 合并所有数据框
  combined_de <- do.call(rbind, all_de_results)
  
  # 保存完整的结果
  write.xlsx(combined_de, 
             file = paste0(output_dir, "/All_DE_Results.xlsx"),
             overwrite = TRUE)


  # 按比较分组保存
  comparisons <- unique(combined_de$comparison)
  for (comp in comparisons) {
    comp_data <- combined_de %>% filter(comparison == comp)
    write.xlsx(comp_data,
               file = paste0(output_dir, "/DE_", comp, ".xlsx"),
               overwrite = TRUE)
  }
  
  # 按亚群保存
  for (cluster in subclusters) {
    cluster_data <- combined_de %>% filter(cluster == cluster)
    if (nrow(cluster_data) > 0) {
      write.xlsx(cluster_data,
                 file = paste0(output_dir, "/DE_", gsub(":", "_", cluster), ".xlsx"),
                 overwrite = TRUE)
    }
  }
  
# 生成统计摘要
  summary_stats <- combined_de %>%
    group_by(cluster, comparison, direction) %>%
    summarise(
      n_genes = n(),
      n_sig = sum(p_val_adj < 0.05),
      n_sig_up = sum(p_val_adj < 0.05 & avg_log2FC > 0),
      n_sig_down = sum(p_val_adj < 0.05 & avg_log2FC < 0)
    ) %>%
    ungroup()
  
  write.xlsx(summary_stats,
             file = paste0(output_dir, "/DE_Summary_Statistics.xlsx"),
             overwrite = TRUE)
  
# 打印统计摘要
  print("差异表达基因统计摘要：")
  print(summary_stats)
  
} else {
  print("没有找到显著的差异表达基因")
}

# 差异基因结果可视化
library(ggplot2)
library(patchwork)

# 绘制每个亚群的差异基因数量
if (exists("summary_stats")) {
  p1 <- ggplot(summary_stats, aes(x = cluster, y = n_sig, fill = comparison)) +
    geom_bar(stat = "identity", position = "dodge") +
    labs(title = "Significant DEGs",
         x = "Subcluster", y = "Number of all DEGs") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  p2 <- ggplot(summary_stats, aes(x = cluster, y = n_sig_up, fill = comparison)) +
    geom_bar(stat = "identity", position = "dodge") +
    labs(title = "Upregulated DEGs",
         x = "Subcluster", y = "Number of upregulated DEGs") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  p3 <- ggplot(summary_stats, aes(x = cluster, y = n_sig_down, fill = comparison)) +
    geom_bar(stat = "identity", position = "dodge") +
    labs(title = "Downregulaed DEGs",
         x = "Subcluster", y = "Number of downregulaed DEGs") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
# 保存图形
ggsave(paste0(output_dir, "/DE_Gene_Counts.pdf"), 
         p1 / p2 / p3, width = 12, height = 15)
}



# 火山图可视化
library(ggplot2)
library(dplyr)
library(ggrepel)
library(patchwork)

# 设置输出目录
volcano_dir <- "Volcano_Plots"
if (!dir.exists(volcano_dir)) {
  dir.create(volcano_dir)
}

# 读取之前保存的差异表达分析结果
de_file <- "Microglia_DE_Analysis/All_DE_Results.xlsx"
if (file.exists(de_file)) {
  combined_de <- read.xlsx(de_file)
} else {
  stop("未找到差异表达分析结果文件，请先运行差异表达分析")
}

# 定义显著性的阈值
pval_threshold <- 0.05
logfc_threshold <- 1

# 为每个亚群和每个比较创建火山图
create_volcano_plot <- function(de_data, cluster_name, comparison_name) {
  
  # 准备数据
  plot_data <- de_data %>%
    mutate(
      significance = case_when(
        p_val_adj < pval_threshold & avg_log2FC >= logfc_threshold ~ "Upregulated",
        p_val_adj < pval_threshold & avg_log2FC <= -logfc_threshold ~ "Downregulated",
        TRUE ~ "Not significant"
      ),
      # 为标注准备标签：只有显著且|logFC| >= 1的基因才标注
      label = ifelse(p_val_adj < pval_threshold & abs(avg_log2FC) >= logfc_threshold, gene, "")
    )
  
  # 统计信息
  n_up <- sum(plot_data$significance == "Upregulated")
  n_down <- sum(plot_data$significance == "Downregulated")
  
  # 创建火山图
  p <- ggplot(plot_data, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
    geom_point(aes(color = significance), alpha = 0.7, size = 1.5) +
    
    # 添加阈值线
    geom_vline(xintercept = c(-logfc_threshold, logfc_threshold), 
               linetype = "dashed", color = "grey50", alpha = 0.8) +
    geom_hline(yintercept = -log10(pval_threshold), 
               linetype = "dashed", color = "grey50", alpha = 0.8) +
    
    # 颜色设置
    scale_color_manual(
      values = c(
        "Upregulated" = "#E31A1C",
        "Downregulated" = "#1F78B4", 
        "Not significant" = "grey70"
      )
    ) +
    
    # 基因标注 - 只标注avg_log2FC绝对值大于等于1的基因
    geom_text_repel(
      data = subset(plot_data, abs(avg_log2FC) >= 1 & p_val_adj < pval_threshold),
      aes(label = gene),
      size = 3,
      max.overlaps = 20,  # 控制重叠标签的数量
      box.padding = 0.5,
      point.padding = 0.2,
      segment.color = "grey50",
      segment.size = 0.2,
      min.segment.length = 0.2,
      force = 2
    ) +
    
    # 标题和标签
    labs(
      title = paste0(cluster_name, " - ", comparison_name),
      subtitle = paste0("Up: ", n_up, " | Down: ", n_down),
      x = expression("Log"[2]*" Fold Change"),
      y = expression("-Log"[10]*" Adjusted P-value"),
      color = "Significance"
    ) +
    
    # 主题设置
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      legend.position = "bottom",
      panel.grid.major = element_line(color = "grey90", size = 0.2),
      panel.grid.minor = element_blank(),
      axis.line = element_line(color = "black"),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5)
    ) +
    
    # 坐标轴范围
    xlim(
      max(abs(plot_data$avg_log2FC)) * c(-1.1, 1.1)
    )
  
  return(p)
}

# 获取所有唯一的亚群和比较组合
clusters <- unique(combined_de$cluster)
comparisons <- unique(combined_de$comparison)

# 为每个组合创建火山图
for (cluster in clusters) {
  for (comp in comparisons) {
    
    # 筛选该亚群和比较的数据
    cluster_comp_data <- combined_de %>%
      filter(cluster == !!cluster & comparison == !!comp)
    
    if (nrow(cluster_comp_data) > 0) {
      cat("正在创建火山图:", cluster, "-", comp, "\n")
      
      # 创建火山图
      volcano_plot <- create_volcano_plot(cluster_comp_data, cluster, comp)
      
      # 保存单个火山图
      file_name <- paste0(volcano_dir, "/Volcano_", 
                          gsub("[:/]", "_", cluster), "_", 
                          gsub("_vs_", "_", comp), ".pdf")
      
      ggsave(file_name, volcano_plot, width = 10, height = 8, dpi = 300)
    }
  }
}

# 创建组合图：每个比较的所有亚群火山图组合
for (comp in comparisons) {
  comp_plots <- list()
  
  for (cluster in clusters) {
    cluster_comp_data <- combined_de %>%
      filter(cluster == !!cluster & comparison == !!comp)
    
    if (nrow(cluster_comp_data) > 0) {
      p <- create_volcano_plot(cluster_comp_data, cluster, comp) +
        theme(legend.position = "none")  # 移除单个图的图例
      
      comp_plots[[cluster]] <- p
    }
  }
  
  # 如果有图，创建组合图
  if (length(comp_plots) > 0) {
    # 计算合适的布局
    n_plots <- length(comp_plots)
    n_col <- ifelse(n_plots <= 4, 2, 3)
    n_row <- ceiling(n_plots / n_col)
    
    # 组合所有图
    combined_plot <- wrap_plots(comp_plots, ncol = n_col) +
      plot_annotation(
        title = paste("Microglia Subclusters -", comp),
        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))
      )
    
    # 保存组合图
    ggsave(
      paste0(volcano_dir, "/Combined_Volcano_", gsub("_vs_", "_", comp), ".pdf"),
      combined_plot,
      width = n_col * 6,
      height = n_row * 5,
      dpi = 300
    )
  }
}

# 创建Top差异基因的汇总火山图（所有亚群和比较）
if (nrow(combined_de) > 0) {
  # 提取每个比较中最显著的基因用于汇总展示
  top_genes_summary <- combined_de %>%
    filter(p_val_adj < pval_threshold & abs(avg_log2FC) >= logfc_threshold) %>%
    group_by(comparison) %>%
    slice_max(order_by = abs(avg_log2FC), n = 10) %>%
    ungroup()
  
  # 创建汇总火山图
  summary_volcano <- ggplot(combined_de, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
    geom_point(aes(color = cluster), alpha = 0.6, size = 1) +
    geom_text_repel(
      data = top_genes_summary,
      aes(label = gene),
      size = 3,
      max.overlaps = 15,
      box.padding = 0.5
    ) +
    facet_wrap(~ comparison, scales = "free") +
    labs(
      title = "Summary of Differential Expression Across All Subclusters",
      x = expression("Log"[2]*" Fold Change"),
      y = expression("-Log"[10]*" Adjusted P-value"),
      color = "Subcluster"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      strip.background = element_rect(fill = "grey90", color = "black")
    )
  
  ggsave(
    paste0(volcano_dir, "/Summary_Volcano_All_Comparisons.pdf"),
    summary_volcano,
    width = 14,
    height = 10,
    dpi = 300
  )
}

cat("火山图可视化完成！所有图形保存在", volcano_dir, "目录中\n")

# 生成火山图统计报告
volcano_stats <- combined_de %>%
  filter(p_val_adj < pval_threshold) %>%
  group_by(cluster, comparison) %>%
  summarise(
    total_sig = n(),
    up_sig = sum(avg_log2FC > 0),
    down_sig = sum(avg_log2FC < 0),
    up_sig_fc05 = sum(avg_log2FC >= logfc_threshold),
    down_sig_fc05 = sum(avg_log2FC <= -logfc_threshold)
  ) %>%
  ungroup()

write.xlsx(volcano_stats, 
           file = paste0(volcano_dir, "/Volcano_Plot_Statistics.xlsx"),
           overwrite = TRUE)

print("火山图统计信息：")
print(volcano_stats)


# GO富集分析 - Biological Process
library(clusterProfiler)
library(org.Mm.eg.db)  # 小鼠数据库，如果是人类改为org.Hs.eg.db
library(enrichplot)
library(ggplot2)
library(dplyr)
library(openxlsx)
library(patchwork)

# 设置输出目录
go_dir <- "GO_BP_Analysis"
if (!dir.exists(go_dir)) {
  dir.create(go_dir)
}

# 读取差异表达分析结果
de_file <- "Microglia_DE_Analysis/All_DE_Results.xlsx"
if (file.exists(de_file)) {
  combined_de <- read.xlsx(de_file)
} else {
  stop("未找到差异表达分析结果文件")
}

# 定义显著性阈值
pval_threshold <- 0.05
logfc_threshold <- 0.5

# 筛选显著差异表达基因
significant_de <- combined_de %>%
  filter(p_val_adj < pval_threshold & abs(avg_log2FC) >= logfc_threshold)

# 存储GO结果的列表
go_results <- list()

# 对每个亚群和每个比较分别进行GO富集分析
clusters <- unique(significant_de$cluster)
comparisons <- unique(significant_de$comparison)

for (cluster in clusters) {
  for (comp in comparisons) {
    
    # 获取该亚群和比较的显著上调基因
    up_genes <- significant_de %>%
      filter(cluster == !!cluster & comparison == !!comp & avg_log2FC > 0) %>%
      pull(gene) %>%
      unique()
    
    # 获取该亚群和比较的显著下调基因
    down_genes <- significant_de %>%
      filter(cluster == !!cluster & comparison == !!comp & avg_log2FC < 0) %>%
      pull(gene) %>%
      unique()
    
    # 只对基因数量足够的情况进行分析
    if (length(up_genes) >= 5) {
      cat("正在进行GO分析:", cluster, "-", comp, "- 上调基因\n")
      
      # GO生物过程富集分析 - 上调基因
      go_up <- enrichGO(
        gene = up_genes,
        OrgDb = org.Mm.eg.db,
        keyType = "SYMBOL",
        ont = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.2,
        readable = TRUE,
        minGSSize = 10,
        maxGSSize = 500
      )
      
      if (nrow(go_up) > 0) {
        go_up@result$cluster <- cluster
        go_up@result$comparison <- comp
        go_up@result$direction <- "Upregulated"
        go_results[[paste0(cluster, "_", comp, "_up")]] <- go_up
      }
    }
    
    if (length(down_genes) >= 5) {
      cat("正在进行GO分析:", cluster, "-", comp, "- 下调基因\n")
      
      # GO生物过程富集分析 - 下调基因
      go_down <- enrichGO(
        gene = down_genes,
        OrgDb = org.Mm.eg.db,
        keyType = "SYMBOL",
        ont = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.2,
        readable = TRUE,
        minGSSize = 10,
        maxGSSize = 500
      )
      
      if (nrow(go_down) > 0) {
        go_down@result$cluster <- cluster
        go_down@result$comparison <- comp
        go_down@result$direction <- "Downregulated"
        go_results[[paste0(cluster, "_", comp, "_down")]] <- go_down
      }
    }
  }
}

# 保存所有GO结果
if (length(go_results) > 0) {
  # 合并所有GO结果
  all_go_results <- do.call(rbind, lapply(go_results, function(x) x@result))
  
  # 保存完整的GO结果
  write.xlsx(all_go_results, 
             file = paste0(go_dir, "/All_GO_BP_Results.xlsx"),
             overwrite = TRUE)
  
  # 按亚群保存GO结果
  for (cluster in clusters) {
    cluster_go <- all_go_results %>% filter(cluster == !!cluster)
    if (nrow(cluster_go) > 0) {
      write.xlsx(cluster_go,
                 file = paste0(go_dir, "/GO_BP_", gsub("[:/]", "_", cluster), ".xlsx"),
                 overwrite = TRUE)
    }
  }
  
  # 按比较保存GO结果
  for (comp in comparisons) {
    comp_go <- all_go_results %>% filter(comparison == !!comp)
    if (nrow(comp_go) > 0) {
      write.xlsx(comp_go,
                 file = paste0(go_dir, "/GO_BP_", comp, ".xlsx"),
                 overwrite = TRUE)
    }
  }
  
  # 可视化函数 - 每个亚群前10个通路
  create_go_dotplot <- function(go_data, cluster_name, comp_name, direction, top_n = 10) {
    
    # 筛选数据
    plot_data <- go_data %>%
      filter(cluster == cluster_name & comparison == comp_name & direction == !!direction) %>%
      arrange(p.adjust) %>%
      head(top_n)
    
    if (nrow(plot_data) == 0) {
      return(NULL)
    }
    
    # 简化GO Term名称（如果太长）
    plot_data$Description_short <- sapply(plot_data$Description, function(x) {
      if (nchar(x) > 50) {
        paste0(substr(x, 1, 50), "...")
      } else {
        x
      }
    })
    
    # 创建点图
    p <- ggplot(plot_data, aes(x = GeneRatio, y = reorder(Description_short, GeneRatio))) +
      geom_point(aes(size = Count, color = p.adjust)) +
      scale_color_gradient(low = "red", high = "blue", 
                           limits = c(0, 0.05), 
                           name = "Adj. P-value") +
      scale_size_continuous(name = "Gene Count", range = c(3, 8)) +
      labs(
        title = paste0(cluster_name, " - ", comp_name, " - ", direction),
        x = "Gene Ratio",
        y = "GO Biological Process"
      ) +
      theme_minimal(base_size = 12) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.text.y = element_text(size = 10),
        panel.grid.major = element_line(color = "grey90"),
        panel.grid.minor = element_blank()
      )
    
    return(p)
  }
  
  # 为每个亚群和比较创建可视化
  for (cluster in clusters) {
    for (comp in comparisons) {
      
      plots_list <- list()
      
      # 上调基因的GO可视化
      up_plot <- create_go_dotplot(all_go_results, cluster, comp, "Upregulated")
      if (!is.null(up_plot)) {
        plots_list[["up"]] <- up_plot
        # 保存单独的图
        ggsave(
          paste0(go_dir, "/GO_BP_", gsub("[:/]", "_", cluster), "_", comp, "_up.pdf"),
          up_plot,
          width = 12,
          height = max(6, nrow(up_plot$data) * 0.4),
          dpi = 300
        )
      }
      
      # 下调基因的GO可视化
      down_plot <- create_go_dotplot(all_go_results, cluster, comp, "Downregulated")
      if (!is.null(down_plot)) {
        plots_list[["down"]] <- down_plot
        # 保存单独的图
        ggsave(
          paste0(go_dir, "/GO_BP_", gsub("[:/]", "_", cluster), "_", comp, "_down.pdf"),
          down_plot,
          width = 12,
          height = max(6, nrow(down_plot$data) * 0.4),
          dpi = 300
        )
      }
      
      # 如果上下调都有，创建组合图
      if (length(plots_list) == 2) {
        combined_plot <- plots_list[["up"]] / plots_list[["down"]] +
          plot_annotation(title = paste("GO BP -", cluster, "-", comp))
        
        ggsave(
          paste0(go_dir, "/GO_BP_", gsub("[:/]", "_", cluster), "_", comp, "_combined.pdf"),
          combined_plot,
          width = 14,
          height = 12,
          dpi = 300
        )
      }
    }
  }
  
  # 创建汇总图 - 每个亚群前5个通路
  create_summary_plot <- function(go_data, comp_name, direction, top_n = 5) {
    
    summary_data <- go_data %>%
      filter(comparison == comp_name & direction == !!direction) %>%
      group_by(cluster) %>%
      arrange(p.adjust) %>%
      slice_head(n = top_n) %>%
      ungroup()
    
    if (nrow(summary_data) == 0) {
      return(NULL)
    }
    
    # 简化描述
    summary_data$Description_short <- sapply(summary_data$Description, function(x) {
      if (nchar(x) > 40) {
        paste0(substr(x, 1, 40), "...")
      } else {
        x
      }
    })
    
    p <- ggplot(summary_data, aes(x = cluster, y = reorder(Description_short, p.adjust))) +
      geom_point(aes(size = Count, color = p.adjust)) +
      scale_color_gradient(low = "red", high = "blue", name = "Adj. P-value") +
      scale_size_continuous(name = "Gene Count", range = c(2, 6)) +
      labs(
        title = paste("GO BP Summary -", comp_name, "-", direction),
        x = "Subcluster",
        y = "GO Biological Process"
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 9)
      )
    
    return(p)
  }
  
  # 为每个比较创建汇总图
  for (comp in comparisons) {
    up_summary <- create_summary_plot(all_go_results, comp, "Upregulated")
    down_summary <- create_summary_plot(all_go_results, comp, "Downregulated")
    
    if (!is.null(up_summary) & !is.null(down_summary)) {
      summary_combined <- up_summary / down_summary +
        plot_annotation(title = paste("GO BP Summary -", comp))
      
      ggsave(
        paste0(go_dir, "/GO_BP_Summary_", comp, ".pdf"),
        summary_combined,
        width = 16,
        height = 14,
        dpi = 300
      )
    }
  }
  
  # 生成GO分析统计报告
  go_stats <- all_go_results %>%
    group_by(cluster, comparison, direction) %>%
    summarise(
      n_terms = n(),
      min_pvalue = min(p.adjust),
      max_count = max(Count)
    ) %>%
    ungroup()
  
  write.xlsx(go_stats,
             file = paste0(go_dir, "/GO_BP_Statistics.xlsx"),
             overwrite = TRUE)
  
  print("GO富集分析统计信息：")
  print(go_stats)
  
} else {
  print("没有找到显著的GO富集结果")
}

cat("GO生物过程富集分析完成！结果保存在", go_dir, "目录中\n")

# 可选：简化GO term名称的函数（用于处理长名称）
simplify_go_terms <- function(go_result, cutoff = 0.7) {
  # 使用clusterProfiler的simplify函数简化GO terms
  simplified <- clusterProfiler::simplify(
    go_result,
    cutoff = cutoff,
    by = "p.adjust",
    select_fun = min
  )
  return(simplified)
}



# 2025.10.13 绘制PD_12m_vs_WT_12m上调基因前3通路的弦图
library(ggplot2)
library(dplyr)
library(ggalluvial)
library(patchwork)
library(openxlsx)

# 设置输出目录
chord_dir <- "GO_Chord_Diagram"
if (!dir.exists(chord_dir)) {
  dir.create(chord_dir)
}

# 读取GO富集分析结果
go_file <- "GO_BP_Analysis/All_GO_BP_Results.xlsx"
if (file.exists(go_file)) {
  all_go_results <- read.xlsx(go_file)
} else {
  stop("未找到GO富集分析结果文件")
}

# 筛选PD_12m_vs_WT_12m比较的上调基因GO结果
target_data <- all_go_results %>%
  filter(comparison == "PD_12m_vs_WT_12m" & 
           direction == "Upregulated" &
           p.adjust < 0.05) %>%
  group_by(cluster) %>%
  arrange(p.adjust) %>%
  slice_head(n = 3) %>%  # 每个亚群取前3个通路
  ungroup()

# 检查数据
if (nrow(target_data) == 0) {
  stop("没有找到PD_12m_vs_WT_12m上调基因的显著GO结果")
}

print(paste("找到", nrow(target_data), "个GO通路"))
print("各亚群通路数量：")
print(table(target_data$cluster))

# 准备弦图数据
# 方法1：使用ggalluvial绘制冲积图
prepare_alluvial_data <- function(go_data) {
  # 选择关键列
  plot_data <- go_data %>%
    select(cluster, Description, Count, p.adjust, GeneRatio) %>%
    mutate(
      # 计算基因比例
      GeneRatio_num = sapply(strsplit(GeneRatio, "/"), function(x) as.numeric(x[1])/as.numeric(x[2])),
      # 简化通路名称
      Description_short = sapply(Description, function(x) {
        if (nchar(x) > 40) {
          paste0(substr(x, 1, 40), "...")
        } else {
          x
        }
      })
    ) %>%
    arrange(cluster, p.adjust)
  
  return(plot_data)
}

alluvial_data <- prepare_alluvial_data(target_data)


# 方法2：创建点图展示相同信息（作为替代方案）
p_dot <- ggplot(alluvial_data, 
                aes(x = cluster, y = reorder(Description_short, p.adjust))) +
  geom_point(aes(size = Count, color = -log10(p.adjust))) +
  scale_size_continuous(range = c(3, 8), name = "Gene Count") +
  scale_color_gradient(low = "blue", high = "red", 
                       name = "-Log10(Adj. P-value)") +
  labs(title = "Top 3 Upregulated GO BP Pathways - PD_12m vs WT_12m",
       x = "Microglia Subclusters",
       y = "GO Biological Process") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 9),
    panel.grid.major = element_line(color = "grey90")
  )

# 保存点图
ggsave(paste0(chord_dir, "/GO_Dot_PD_12m_vs_WT_12m_Up.pdf"),
       p_dot, width = 12, height = 10, dpi = 300)

# 方法3：创建气泡图
p_bubble <- ggplot(alluvial_data, 
                   aes(x = cluster, y = reorder(Description_short, p.adjust))) +
  geom_point(aes(size = Count, color = -log10(p.adjust))) +
  scale_size_continuous(range = c(2, 10), 
                        breaks = c(min(alluvial_data$Count), 
                                   mean(range(alluvial_data$Count)), 
                                   max(alluvial_data$Count)),
                        name = "Gene Count") +
  scale_color_gradientn(colors = c("blue", "green", "red"),
                        name = "-Log10(Adj. P-value)") +
  labs(title = "Top 3 Upregulated GO Pathways in PD_12m vs WT_12m",
       subtitle = "Bubble size represents gene count, color represents significance",
       x = "Microglia Subclusters",
       y = "GO Biological Process") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 9),
    panel.grid.major = element_line(color = "grey90"),
    legend.position = "right"
  )

# 保存气泡图
ggsave(paste0(chord_dir, "/GO_Bubble_PD_12m_vs_WT_12m_Up.pdf"),
       p_bubble, width = 14, height = 12, dpi = 300)

# 方法4：创建条形图展示通路分布
p_bar <- alluvial_data %>%
  group_by(Description_short) %>%
  summarise(total_count = sum(Count),
            avg_pvalue = mean(-log10(p.adjust)),
            n_clusters = n_distinct(cluster)) %>%
  arrange(desc(total_count)) %>%
  head(20) %>%  # 取前20个最丰富的通路
  ggplot(aes(x = reorder(Description_short, total_count), y = total_count)) +
  geom_bar(aes(fill = avg_pvalue), stat = "identity") +
  scale_fill_gradient(low = "lightblue", high = "darkred", 
                      name = "Avg -Log10(P-value)") +
  coord_flip() +
  labs(title = "Most Enriched GO Pathways Across All Subclusters",
       subtitle = "PD_12m vs WT_12m Upregulated Genes",
       x = "GO Biological Process",
       y = "Total Gene Count") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

# 保存条形图
ggsave(paste0(chord_dir, "/GO_Bar_PD_12m_vs_WT_12m_Up.pdf"),
       p_bar, width = 12, height = 10, dpi = 300)


# 保存用于绘图的数据
write.xlsx(alluvial_data,
           file = paste0(chord_dir, "/Chord_Plot_Data_PD_12m_vs_WT_12m.xlsx"),
           overwrite = TRUE)

# 可选：使用circlize包创建传统弦图

# 准备弦图数据
prepare_chord_data <- function(go_data) {
  # 创建亚群-通路的关联矩阵
  clusters <- unique(go_data$cluster)
  pathways <- unique(go_data$Description_short)
  
  # 创建空矩阵
  mat <- matrix(0, nrow = length(clusters), ncol = length(pathways),
                dimnames = list(clusters, pathways))
  
  # 填充矩阵
  for (i in 1:nrow(go_data)) {
    row <- go_data[i, ]
    mat[row$cluster, row$Description_short] <- row$Count
  }
  
  return(mat)
}

chord_matrix <- prepare_chord_data(alluvial_data)

# 创建弦图
pdf(paste0(chord_dir, "/GO_Chord_PD_12m_vs_WT_12m_Up.pdf"), width = 12, height = 12)
circos.par(gap.after = c(rep(2, nrow(chord_matrix)-1), 10, rep(2, ncol(chord_matrix)-1), 10))

# 设置颜色
grid.col <- setNames(
  c(rainbow(length(unique(alluvial_data$cluster))),
    rep("grey70", length(unique(alluvial_data$Description_short)))),
  c(unique(alluvial_data$cluster), unique(alluvial_data$Description_short))
)

chordDiagram(chord_matrix, grid.col = grid.col, transparency = 0.5,
             annotationTrack = c("name", "grid"),
             preAllocateTracks = list(track.height = 0.1))

# 添加标题
title("GO BP Pathways - PD_12m vs WT_12m Upregulated Genes")

circos.clear()
dev.off()



# 绘制PD_4m_vs_WT_4m上调基因前3通路的弦图
library(ggplot2)
library(dplyr)
library(ggalluvial)
library(patchwork)
library(openxlsx)

# 设置输出目录
chord_dir <- "GO_Chord_Diagram"
if (!dir.exists(chord_dir)) {
  dir.create(chord_dir)
}

# 读取GO富集分析结果
go_file <- "GO_BP_Analysis/All_GO_BP_Results.xlsx"
if (file.exists(go_file)) {
  all_go_results <- read.xlsx(go_file)
} else {
  stop("未找到GO富集分析结果文件")
}

# 筛选PD_4m_vs_WT_4m比较的上调基因GO结果
target_data <- all_go_results %>%
  filter(comparison == "PD_4m_vs_WT_4m" & 
           direction == "Upregulated" &
           p.adjust < 0.05) %>%
  group_by(cluster) %>%
  arrange(p.adjust) %>%
  slice_head(n = 3) %>%  # 每个亚群取前3个通路
  ungroup()

# 检查数据
if (nrow(target_data) == 0) {
  stop("没有找到PD_4m_vs_WT_4m上调基因的显著GO结果")
}

print(paste("找到", nrow(target_data), "个GO通路"))
print("各亚群通路数量：")
print(table(target_data$cluster))

# 准备弦图数据
# 方法1：使用ggalluvial绘制冲积图
prepare_alluvial_data <- function(go_data) {
  # 选择关键列
  plot_data <- go_data %>%
    select(cluster, Description, Count, p.adjust, GeneRatio) %>%
    mutate(
      # 计算基因比例
      GeneRatio_num = sapply(strsplit(GeneRatio, "/"), function(x) as.numeric(x[1])/as.numeric(x[2])),
      # 简化通路名称
      Description_short = sapply(Description, function(x) {
        if (nchar(x) > 40) {
          paste0(substr(x, 1, 40), "...")
        } else {
          x
        }
      })
    ) %>%
    arrange(cluster, p.adjust)
  
  return(plot_data)
}

alluvial_data <- prepare_alluvial_data(target_data)


# 方法2：创建点图展示相同信息（作为替代方案）
p_dot <- ggplot(alluvial_data, 
                aes(x = cluster, y = reorder(Description_short, p.adjust))) +
  geom_point(aes(size = Count, color = -log10(p.adjust))) +
  scale_size_continuous(range = c(3, 8), name = "Gene Count") +
  scale_color_gradient(low = "blue", high = "red", 
                       name = "-Log10(Adj. P-value)") +
  labs(title = "Top 3 Upregulated GO BP Pathways - PD_4m vs WT_4m",
       x = "Microglia Subclusters",
       y = "GO Biological Process") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 9),
    panel.grid.major = element_line(color = "grey90")
  )

# 保存点图
ggsave(paste0(chord_dir, "/GO_Dot_PD_4m_vs_WT_4m_Up.pdf"),
       p_dot, width = 12, height = 10, dpi = 300)

# 方法3：创建气泡图
p_bubble <- ggplot(alluvial_data, 
                   aes(x = cluster, y = reorder(Description_short, p.adjust))) +
  geom_point(aes(size = Count, color = -log10(p.adjust))) +
  scale_size_continuous(range = c(2, 10), 
                        breaks = c(min(alluvial_data$Count), 
                                   mean(range(alluvial_data$Count)), 
                                   max(alluvial_data$Count)),
                        name = "Gene Count") +
  scale_color_gradientn(colors = c("blue", "green", "red"),
                        name = "-Log10(Adj. P-value)") +
  labs(title = "Top 3 Upregulated GO Pathways in PD_4m vs WT_4m",
       subtitle = "Bubble size represents gene count, color represents significance",
       x = "Microglia Subclusters",
       y = "GO Biological Process") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 9),
    panel.grid.major = element_line(color = "grey90"),
    legend.position = "right"
  )

# 保存气泡图
ggsave(paste0(chord_dir, "/GO_Bubble_PD_4m_vs_WT_4m_Up.pdf"),
       p_bubble, width = 14, height = 12, dpi = 300)

# 方法4：创建条形图展示通路分布
p_bar <- alluvial_data %>%
  group_by(Description_short) %>%
  summarise(total_count = sum(Count),
            avg_pvalue = mean(-log10(p.adjust)),
            n_clusters = n_distinct(cluster)) %>%
  arrange(desc(total_count)) %>%
  head(20) %>%  # 取前20个最丰富的通路
  ggplot(aes(x = reorder(Description_short, total_count), y = total_count)) +
  geom_bar(aes(fill = avg_pvalue), stat = "identity") +
  scale_fill_gradient(low = "lightblue", high = "darkred", 
                      name = "Avg -Log10(P-value)") +
  coord_flip() +
  labs(title = "Most Enriched GO Pathways Across All Subclusters",
       subtitle = "PD_4m vs WT_4m Upregulated Genes",
       x = "GO Biological Process",
       y = "Total Gene Count") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

# 保存条形图
ggsave(paste0(chord_dir, "/GO_Bar_PD_4m_vs_WT_4m_Up.pdf"),
       p_bar, width = 12, height = 10, dpi = 300)


# 保存用于绘图的数据
write.xlsx(alluvial_data,
           file = paste0(chord_dir, "/Chord_Plot_Data_PD_4m_vs_WT_4m.xlsx"),
           overwrite = TRUE)

# 可选：使用circlize包创建传统弦图

# 准备弦图数据
prepare_chord_data <- function(go_data) {
  # 创建亚群-通路的关联矩阵
  clusters <- unique(go_data$cluster)
  pathways <- unique(go_data$Description_short)
  
  # 创建空矩阵
  mat <- matrix(0, nrow = length(clusters), ncol = length(pathways),
                dimnames = list(clusters, pathways))
  
  # 填充矩阵
  for (i in 1:nrow(go_data)) {
    row <- go_data[i, ]
    mat[row$cluster, row$Description_short] <- row$Count
  }
  
  return(mat)
}

chord_matrix <- prepare_chord_data(alluvial_data)

# 创建弦图
pdf(paste0(chord_dir, "/GO_Chord_PD_4m_vs_WT_4m_Up.pdf"), width = 12, height = 12)
circos.par(gap.after = c(rep(2, nrow(chord_matrix)-1), 10, rep(2, ncol(chord_matrix)-1), 10))

# 设置颜色
grid.col <- setNames(
  c(rainbow(length(unique(alluvial_data$cluster))),
    rep("grey70", length(unique(alluvial_data$Description_short)))),
  c(unique(alluvial_data$cluster), unique(alluvial_data$Description_short))
)

chordDiagram(chord_matrix, grid.col = grid.col, transparency = 0.5,
             annotationTrack = c("name", "grid"),
             preAllocateTracks = list(track.height = 0.1))

# 添加标题
title("GO BP Pathways - PD_4m vs WT_4m Upregulated Genes")

circos.clear()
dev.off()


# KEGG富集分析
library(clusterProfiler)
library(org.Mm.eg.db)  # 小鼠数据库，如果是人类改为org.Hs.eg.db
library(ggplot2)
library(dplyr)
library(openxlsx)
library(patchwork)
library(enrichplot)

# 设置输出目录
kegg_dir <- "KEGG_Analysis"
if (!dir.exists(kegg_dir)) {
  dir.create(kegg_dir)
}

# 读取差异表达分析结果
de_file <- "Microglia_DE_Analysis/All_DE_Results.xlsx"
if (file.exists(de_file)) {
  combined_de <- read.xlsx(de_file)
} else {
  stop("未找到差异表达分析结果文件")
}

# 定义显著性阈值
pval_threshold <- 0.05
logfc_threshold <- 0.5

# 筛选显著差异表达基因
significant_de <- combined_de %>%
  filter(p_val_adj < pval_threshold & abs(avg_log2FC) >= logfc_threshold)

# 存储KEGG结果的列表
kegg_results <- list()

# 对每个亚群和每个比较分别进行KEGG富集分析
clusters <- unique(significant_de$cluster)
comparisons <- unique(significant_de$comparison)

# 基因ID转换函数
convert_gene_symbols <- function(gene_symbols) {
  # 将基因符号转换为Entrez ID
  gene_df <- bitr(gene_symbols, 
                  fromType = "SYMBOL", 
                  toType = "ENTREZID", 
                  OrgDb = org.Mm.eg.db)
  return(gene_df$ENTREZID)
}

for (cluster in clusters) {
  for (comp in comparisons) {
    
    # 获取该亚群和比较的显著上调基因
    up_genes <- significant_de %>%
      filter(cluster == !!cluster & comparison == !!comp & avg_log2FC > 0) %>%
      pull(gene) %>%
      unique()
    
    # 获取该亚群和比较的显著下调基因
    down_genes <- significant_de %>%
      filter(cluster == !!cluster & comparison == !!comp & avg_log2FC < 0) %>%
      pull(gene) %>%
      unique()
    
    # 只对基因数量足够的情况进行分析
    if (length(up_genes) >= 5) {
      cat("正在进行KEGG分析:", cluster, "-", comp, "- 上调基因\n")
      
      tryCatch({
        # 转换基因ID
        up_entrez <- convert_gene_symbols(up_genes)
        
        # KEGG富集分析 - 上调基因
        kegg_up <- enrichKEGG(
          gene = up_entrez,
          organism = "mmu",  # 小鼠，如果是人类改为"hsa"
          keyType = "kegg",
          pvalueCutoff = 0.05,
          pAdjustMethod = "BH",
          qvalueCutoff = 0.2,
          minGSSize = 10,
          maxGSSize = 500
        )
        
        if (!is.null(kegg_up) && nrow(kegg_up) > 0) {
          kegg_up@result$cluster <- cluster
          kegg_up@result$comparison <- comp
          kegg_up@result$direction <- "Upregulated"
          kegg_results[[paste0(cluster, "_", comp, "_up")]] <- kegg_up
        }
      }, error = function(e) {
        cat("KEGG分析出错:", e$message, "\n")
      })
    }
    
    if (length(down_genes) >= 5) {
      cat("正在进行KEGG分析:", cluster, "-", comp, "- 下调基因\n")
      
      tryCatch({
        # 转换基因ID
        down_entrez <- convert_gene_symbols(down_genes)
        
        # KEGG富集分析 - 下调基因
        kegg_down <- enrichKEGG(
          gene = down_entrez,
          organism = "mmu",
          keyType = "kegg",
          pvalueCutoff = 0.05,
          pAdjustMethod = "BH",
          qvalueCutoff = 0.2,
          minGSSize = 10,
          maxGSSize = 500
        )
        
        if (!is.null(kegg_down) && nrow(kegg_down) > 0) {
          kegg_down@result$cluster <- cluster
          kegg_down@result$comparison <- comp
          kegg_down@result$direction <- "Downregulated"
          kegg_results[[paste0(cluster, "_", comp, "_down")]] <- kegg_down
        }
      }, error = function(e) {
        cat("KEGG分析出错:", e$message, "\n")
      })
    }
  }
}

# 保存所有KEGG结果
if (length(kegg_results) > 0) {
  # 合并所有KEGG结果
  all_kegg_results <- do.call(rbind, lapply(kegg_results, function(x) {
    if (!is.null(x) && nrow(x) > 0) {
      return(x@result)
    } else {
      return(NULL)
    }
  }))
  
  # 保存完整的KEGG结果
  write.xlsx(all_kegg_results, 
             file = paste0(kegg_dir, "/All_KEGG_Results.xlsx"),
             overwrite = TRUE)
  
  # 按亚群保存KEGG结果
  for (cluster in clusters) {
    cluster_kegg <- all_kegg_results %>% filter(cluster == !!cluster)
    if (nrow(cluster_kegg) > 0) {
      write.xlsx(cluster_kegg,
                 file = paste0(kegg_dir, "/KEGG_", gsub("[:/]", "_", cluster), ".xlsx"),
                 overwrite = TRUE)
    }
  }
  
  # 按比较保存KEGG结果
  for (comp in comparisons) {
    comp_kegg <- all_kegg_results %>% filter(comparison == !!comp)
    if (nrow(comp_kegg) > 0) {
      write.xlsx(comp_kegg,
                 file = paste0(kegg_dir, "/KEGG_", comp, ".xlsx"),
                 overwrite = TRUE)
    }
  }
  
  # 可视化函数 - 每个亚群前10个KEGG通路
  create_kegg_dotplot <- function(kegg_data, cluster_name, comp_name, direction, top_n = 10) {
    
    # 筛选数据
    plot_data <- kegg_data %>%
      filter(cluster == cluster_name & comparison == comp_name & direction == !!direction) %>%
      arrange(p.adjust) %>%
      head(top_n)
    
    if (nrow(plot_data) == 0) {
      return(NULL)
    }
    
    # 计算GeneRatio数值
    plot_data$GeneRatio_num <- sapply(plot_data$GeneRatio, function(x) {
      parts <- strsplit(x, "/")[[1]]
      as.numeric(parts[1]) / as.numeric(parts[2])
    })
    
    # 简化KEGG通路名称
    plot_data$Description_short <- sapply(plot_data$Description, function(x) {
      if (nchar(x) > 50) {
        paste0(substr(x, 1, 50), "...")
      } else {
        x
      }
    })
    
    # 创建点图
    p <- ggplot(plot_data, aes(x = GeneRatio_num, y = reorder(Description_short, GeneRatio_num))) +
      geom_point(aes(size = Count, color = p.adjust)) +
      scale_color_gradient(low = "red", high = "blue", 
                           limits = c(0, 0.05),
                           name = "Adj. P-value") +
      scale_size_continuous(name = "Gene Count", range = c(3, 8)) +
      labs(
        title = paste0(cluster_name, " - ", comp_name, " - ", direction),
        x = "Gene Ratio",
        y = "KEGG Pathway"
      ) +
      theme_minimal(base_size = 12) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.text.y = element_text(size = 10),
        panel.grid.major = element_line(color = "grey90"),
        panel.grid.minor = element_blank()
      )
    
    return(p)
  }
  
  # 为每个亚群和比较创建可视化
  for (cluster in clusters) {
    for (comp in comparisons) {
      
      plots_list <- list()
      
      # 上调基因的KEGG可视化
      up_plot <- create_kegg_dotplot(all_kegg_results, cluster, comp, "Upregulated")
      if (!is.null(up_plot)) {
        plots_list[["up"]] <- up_plot
        # 保存单独的图
        ggsave(
          paste0(kegg_dir, "/KEGG_", gsub("[:/]", "_", cluster), "_", comp, "_up.pdf"),
          up_plot,
          width = 12,
          height = max(6, 0.4 * length(unique(up_plot$data$Description_short))),
          dpi = 300
        )
      }
      
      # 下调基因的KEGG可视化
      down_plot <- create_kegg_dotplot(all_kegg_results, cluster, comp, "Downregulated")
      if (!is.null(down_plot)) {
        plots_list[["down"]] <- down_plot
        # 保存单独的图
        ggsave(
          paste0(kegg_dir, "/KEGG_", gsub("[:/]", "_", cluster), "_", comp, "_down.pdf"),
          down_plot,
          width = 12,
          height = max(6, 0.4 * length(unique(down_plot$data$Description_short))),
          dpi = 300
        )
      }
      
      # 如果上下调都有，创建组合图
      if (length(plots_list) == 2) {
        combined_plot <- plots_list[["up"]] / plots_list[["down"]] +
          plot_annotation(title = paste("KEGG Pathways -", cluster, "-", comp))
        
        ggsave(
          paste0(kegg_dir, "/KEGG_", gsub("[:/]", "_", cluster), "_", comp, "_combined.pdf"),
          combined_plot,
          width = 14,
          height = 12,
          dpi = 300
        )
      }
    }
  }
  
  # 创建汇总气泡图 - 所有亚群的主要KEGG通路
  create_summary_bubble <- function(kegg_data, comp_name, direction, top_n = 5) {
    
    summary_data <- kegg_data %>%
      filter(comparison == comp_name & direction == !!direction) %>%
      group_by(cluster) %>%
      arrange(p.adjust) %>%
      slice_head(n = top_n) %>%
      ungroup()
    
    if (nrow(summary_data) == 0) {
      return(NULL)
    }
    
    # 计算GeneRatio数值
    summary_data$GeneRatio_num <- sapply(summary_data$GeneRatio, function(x) {
      parts <- strsplit(x, "/")[[1]]
      as.numeric(parts[1]) / as.numeric(parts[2])
    })
    
    # 简化通路名称
    summary_data$Description_short <- sapply(summary_data$Description, function(x) {
      if (nchar(x) > 40) {
        paste0(substr(x, 1, 40), "...")
      } else {
        x
      }
    })
    
    p <- ggplot(summary_data, aes(x = cluster, y = reorder(Description_short, p.adjust))) +
      geom_point(aes(size = Count, color = -log10(p.adjust))) +
      scale_size_continuous(range = c(2, 8), name = "Gene Count") +
      scale_color_gradient(low = "blue", high = "red", name = "-Log10(Adj. P-value)") +
      labs(
        title = paste("KEGG Pathways Summary -", comp_name, "-", direction),
        x = "Subcluster",
        y = "KEGG Pathway"
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 9)
      )
    
    return(p)
  }
  
  # 为每个比较创建汇总图
  for (comp in comparisons) {
    up_summary <- create_summary_bubble(all_kegg_results, comp, "Upregulated")
    down_summary <- create_summary_bubble(all_kegg_results, comp, "Downregulated")
    
    if (!is.null(up_summary) & !is.null(down_summary)) {
      summary_combined <- up_summary / down_summary +
        plot_annotation(title = paste("KEGG Pathways Summary -", comp))
      
      ggsave(
        paste0(kegg_dir, "/KEGG_Summary_", comp, ".pdf"),
        summary_combined,
        width = 16,
        height = 14,
        dpi = 300
      )
    }
  }
  
  # 生成KEGG分析统计报告
  kegg_stats <- all_kegg_results %>%
    group_by(cluster, comparison, direction) %>%
    summarise(
      n_pathways = n(),
      min_pvalue = min(p.adjust),
      max_count = max(Count),
      .groups = 'drop'
    ) %>%
    ungroup()
  
  write.xlsx(kegg_stats,
             file = paste0(kegg_dir, "/KEGG_Statistics.xlsx"),
             overwrite = TRUE)
  
  print("KEGG富集分析统计信息：")
  print(kegg_stats)
  
  # 创建KEGG通路网络图（可选）
  if (nrow(all_kegg_results) > 0) {
    # 选择最显著的KEGG结果进行网络图展示
    top_kegg_for_network <- all_kegg_results %>%
      filter(p.adjust < 0.01) %>%
      group_by(comparison, direction) %>%
      slice_head(n = 5) %>%
      ungroup()
    
    if (nrow(top_kegg_for_network) > 0) {
      for (i in 1:nrow(top_kegg_for_network)) {
        row <- top_kegg_for_network[i, ]
        kegg_id <- row$ID
        
        # 找到对应的KEGG结果对象
        result_key <- paste0(row$cluster, "_", row$comparison, "_", tolower(row$direction))
        if (result_key %in% names(kegg_results)) {
          kegg_obj <- kegg_results[[result_key]]
          if (!is.null(kegg_obj)) {
            # 创建网络图
            net_plot <- cnetplot(kegg_obj, 
                                 categorySize = "pvalue",
                                 showCategory = 5,
                                 colorEdge = TRUE,
                                 cex_label_category = 0.8)
            
            ggsave(
              paste0(kegg_dir, "/KEGG_Network_", row$cluster, "_", 
                     row$comparison, "_", row$direction, ".pdf"),
              net_plot,
              width = 12,
              height = 10,
              dpi = 300
            )
          }
        }
      }
    }
  }
  
} else {
  print("没有找到显著的KEGG富集结果")
}

cat("KEGG通路富集分析完成！结果保存在", kegg_dir, "目录中\n")



# 绘制PD_4m_vs_WT_4m基因前5 KEGG通路的综合可视化
library(ggplot2)
library(dplyr)
library(openxlsx)
library(patchwork)
library(ggrepel)

# 设置输出目录
kegg_viz_dir <- "KEGG_PD_4m_Visualization"
if (!dir.exists(kegg_viz_dir)) {
  dir.create(kegg_viz_dir)
}

# 读取KEGG富集分析结果
kegg_file <- "KEGG_Analysis/All_KEGG_Results.xlsx"
if (file.exists(kegg_file)) {
  all_kegg_results <- read.xlsx(kegg_file)
} else {
  stop("未找到KEGG富集分析结果文件")
}

# 筛选PD_4m_vs_WT_4m比较的上调基因KEGG结果
target_data <- all_kegg_results %>%
  filter(comparison == "PD_4m_vs_WT_4m" & 
           direction == "Upregulated" &
           p.adjust < 0.05) %>%
  group_by(cluster) %>%
  arrange(p.adjust) %>%
  slice_head(n = 5) %>%  # 每个亚群取前5个通路
  ungroup()

# 检查数据
if (nrow(target_data) == 0) {
  stop("没有找到PD_4m_vs_WT_4m上调基因的显著KEGG结果")
}

print(paste("找到", nrow(target_data), "个KEGG通路"))
print("各亚群通路数量：")
print(table(target_data$cluster))

# 数据预处理
plot_data <- target_data %>%
  mutate(
    # 计算基因比例数值
    GeneRatio_num = sapply(strsplit(GeneRatio, "/"), 
                           function(x) as.numeric(x[1])/as.numeric(x[2])),
    # 简化通路名称
    Description_short = sapply(Description, function(x) {
      if (nchar(x) > 50) {
        paste0(substr(x, 1, 50), "...")
      } else {
        x
      }
    }),
    # 计算富集分数
    RichFactor = Count / as.numeric(sapply(strsplit(BgRatio, "/"), 
                                           function(x) x[2]))
  )

# 1. 创建点图 (Dot plot)
p_dot <- ggplot(plot_data, 
                aes(x = cluster, 
                    y = reorder(Description_short, p.adjust))) +
  geom_point(aes(size = Count, color = -log10(p.adjust))) +
  scale_size_continuous(
    name = "Gene Count",
    range = c(3, 8),
    breaks = c(min(plot_data$Count), 
               median(plot_data$Count), 
               max(plot_data$Count))
  ) +
  scale_color_gradientn(
    colors = c("blue", "green", "yellow", "red"),
    name = "-Log10(Adj. P-value)"
  ) +
  labs(
    title = "Top 5 Upregulated KEGG Pathways in PD_4m vs WT_4m",
    subtitle = "Dot size represents gene count, color represents significance",
    x = "Microglia Subclusters",
    y = "KEGG Pathways"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 9),
    panel.grid.major = element_line(color = "grey90"),
    legend.position = "right"
  )

# 保存点图
ggsave(paste0(kegg_viz_dir, "/KEGG_Dot_PD_4m_vs_WT_4m_Up.pdf"),
       p_dot, width = 14, height = 10, dpi = 300)

# 2. 创建气泡图 (Bubble plot)
p_bubble <- ggplot(plot_data, 
                   aes(x = cluster, 
                       y = reorder(Description_short, p.adjust))) +
  geom_point(aes(size = RichFactor, color = -log10(p.adjust))) +
  scale_size_continuous(
    name = "Rich Factor",
    range = c(3, 10),
    breaks = c(min(plot_data$RichFactor), 
               median(plot_data$RichFactor), 
               max(plot_data$RichFactor))
  ) +
  scale_color_gradientn(
    colors = c("blue", "cyan", "green", "yellow", "red"),
    name = "-Log10(Adj. P-value)"
  ) +
  labs(
    title = "Top 5 Upregulated KEGG Pathways in PD_4m vs WT_4m",
    subtitle = "Bubble size represents Rich Factor, color represents significance",
    x = "Microglia Subclusters",
    y = "KEGG Pathways"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 9),
    panel.grid.major = element_line(color = "grey90"),
    legend.position = "right"
  )

# 保存气泡图
ggsave(paste0(kegg_viz_dir, "/KEGG_Bubble_PD_4m_vs_WT_4m_Up.pdf"),
       p_bubble, width = 14, height = 10, dpi = 300)

# 3. 创建条形图 (Bar plot) - 按通路汇总
p_bar_pathway <- plot_data %>%
  group_by(Description_short) %>%
  summarise(
    total_count = sum(Count),
    avg_pvalue = mean(-log10(p.adjust)),
    n_clusters = n_distinct(cluster)
  ) %>%
  arrange(desc(total_count)) %>%
  ggplot(aes(x = reorder(Description_short, total_count), y = total_count)) +
  geom_bar(aes(fill = avg_pvalue), stat = "identity") +
  scale_fill_gradient(
    low = "lightblue", 
    high = "darkred", 
    name = "Avg -Log10(P-value)"
  ) +
  coord_flip() +
  labs(
    title = "Most Enriched KEGG Pathways Across All Subclusters",
    subtitle = "PD_4m vs WT_4m Upregulated Genes",
    x = "KEGG Pathways",
    y = "Total Gene Count"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

# 保存条形图
ggsave(paste0(kegg_viz_dir, "/KEGG_Bar_Pathway_PD_4m_vs_WT_4m_Up.pdf"),
       p_bar_pathway, width = 12, height = 10, dpi = 300)

# 4. 创建热图风格的可视化
p_heat <- ggplot(plot_data, 
                 aes(x = cluster, y = reorder(Description_short, p.adjust))) +
  geom_tile(aes(fill = -log10(p.adjust)), color = "white", size = 0.5) +
  geom_text(aes(label = Count), size = 3, color = "black") +
  scale_fill_gradientn(
    colors = c("white", "yellow", "orange", "red"),
    name = "-Log10(Adj. P-value)"
  ) +
  labs(
    title = "KEGG Pathway Enrichment Heatmap",
    subtitle = "PD_4m vs WT_4m Upregulated Genes - Numbers indicate gene counts",
    x = "Microglia Subclusters",
    y = "KEGG Pathways"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  )

# 保存热图
ggsave(paste0(kegg_viz_dir, "/KEGG_Heatmap_PD_4m_vs_WT_4m_Up.pdf"),
       p_heat, width = 12, height = 10, dpi = 300)

# 5. 创建组合图
combined_plot <- (p_dot | p_bubble) / (p_bar_pathway | p_heat) +
  plot_annotation(
    title = "Comprehensive KEGG Pathway Analysis - PD_4m vs WT_4m Upregulated Genes",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))
  )

ggsave(paste0(kegg_viz_dir, "/KEGG_Combined_PD_4m_vs_WT_4m_Up.pdf"),
       combined_plot, width = 20, height = 16, dpi = 300)

# 6. 创建弦图风格的连接图（使用ggplot2模拟）
create_connection_plot <- function(data) {
  # 准备连接数据
  connection_data <- data %>%
    select(cluster, Description_short, Count, p.adjust) %>%
    mutate(
      x_start = as.numeric(factor(cluster)),
      x_end = as.numeric(factor(Description_short)) + max(as.numeric(factor(cluster))),
      y_start = 1,
      y_end = 1
    )
  
  # 节点数据
  node_data <- bind_rows(
    data %>% distinct(cluster) %>% mutate(type = "cluster", x = as.numeric(factor(cluster)), y = 0),
    data %>% distinct(Description_short) %>% 
      mutate(type = "pathway", 
             x = as.numeric(factor(Description_short)) + max(as.numeric(factor(data$cluster))), 
             y = 0)
  )
  
  p <- ggplot() +
    # 连接线
    geom_segment(data = connection_data,
                 aes(x = x_start, xend = x_end,
                     y = y_start, yend = y_end,
                     size = Count, color = -log10(p.adjust)),
                 alpha = 0.6) +
    # 节点
    geom_point(data = node_data,
               aes(x = x, y = y, color = type),
               size = 8) +
    geom_text(data = node_data,
              aes(x = x, y = y, label = ifelse(type == "cluster", as.character(cluster), Description_short)),
              size = 3, color = "white") +
    scale_size_continuous(range = c(0.5, 3), name = "Gene Count") +
    scale_color_manual(values = c("cluster" = "steelblue", "pathway" = "darkred"), 
                       guide = "none") +
    labs(
      title = "KEGG Pathway Connections - PD_4m vs WT_4m Upregulated Genes",
      x = "", y = ""
    ) +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "bottom"
    )
  
  return(p)
}

p_connection <- create_connection_plot(plot_data)
ggsave(paste0(kegg_viz_dir, "/KEGG_Connection_PD_4m_vs_WT_4m_Up.pdf"),
       p_connection, width = 16, height = 8, dpi = 300)

# 保存用于绘图的数据
write.xlsx(plot_data,
           file = paste0(kegg_viz_dir, "/KEGG_Plot_Data_PD_4m_vs_WT_4m.xlsx"),
           overwrite = TRUE)


# 生成统计摘要
summary_stats <- plot_data %>%
  group_by(cluster) %>%
  summarise(
    n_pathways = n_distinct(Description),
    total_genes = sum(Count),
    avg_pvalue = mean(p.adjust),
    min_pvalue = min(p.adjust)
  ) %>%
  ungroup()

print("各亚群KEGG通路统计：")
print(summary_stats)

write.xlsx(summary_stats,
           file = paste0(kegg_viz_dir, "/KEGG_Summary_Stats_PD_4m_vs_WT_4m.xlsx"),
           overwrite = TRUE)

# 7. 创建最显著通路的重点展示
top_pathways <- plot_data %>%
  group_by(Description_short) %>%
  summarise(
    total_count = sum(Count),
    avg_pvalue = mean(p.adjust),
    n_clusters = n_distinct(cluster)
  ) %>%
  arrange(avg_pvalue) %>%
  head(10)

p_top <- ggplot(top_pathways, aes(x = reorder(Description_short, -avg_pvalue), y = n_clusters)) +
  geom_col(aes(fill = total_count)) +
  geom_text(aes(label = paste0("n=", total_count)), 
            hjust = -0.2, size = 3) +
  scale_fill_gradient(low = "lightblue", high = "darkblue", name = "Total Genes") +
  coord_flip() +
  labs(
    title = "Top 10 Most Significant KEGG Pathways",
    subtitle = "PD_4m vs WT_4m Upregulated Genes - Showing number of enriched subclusters",
    x = "KEGG Pathways",
    y = "Number of Subclusters"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

ggsave(paste0(kegg_viz_dir, "/KEGG_Top_Pathways_PD_4m_vs_WT_4m_Up.pdf"),
       p_top, width = 12, height = 8, dpi = 300)

cat("KEGG通路可视化完成！所有图形保存在", kegg_viz_dir, "目录中\n")



# 绘制PD_12m_vs_WT_12m基因前5 KEGG通路的综合可视化
library(ggplot2)
library(dplyr)
library(openxlsx)
library(patchwork)
library(ggrepel)

# 设置输出目录
kegg_viz_dir <- "KEGG_PD_12m_Visualization"
if (!dir.exists(kegg_viz_dir)) {
  dir.create(kegg_viz_dir)
}

# 读取KEGG富集分析结果
kegg_file <- "KEGG_Analysis/All_KEGG_Results.xlsx"
if (file.exists(kegg_file)) {
  all_kegg_results <- read.xlsx(kegg_file)
} else {
  stop("未找到KEGG富集分析结果文件")
}

# 筛选PD_12m_vs_WT_12m比较的上调基因KEGG结果
target_data <- all_kegg_results %>%
  filter(comparison == "PD_12m_vs_WT_12m" & 
           direction == "Upregulated" &
           p.adjust < 0.05) %>%
  group_by(cluster) %>%
  arrange(p.adjust) %>%
  slice_head(n = 5) %>%  # 每个亚群取前5个通路
  ungroup()

# 检查数据
if (nrow(target_data) == 0) {
  stop("没有找到PD_12m_vs_WT_12m上调基因的显著KEGG结果")
}

print(paste("找到", nrow(target_data), "个KEGG通路"))
print("各亚群通路数量：")
print(table(target_data$cluster))

# 数据预处理
plot_data <- target_data %>%
  mutate(
    # 计算基因比例数值
    GeneRatio_num = sapply(strsplit(GeneRatio, "/"), 
                           function(x) as.numeric(x[1])/as.numeric(x[2])),
    # 简化通路名称
    Description_short = sapply(Description, function(x) {
      if (nchar(x) > 50) {
        paste0(substr(x, 1, 50), "...")
      } else {
        x
      }
    }),
    # 计算富集分数
    RichFactor = Count / as.numeric(sapply(strsplit(BgRatio, "/"), 
                                           function(x) x[2]))
  )

# 1. 创建点图 (Dot plot)
p_dot <- ggplot(plot_data, 
                aes(x = cluster, 
                    y = reorder(Description_short, p.adjust))) +
  geom_point(aes(size = Count, color = -log10(p.adjust))) +
  scale_size_continuous(
    name = "Gene Count",
    range = c(3, 8),
    breaks = c(min(plot_data$Count), 
               median(plot_data$Count), 
               max(plot_data$Count))
  ) +
  scale_color_gradientn(
    colors = c("blue", "green", "yellow", "red"),
    name = "-Log10(Adj. P-value)"
  ) +
  labs(
    title = "Top 5 Upregulated KEGG Pathways in PD_12m vs WT_12m",
    subtitle = "Dot size represents gene count, color represents significance",
    x = "Microglia Subclusters",
    y = "KEGG Pathways"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 9),
    panel.grid.major = element_line(color = "grey90"),
    legend.position = "right"
  )

# 保存点图
ggsave(paste0(kegg_viz_dir, "/KEGG_Dot_PD_12m_vs_WT_12m_Up.pdf"),
       p_dot, width = 14, height = 10, dpi = 300)

# 2. 创建气泡图 (Bubble plot)
p_bubble <- ggplot(plot_data, 
                   aes(x = cluster, 
                       y = reorder(Description_short, p.adjust))) +
  geom_point(aes(size = RichFactor, color = -log10(p.adjust))) +
  scale_size_continuous(
    name = "Rich Factor",
    range = c(3, 10),
    breaks = c(min(plot_data$RichFactor), 
               median(plot_data$RichFactor), 
               max(plot_data$RichFactor))
  ) +
  scale_color_gradientn(
    colors = c("blue", "cyan", "green", "yellow", "red"),
    name = "-Log10(Adj. P-value)"
  ) +
  labs(
    title = "Top 5 Upregulated KEGG Pathways in PD_12m vs WT_12m",
    subtitle = "Bubble size represents Rich Factor, color represents significance",
    x = "Microglia Subclusters",
    y = "KEGG Pathways"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 9),
    panel.grid.major = element_line(color = "grey90"),
    legend.position = "right"
  )

# 保存气泡图
ggsave(paste0(kegg_viz_dir, "/KEGG_Bubble_PD_12m_vs_WT_12m_Up.pdf"),
       p_bubble, width = 14, height = 10, dpi = 300)

# 3. 创建条形图 (Bar plot) - 按通路汇总
p_bar_pathway <- plot_data %>%
  group_by(Description_short) %>%
  summarise(
    total_count = sum(Count),
    avg_pvalue = mean(-log10(p.adjust)),
    n_clusters = n_distinct(cluster)
  ) %>%
  arrange(desc(total_count)) %>%
  ggplot(aes(x = reorder(Description_short, total_count), y = total_count)) +
  geom_bar(aes(fill = avg_pvalue), stat = "identity") +
  scale_fill_gradient(
    low = "lightblue", 
    high = "darkred", 
    name = "Avg -Log10(P-value)"
  ) +
  coord_flip() +
  labs(
    title = "Most Enriched KEGG Pathways Across All Subclusters",
    subtitle = "PD_12m vs WT_12m Upregulated Genes",
    x = "KEGG Pathways",
    y = "Total Gene Count"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

# 保存条形图
ggsave(paste0(kegg_viz_dir, "/KEGG_Bar_Pathway_PD_12m_vs_WT_12m_Up.pdf"),
       p_bar_pathway, width = 12, height = 10, dpi = 300)

# 4. 创建热图风格的可视化
p_heat <- ggplot(plot_data, 
                 aes(x = cluster, y = reorder(Description_short, p.adjust))) +
  geom_tile(aes(fill = -log10(p.adjust)), color = "white", size = 0.5) +
  geom_text(aes(label = Count), size = 3, color = "black") +
  scale_fill_gradientn(
    colors = c("white", "yellow", "orange", "red"),
    name = "-Log10(Adj. P-value)"
  ) +
  labs(
    title = "KEGG Pathway Enrichment Heatmap",
    subtitle = "PD_12m vs WT_12m Upregulated Genes - Numbers indicate gene counts",
    x = "Microglia Subclusters",
    y = "KEGG Pathways"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  )

# 保存热图
ggsave(paste0(kegg_viz_dir, "/KEGG_Heatmap_PD_12m_vs_WT_12m_Up.pdf"),
       p_heat, width = 12, height = 10, dpi = 300)

# 5. 创建组合图
combined_plot <- (p_dot | p_bubble) / (p_bar_pathway | p_heat) +
  plot_annotation(
    title = "Comprehensive KEGG Pathway Analysis - PD_12m vs WT_12m Upregulated Genes",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))
  )

ggsave(paste0(kegg_viz_dir, "/KEGG_Combined_PD_12m_vs_WT_12m_Up.pdf"),
       combined_plot, width = 20, height = 16, dpi = 300)

# 6. 创建弦图风格的连接图（使用ggplot2模拟）
create_connection_plot <- function(data) {
  # 准备连接数据
  connection_data <- data %>%
    select(cluster, Description_short, Count, p.adjust) %>%
    mutate(
      x_start = as.numeric(factor(cluster)),
      x_end = as.numeric(factor(Description_short)) + max(as.numeric(factor(cluster))),
      y_start = 1,
      y_end = 1
    )
  
  # 节点数据
  node_data <- bind_rows(
    data %>% distinct(cluster) %>% mutate(type = "cluster", x = as.numeric(factor(cluster)), y = 0),
    data %>% distinct(Description_short) %>% 
      mutate(type = "pathway", 
             x = as.numeric(factor(Description_short)) + max(as.numeric(factor(data$cluster))), 
             y = 0)
  )
  
  p <- ggplot() +
    # 连接线
    geom_segment(data = connection_data,
                 aes(x = x_start, xend = x_end,
                     y = y_start, yend = y_end,
                     size = Count, color = -log10(p.adjust)),
                 alpha = 0.6) +
    # 节点
    geom_point(data = node_data,
               aes(x = x, y = y, color = type),
               size = 8) +
    geom_text(data = node_data,
              aes(x = x, y = y, label = ifelse(type == "cluster", as.character(cluster), Description_short)),
              size = 3, color = "white") +
    scale_size_continuous(range = c(0.5, 3), name = "Gene Count") +
    scale_color_manual(values = c("cluster" = "steelblue", "pathway" = "darkred"), 
                       guide = "none") +
    labs(
      title = "KEGG Pathway Connections - PD_12m vs WT_12m Upregulated Genes",
      x = "", y = ""
    ) +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "bottom"
    )
  
  return(p)
}

p_connection <- create_connection_plot(plot_data)
ggsave(paste0(kegg_viz_dir, "/KEGG_Connection_PD_12m_vs_WT_12m_Up.pdf"),
       p_connection, width = 16, height = 8, dpi = 300)

# 保存用于绘图的数据
write.xlsx(plot_data,
           file = paste0(kegg_viz_dir, "/KEGG_Plot_Data_PD_12m_vs_WT_12m.xlsx"),
           overwrite = TRUE)

# 生成统计摘要
summary_stats <- plot_data %>%
  group_by(cluster) %>%
  summarise(
    n_pathways = n_distinct(Description),
    total_genes = sum(Count),
    avg_pvalue = mean(p.adjust),
    min_pvalue = min(p.adjust)
  ) %>%
  ungroup()

print("各亚群KEGG通路统计：")
print(summary_stats)

write.xlsx(summary_stats,
           file = paste0(kegg_viz_dir, "/KEGG_Summary_Stats_PD_12m_vs_WT_12m.xlsx"),
           overwrite = TRUE)

# 7. 创建最显著通路的重点展示
top_pathways <- plot_data %>%
  group_by(Description_short) %>%
  summarise(
    total_count = sum(Count),
    avg_pvalue = mean(p.adjust),
    n_clusters = n_distinct(cluster)
  ) %>%
  arrange(avg_pvalue) %>%
  head(10)

p_top <- ggplot(top_pathways, aes(x = reorder(Description_short, -avg_pvalue), y = n_clusters)) +
  geom_col(aes(fill = total_count)) +
  geom_text(aes(label = paste0("n=", total_count)), 
            hjust = -0.2, size = 3) +
  scale_fill_gradient(low = "lightblue", high = "darkblue", name = "Total Genes") +
  coord_flip() +
  labs(
    title = "Top 10 Most Significant KEGG Pathways",
    subtitle = "PD_12m vs WT_12m Upregulated Genes - Showing number of enriched subclusters",
    x = "KEGG Pathways",
    y = "Number of Subclusters"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

ggsave(paste0(kegg_viz_dir, "/KEGG_Top_Pathways_PD_12m_vs_WT_12m_Up.pdf"),
       p_top, width = 12, height = 8, dpi = 300)

cat("KEGG通路可视化完成！所有图形保存在", kegg_viz_dir, "目录中\n")



# GSEA分析 - 干扰素相关信号通路
library(clusterProfiler)
library(org.Mm.eg.db)  # 小鼠数据库
library(ggplot2)
library(dplyr)
library(openxlsx)
library(patchwork)
library(enrichplot)

# 设置输出目录
gsea_dir <- "GSEA_Interferon_Analysis"
if (!dir.exists(gsea_dir)) {
  dir.create(gsea_dir)
}

# 定义感兴趣的干扰素相关通路
interferon_pathways <- c(
  "GOBP_RESPONSE_TO_INTERFERON_ALPHA",
  "GOBP_RESPONSE_TO_INTERFERON_BETA", 
  "GOBP_RESPONSE_TO_TYPE_II_INTERFERON",
  "GOBP_INTERFERON_MEDIATED_SIGNALING_PATHWAY"
)

# 读取差异表达分析结果
de_file <- "Microglia_DE_Analysis/All_DE_Results.xlsx"
if (file.exists(de_file)) {
  combined_de <- read.xlsx(de_file)
} else {
  stop("未找到差异表达分析结果文件")
}

# 获取所有亚群
clusters <- unique(combined_de$cluster)

# 存储GSEA结果的列表
gsea_results <- list()

# 对每个亚群进行GSEA分析
for (cluster in clusters) {
  cat("正在对亚群", cluster, "进行GSEA分析...\n")
  
  # 1. PD_4m_vs_WT_4m比较
  cluster_data_4m <- combined_de %>%
    filter(cluster == !!cluster & comparison == "PD_4m_vs_WT_4m")
  
  if (nrow(cluster_data_4m) > 10) {  # 确保有足够基因
    # 准备GSEA输入数据：按log2FC排序的基因列表
    gene_list_4m <- cluster_data_4m$avg_log2FC
    names(gene_list_4m) <- cluster_data_4m$gene
    gene_list_4m <- sort(gene_list_4m, decreasing = TRUE)
    
    # 去除重复的基因名
    gene_list_4m <- gene_list_4m[!duplicated(names(gene_list_4m))]
    
    # 进行GSEA分析
    gsea_4m <- gseGO(
      geneList = gene_list_4m,
      OrgDb = org.Mm.eg.db,
      keyType = "SYMBOL",
      ont = "BP",
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      verbose = FALSE
    )
    
    if (!is.null(gsea_4m) && nrow(gsea_4m) > 0) {
      gsea_4m@result$cluster <- cluster
      gsea_4m@result$comparison <- "PD_4m_vs_WT_4m"
      gsea_results[[paste0(cluster, "_4m")]] <- gsea_4m
    }
  }
  
  # 2. PD_12m_vs_WT_12m比较
  cluster_data_12m <- combined_de %>%
    filter(cluster == !!cluster & comparison == "PD_12m_vs_WT_12m")
  
  if (nrow(cluster_data_12m) > 10) {
    gene_list_12m <- cluster_data_12m$avg_log2FC
    names(gene_list_12m) <- cluster_data_12m$gene
    gene_list_12m <- sort(gene_list_12m, decreasing = TRUE)
    gene_list_12m <- gene_list_12m[!duplicated(names(gene_list_12m))]
    
    gsea_12m <- gseGO(
      geneList = gene_list_12m,
      OrgDb = org.Mm.eg.db,
      keyType = "SYMBOL",
      ont = "BP",
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      verbose = FALSE
    )
    
    if (!is.null(gsea_12m) && nrow(gsea_12m) > 0) {
      gsea_12m@result$cluster <- cluster
      gsea_12m@result$comparison <- "PD_12m_vs_WT_12m"
      gsea_results[[paste0(cluster, "_12m")]] <- gsea_12m
    }
  }
}

# 提取并保存感兴趣的干扰素通路结果
if (length(gsea_results) > 0) {
  # 合并所有GSEA结果
  all_gsea_results <- do.call(rbind, lapply(gsea_results, function(x) {
    if (!is.null(x) && nrow(x) > 0) {
      return(x@result)
    } else {
      return(NULL)
    }
  }))
  
  # 保存完整的GSEA结果
  write.xlsx(all_gsea_results, 
             file = paste0(gsea_dir, "/All_GSEA_Results.xlsx"),
             overwrite = TRUE)
  
  # 筛选感兴趣的干扰素通路
  interferon_gsea <- all_gsea_results %>%
    filter(ID %in% interferon_pathways | 
             grepl("INTERFERON", Description, ignore.case = TRUE))
  
  write.xlsx(interferon_gsea,
             file = paste0(gsea_dir, "/Interferon_GSEA_Results.xlsx"),
             overwrite = TRUE)
  
  # 可视化函数 - GSEA富集图
  create_gsea_plot <- function(gsea_obj, pathway_id, title_suffix) {
    if (pathway_id %in% gsea_obj@result$ID) {
      p <- gseaplot2(gsea_obj, 
                     geneSetID = pathway_id,
                     title = paste("GSEA:", 
                                   gsea_obj@result[gsea_obj@result$ID == pathway_id, "Description"],
                                   title_suffix))
      return(p)
    }
    return(NULL)
  }
  
  # 为每个亚群和比较创建干扰素通路的GSEA图
  for (cluster in clusters) {
    for (comp in c("PD_4m_vs_WT_4m", "PD_12m_vs_WT_12m")) {
      result_key <- paste0(cluster, "_", ifelse(comp == "PD_4m_vs_WT_4m", "4m", "12m"))
      
      if (result_key %in% names(gsea_results)) {
        gsea_obj <- gsea_results[[result_key]]
        
        # 为每个干扰素通路创建图
        for (pathway in interferon_pathways) {
          if (pathway %in% gsea_obj@result$ID) {
            p <- create_gsea_plot(gsea_obj, pathway, 
                                  paste(cluster, "-", comp))
            
            if (!is.null(p)) {
              ggsave(
                paste0(gsea_dir, "/GSEA_", cluster, "_", comp, "_", pathway, ".pdf"),
                p,
                width = 10,
                height = 8,
                dpi = 300
              )
            }
          }
        }
      }
    }
  }
  
  # 创建干扰素通路富集分数热图
  create_interferon_heatmap <- function(gsea_data) {
    # 准备热图数据
    heatmap_data <- gsea_data %>%
      filter(ID %in% interferon_pathways) %>%
      select(cluster, comparison, Description, NES) %>%
      tidyr::pivot_wider(names_from = c(cluster, comparison), 
                         values_from = NES, 
                         values_fill = 0)
    
    if (nrow(heatmap_data) > 0) {
      # 转换为矩阵格式
      mat <- as.matrix(heatmap_data[, -1])
      rownames(mat) <- heatmap_data$Description
      
      # 创建热图
      pheatmap::pheatmap(mat,
                         main = "Interferon Pathway Enrichment Scores (NES)",
                         cluster_rows = TRUE,
                         cluster_cols = TRUE,
                         display_numbers = TRUE,
                         number_format = "%.2f",
                         filename = paste0(gsea_dir, "/Interferon_GSEA_Heatmap.pdf"),
                         width = 12,
                         height = 8)
    }
  }
  
  # 创建NES点图
  if (nrow(interferon_gsea) > 0) {
    p_nes <- ggplot(interferon_gsea, 
                    aes(x = cluster, y = reorder(Description, NES))) +
      geom_point(aes(size = -log10(p.adjust), color = NES)) +
      scale_size_continuous(name = "-Log10(Adj. P-value)", range = c(2, 8)) +
      scale_color_gradient2(low = "blue", mid = "white", high = "red", 
                            midpoint = 0, name = "NES") +
      facet_wrap(~ comparison, scales = "free_x") +
      labs(
        title = "Interferon Pathway GSEA Analysis",
        subtitle = "Normalized Enrichment Score (NES) across subclusters",
        x = "Microglia Subclusters",
        y = "GO Biological Process"
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1)
      )
    
    ggsave(paste0(gsea_dir, "/Interferon_GSEA_NES_Dotplot.pdf"),
           p_nes, width = 14, height = 10, dpi = 300)
  }
  
  # 创建富集分数比较图
  if (nrow(interferon_gsea) > 0) {
    p_comparison <- interferon_gsea %>%
      select(cluster, comparison, Description, NES, p.adjust) %>%
      tidyr::pivot_wider(names_from = comparison, 
                         values_from = c(NES, p.adjust),
                         names_sep = "_") %>%
      ggplot(aes(x = NES_PD_4m_vs_WT_4m, y = NES_PD_12m_vs_WT_12m)) +
      geom_point(aes(size = -log10(p.adjust_PD_4m_vs_WT_4m), 
                     color = -log10(p.adjust_PD_12m_vs_WT_12m))) +
      geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
      geom_text_repel(aes(label = paste(cluster, "\n", Description)),
                      size = 3, max.overlaps = 20) +
      scale_size_continuous(name = "-Log10 P-value (4m)", range = c(2, 6)) +
      scale_color_gradient(name = "-Log10 P-value (12m)", 
                           low = "blue", high = "red") +
      labs(
        title = "Interferon Pathway Enrichment: 4m vs 12m Comparison",
        subtitle = "Comparison of Normalized Enrichment Scores between time points",
        x = "NES (PD_4m vs WT_4m)",
        y = "NES (PD_12m vs WT_12m)"
      ) +
      theme_minimal()
    
    ggsave(paste0(gsea_dir, "/Interferon_GSEA_Comparison.pdf"),
           p_comparison, width = 12, height = 10, dpi = 300)
  }
  
  # 生成GSEA统计报告
  gsea_stats <- all_gsea_results %>%
    filter(ID %in% interferon_pathways) %>%
    group_by(cluster, comparison) %>%
    summarise(
      n_interferon_pathways = n_distinct(ID),
      avg_NES = mean(NES),
      min_pvalue = min(p.adjust),
      max_NES = max(NES),
      .groups = 'drop'
    ) %>%
    ungroup()
  
  write.xlsx(gsea_stats,
             file = paste0(gsea_dir, "/GSEA_Interferon_Statistics.xlsx"),
             overwrite = TRUE)
  
  print("干扰素通路GSEA统计信息：")
  print(gsea_stats)
  
} else {
  print("没有找到显著的GSEA结果")
}




# 安装并加载msigdbr包
library(msigdbr)

# 获取小鼠的干扰素相关基因集
msigdb_genesets <- msigdbr(species = "Mus musculus", category = "C5", subcategory = "BP")

# 筛选干扰素相关通路
interferon_genesets <- msigdb_genesets %>%
  filter(grepl("INTERFERON", gs_name, ignore.case = TRUE)) %>%
  split(f = .$gs_name, x = .$gene_symbol)

# 查看获取到的基因集
names(interferon_genesets)

# 进行GSEA分析
perform_interferon_gsea <- function(de_data, cluster_name, comparison_name) {
  # 准备基因列表
  cluster_data <- de_data %>%
    filter(cluster == cluster_name & comparison == comparison_name)
  
  if (nrow(cluster_data) < 10) return(NULL)
  
  # 创建排序的基因列表
  gene_list <- cluster_data$avg_log2FC
  names(gene_list) <- cluster_data$gene
  gene_list <- gene_list[!duplicated(names(gene_list))]
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  # 使用fgsea进行GSEA分析
  fgsea_res <- fgsea(
    pathways = interferon_genesets,
    stats = gene_list,
    minSize = 5,
    maxSize = 500,
    nperm = 10000
  )
  
  if (nrow(fgsea_res) > 0) {
    fgsea_res$cluster <- cluster_name
    fgsea_res$comparison <- comparison_name
    return(fgsea_res)
  }
  return(NULL)
}

# 对每个亚群和时间点进行分析
fgsea_results <- list()

for (cluster in unique(combined_de$cluster)) {
  for (comp in c("PD_4m_vs_WT_4m", "PD_12m_vs_WT_12m")) {
    cat("正在分析:", cluster, "-", comp, "\n")
    result <- perform_interferon_gsea(combined_de, cluster, comp)
    if (!is.null(result)) {
      fgsea_results[[paste0(cluster, "_", comp)]] <- result
    }
  }
}

# 合并结果
if (length(fgsea_results) > 0) {
  all_fgsea <- do.call(rbind, fgsea_results)
  
  # 保存结果
  write.xlsx(all_fgsea,
             file = paste0(gsea_dir, "/Interferon_FGSEA_Results.xlsx"),
             overwrite = TRUE)
  
  # 可视化结果
  if (nrow(all_fgsea) > 0) {
    # 创建NES热图
    p_nes <- ggplot(all_fgsea, aes(x = cluster, y = pathway)) +
      geom_tile(aes(fill = NES), color = "white") +
      geom_text(aes(label = sprintf("NES=%.2f\np=%.3f", NES, pval)), size = 3) +
      scale_fill_gradient2(low = "blue", mid = "white", high = "red", 
                           midpoint = 0, name = "NES") +
      facet_wrap(~ comparison) +
      labs(title = "Interferon Pathway GSEA - Normalized Enrichment Score",
           x = "Subcluster", y = "Pathway") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    ggsave(paste0(gsea_dir, "/Interferon_GSEA_NES_Heatmap.pdf"),
           p_nes, width = 14, height = 10, dpi = 300)
  }
}



# AUCell分析Interferon
library(AUCell)
library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)
library(patchwork)
library(openxlsx)

# 明确指定dplyr的函数
select <- dplyr::select
filter <- dplyr::filter
mutate <- dplyr::mutate
group_by <- dplyr::group_by
summarise <- dplyr::summarise

# 设置输出目录
aucell_dir <- "AUCell_Analysis"
if (!dir.exists(aucell_dir)) {
  dir.create(aucell_dir)
}

# 定义感兴趣的干扰素通路
interferon_pathways <- c(
  "GOBP_RESPONSE_TO_TYPE_I_INTERFERON",
  "GOBP_RESPONSE_TO_TYPE_II_INTERFERON", 
  "GOBP_INTERFERON_MEDIATED_SIGNALING_PATHWAY"
)

# 获取通路基因集（使用MSigDB）
library(msigdbr)

# 获取小鼠GOBP基因集
msigdb_genesets <- msigdbr(species = "Mus musculus", category = "C5", subcategory = "BP")

# 筛选感兴趣的干扰素通路
pathway_genesets <- list()
for (pathway in interferon_pathways) {
  genes <- msigdb_genesets %>%
    dplyr::filter(gs_name == pathway) %>%
    pull(gene_symbol) %>%
    unique()
  
  if (length(genes) > 5) {  # 确保基因集有足够基因
    pathway_genesets[[pathway]] <- genes
    cat("通路", pathway, "包含", length(genes), "个基因\n")
  }
}

# 检查基因集
print("可用的通路基因集：")
print(names(pathway_genesets))

# 准备表达矩阵
expr_matrix <- GetAssayData(Microglia, assay = "RNA", slot = "data")  # 使用log归一化数据

# 运行AUCell计算通路活性
cat("正在计算AUCell通路活性...\n")

# 设置AUCell参数
aucell_regulon <- AUCell_buildRankings(
  expr_matrix,
  plotStats = FALSE,
  verbose = FALSE
)

# 计算每个通路的AUC值
aucell_results <- AUCell_calcAUC(
  pathway_genesets,
  aucell_regulon,
  aucMaxRank = ceiling(0.05 * nrow(aucell_regulon)),  # 使用前5%的基因
  verbose = FALSE
)

# 提取AUC矩阵
auc_matrix <- getAUC(aucell_results)

# 将AUC分数添加到Seurat对象
for (pathway in rownames(auc_matrix)) {
  pathway_name <- gsub(" ", "_", pathway)
  Microglia[[paste0("AUC_", pathway_name)]] <- auc_matrix[pathway, ]
}

# 修正后的数据准备代码
meta_data <- Microglia@meta.data

# 方法1：使用基础R函数处理数据
plot_data <- meta_data[, c("stim", "subclusters", grep("^AUC_", names(meta_data), value = TRUE))]

# 转换为长格式
plot_data_long <- data.frame()
for (auc_col in grep("^AUC_", names(plot_data), value = TRUE)) {
  temp_df <- data.frame(
    stim = plot_data$stim,
    subclusters = plot_data$subclusters,
    Pathway = gsub("AUC_", "", auc_col),
    AUC_Score = plot_data[[auc_col]]
  )
  plot_data_long <- rbind(plot_data_long, temp_df)
}

# 添加分组信息
plot_data_long$Group <- ifelse(plot_data_long$stim %in% c("Brain_WT_4m", "Brain_PD_4m"), "4m",
                               ifelse(plot_data_long$stim %in% c("Brain_WT_12m", "Brain_PD_12m"), "12m", "Other"))

plot_data_long$Condition <- ifelse(grepl("WT", plot_data_long$stim), "WT",
                                   ifelse(grepl("PD", plot_data_long$stim), "PD", "Other"))

# 过滤数据
plot_data <- plot_data_long[plot_data_long$Group %in% c("4m", "12m") & plot_data_long$Condition %in% c("WT", "PD"), ]

# 方法2：使用tidyr的完整名称（如果上面方法不行）
# plot_data <- meta_data %>%
#   dplyr::select(stim, subclusters, dplyr::starts_with("AUC_")) %>%
#   tidyr::pivot_longer(
#     cols = dplyr::starts_with("AUC_"),
#     names_to = "Pathway",
#     values_to = "AUC_Score"
#   ) %>%
#   dplyr::mutate(
#     Pathway = gsub("AUC_", "", Pathway),
#     Group = dplyr::case_when(
#       stim %in% c("Brain_WT_4m", "Brain_PD_4m") ~ "4m",
#       stim %in% c("Brain_WT_12m", "Brain_PD_12m") ~ "12m",
#       TRUE ~ "Other"
#     ),
#     Condition = dplyr::case_when(
#       grepl("WT", stim) ~ "WT",
#       grepl("PD", stim) ~ "PD",
#       TRUE ~ "Other"
#     )
#   ) %>%
#   dplyr::filter(Group %in% c("4m", "12m") & Condition %in% c("WT", "PD"))

# 统计检验函数
perform_statistical_test <- function(data, pathway_name, cluster_name, group) {
  subset_data <- data %>%
    dplyr::filter(Pathway == pathway_name & subclusters == cluster_name & Group == group)
  
  if (nrow(subset_data) < 3) {
    return(data.frame(
      Pathway = pathway_name,
      Cluster = cluster_name,
      Group = group,
      p_value = NA,
      p_format = "NA",
      method = "Insufficient data"
    ))
  }
  
  wt_scores <- subset_data %>% dplyr::filter(Condition == "WT") %>% dplyr::pull(AUC_Score)
  pd_scores <- subset_data %>% dplyr::filter(Condition == "PD") %>% dplyr::pull(AUC_Score)
  
  # 进行t检验
  t_test <- t.test(pd_scores, wt_scores)
  
  # 也进行Wilcoxon检验作为备选
  wilcox_test <- wilcox.test(pd_scores, wt_scores)
  
  return(data.frame(
    Pathway = pathway_name,
    Cluster = cluster_name,
    Group = group,
    p_value_t = t_test$p.value,
    p_value_wilcox = wilcox_test$p.value,
    mean_diff = mean(pd_scores) - mean(wt_scores),
    mean_WT = mean(wt_scores),
    mean_PD = mean(pd_scores)
  ))
}

# 执行统计检验
stat_results <- data.frame()
for (pathway in unique(plot_data$Pathway)) {
  for (cluster in unique(plot_data$subclusters)) {
    for (group in c("4m", "12m")) {
      result <- perform_statistical_test(plot_data, pathway, cluster, group)
      stat_results <- rbind(stat_results, result)
    }
  }
}

# 调整p值
stat_results <- stat_results %>%
  dplyr::group_by(Group, Pathway) %>%
  dplyr::mutate(
    p_adj_t = p.adjust(p_value_t, method = "BH"),
    p_adj_wilcox = p.adjust(p_value_wilcox, method = "BH"),
    significance_t = dplyr::case_when(
      p_adj_t < 0.001 ~ "***",
      p_adj_t < 0.01 ~ "**",
      p_adj_t < 0.05 ~ "*",
      TRUE ~ "ns"
    ),
    significance_wilcox = dplyr::case_when(
      p_adj_wilcox < 0.001 ~ "***",
      p_adj_wilcox < 0.01 ~ "**",
      p_adj_wilcox < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

# 保存统计结果
write.xlsx(stat_results,
           file = paste0(aucell_dir, "/AUCell_Statistical_Results.xlsx"),
           overwrite = TRUE)

# 创建小提琴图可视化函数
create_violin_plot <- function(data, pathway_name, group_name) {
  plot_data_sub <- data %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 获取该组的显著性标记
  sig_data <- stat_results %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  p <- ggplot(plot_data_sub, aes(x = subclusters, y = AUC_Score, fill = Condition)) +
    geom_violin(scale = "width", width = 0.8, alpha = 0.7, trim = TRUE) +
    geom_boxplot(width = 0.2, alpha = 0.8, outlier.shape = NA) +
    scale_fill_manual(values = c("WT" = "#1f77b4", "PD" = "#ff7f0e")) +
    labs(
      title = paste("Pathway Activity:", pathway_name),
      subtitle = paste("Time:", group_name),
      x = "Microglia Subclusters",
      y = "AUCell Score",
      fill = "Condition"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10),
      legend.position = "right",
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    )
  
  # 添加显著性标记
  for (i in 1:nrow(sig_data)) {
    cluster <- sig_data$Cluster[i]
    sig_label <- sig_data$significance_wilcox[i]
    
    if (sig_label != "ns") {
      # 计算y位置
      y_max <- max(plot_data_sub$AUC_Score[plot_data_sub$subclusters == cluster])
      y_pos <- y_max + 0.05
      
      p <- p + geom_text(
        x = which(unique(plot_data_sub$subclusters) == cluster),
        y = y_pos,
        label = sig_label,
        size = 5,
        fontface = "bold"
      )
    }
  }
  
  return(p)
}

# 为每个通路和时间点创建小提琴图
for (pathway in unique(plot_data$Pathway)) {
  for (group in c("4m", "12m")) {
    cat("创建小提琴图:", pathway, "-", group, "\n")
    
    violin_plot <- create_violin_plot(plot_data, pathway, group)
    
    ggsave(
      paste0(aucell_dir, "/Violin_", gsub(" ", "_", pathway), "_", group, ".pdf"),
      violin_plot,
      width = 12,
      height = 8,
      dpi = 300
    )
  }
}

# 创建组合图
create_combined_plots <- function() {
  plot_list <- list()
  
  for (pathway in unique(plot_data$Pathway)) {
    p_4m <- create_violin_plot(plot_data, pathway, "4m") +
      theme(axis.text.x = element_blank(),
            axis.title.x = element_blank())
    
    p_12m <- create_violin_plot(plot_data, pathway, "12m")
    
    combined <- p_4m / p_12m +
      plot_annotation(title = paste("AUCell Activity:", pathway),
                      theme = theme(plot.title = element_text(hjust = 0.5, face = "bold")))
    
    plot_list[[pathway]] <- combined
    
    ggsave(
      paste0(aucell_dir, "/Combined_Violin_", gsub(" ", "_", pathway), ".pdf"),
      combined,
      width = 14,
      height = 12,
      dpi = 300
    )
  }
  
  return(plot_list)
}

combined_plots <- create_combined_plots()

cat("AUCell分析完成！结果保存在", aucell_dir, "目录中\n")

# 打印显著的统计结果
significant_results <- stat_results %>%
  dplyr::filter(p_adj_wilcox < 0.05) %>%
  dplyr::arrange(Group, Pathway, p_adj_wilcox)

if (nrow(significant_results) > 0) {
  cat("\n显著差异的结果:\n")
  print(significant_results)
} else {
  cat("\n未发现显著差异\n")
}



# 修改为半小提琴图，WT在左PD在右
library(ggridges)
library(see)  # 用于geom_violinhalf函数

# 如果see包未安装，可以使用以下替代方案

# 修改小提琴图可视化函数
create_half_violin_plot <- function(data, pathway_name, group_name) {
  plot_data_sub <- data %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 获取该组的显著性标记
  sig_data <- stat_results %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 确保Condition因子顺序：WT在左，PD在右
  plot_data_sub$Condition <- factor(plot_data_sub$Condition, levels = c("WT", "PD"))
  
  # 创建组合的Condition_Cluster变量用于分组
  plot_data_sub$Condition_Cluster <- paste(plot_data_sub$Condition, plot_data_sub$subclusters, sep = "_")
  
  p <- ggplot(plot_data_sub, aes(x = subclusters, y = AUC_Score)) +
    # 左半小提琴图 - WT
    geom_violinhalf(
      data = plot_data_sub[plot_data_sub$Condition == "WT", ],
      aes(fill = Condition),
      side = "l",
      scale = "width",
      width = 0.8,
      alpha = 0.7,
      trim = TRUE
    ) +
    # 右半小提琴图 - PD
    geom_violinhalf(
      data = plot_data_sub[plot_data_sub$Condition == "PD", ],
      aes(fill = Condition),
      side = "r",
      scale = "width",
      width = 0.8,
      alpha = 0.7,
      trim = TRUE
    ) +
    # 添加箱线图显示统计信息
    geom_boxplot(
      aes(group = Condition_Cluster, fill = Condition),
      width = 0.3,
      alpha = 0.8,
      outlier.shape = NA,
      position = position_dodge(width = 0)
    ) +
    scale_fill_manual(values = c("WT" = "#00BFC4", "PD" = "#F8766D")) +
    labs(
      title = paste("Pathway Activity:", pathway_name),
      subtitle = paste("Time:", group_name, "- WT (left) vs PD (right)"),
      x = "Microglia Subclusters",
      y = "AUCell Score",
      fill = "Condition"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10),
      legend.position = "right",
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    )
 
  # 添加显著性标记
  for (i in 1:nrow(sig_data)) {
    cluster <- sig_data$Cluster[i]
    sig_label <- sig_data$significance_wilcox[i]
    
    if (sig_label != "ns") {
      # 计算y位置
      y_max <- max(plot_data_sub$AUC_Score[plot_data_sub$subclusters == cluster])
      y_pos <- y_max + 0.05
      
      p <- p + geom_text(
        x = which(unique(plot_data_sub$subclusters) == cluster),
        y = y_pos,
        label = sig_label,
        size = 5,
        fontface = "bold"
      )
    }
  }
  
  return(p)
}

# 如果see包不可用，使用替代方案创建半小提琴图
create_half_violin_alternative <- function(data, pathway_name, group_name) {
  plot_data_sub <- data %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 获取该组的显著性标记
  sig_data <- stat_results %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 确保Condition因子顺序
  plot_data_sub$Condition <- factor(plot_data_sub$Condition, levels = c("WT", "PD"))
  
  # 创建位置偏移
  plot_data_sub <- plot_data_sub %>%
    dplyr::mutate(
      position = as.numeric(factor(subclusters)),
      dodge_pos = ifelse(Condition == "WT", position - 0.2, position + 0.2)
    )
  
  p <- ggplot(plot_data_sub, aes(x = position, y = AUC_Score)) +
    # WT小提琴图（左侧）
    geom_violin(
      data = plot_data_sub[plot_data_sub$Condition == "WT", ],
      aes(fill = Condition, group = interaction(subclusters, Condition)),
      scale = "width",
      width = 0.4,
      alpha = 0.7,
      trim = TRUE,
      position = position_nudge(x = -0.2)
    ) +
    # PD小提琴图（右侧）
    geom_violin(
      data = plot_data_sub[plot_data_sub$Condition == "PD", ],
      aes(fill = Condition, group = interaction(subclusters, Condition)),
      scale = "width",
      width = 0.4,
      alpha = 0.7,
      trim = TRUE,
      position = position_nudge(x = 0.2)
    ) +
    # 添加箱线图
    geom_boxplot(
      aes(fill = Condition, group = interaction(subclusters, Condition)),
      width = 0.15,
      alpha = 0.8,
      outlier.shape = NA,
      position = position_dodge(width = 0.4)
    ) +
    scale_fill_manual(values = c("WT" = "#00BFC4", "PD" = "#F8766D")) +
    scale_x_continuous(
      breaks = unique(as.numeric(factor(plot_data_sub$subclusters))),
      labels = unique(plot_data_sub$subclusters)
    ) +
    labs(
      title = paste("Pathway Activity:", pathway_name),
      subtitle = paste("Time:", group_name, "- WT (left) vs PD (right)"),
      x = "Microglia Subclusters",
      y = "AUCell Score",
      fill = "Condition"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10),
      legend.position = "right",
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    )
  
  # 添加显著性标记
  for (i in 1:nrow(sig_data)) {
    cluster <- sig_data$Cluster[i]
    sig_label <- sig_data$significance_wilcox[i]
    
    if (sig_label != "ns") {
      # 计算y位置
      y_max <- max(plot_data_sub$AUC_Score[plot_data_sub$subclusters == cluster])
      y_pos <- y_max + 0.05
      x_pos <- which(unique(plot_data_sub$subclusters) == cluster)
      
      p <- p + geom_text(
        x = x_pos,
        y = y_pos,
        label = sig_label,
        size = 5,
        fontface = "bold"
      )
    }
  }
  
  return(p)
}

# 使用ggridges包创建半小提琴图（第三种方案）
create_half_violin_ggridges <- function(data, pathway_name, group_name) {
  plot_data_sub <- data %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 获取该组的显著性标记
  sig_data <- stat_results %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 确保Condition因子顺序
  plot_data_sub$Condition <- factor(plot_data_sub$Condition, levels = c("WT", "PD"))
  
  p <- ggplot(plot_data_sub, aes(x = AUC_Score, y = subclusters, fill = Condition)) +
    # 使用geom_density_ridges创建半密度图
    geom_density_ridges(
      aes(height = after_stat(density)),
      scale = 0.9,
      alpha = 0.7,
      panel_scaling = FALSE,
      jittered_points = TRUE,
      position = position_points_jitter(height = 0),
      point_shape = '|', point_size = 1, point_alpha = 0.5
    ) +
    scale_fill_manual(values = c("WT" = "#00BFC4", "PD" = "#F8766D")) +
    labs(
      title = paste("Pathway Activity:", pathway_name),
      subtitle = paste("Time:", group_name),
      x = "AUCell Score",
      y = "Microglia Subclusters",
      fill = "Condition"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      legend.position = "right",
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    )
  
  return(p)
}

# 为每个通路和时间点创建半小提琴图
for (pathway in unique(plot_data$Pathway)) {
  for (group in c("4m", "12m")) {
    cat("创建半小提琴图:", pathway, "-", group, "\n")
    
    # 尝试第一种方法（see包）
    tryCatch({
      violin_plot <- create_half_violin_plot(plot_data, pathway, group)
      
      ggsave(
        paste0(aucell_dir, "/HalfViolin_", gsub(" ", "_", pathway), "_", group, ".pdf"),
        violin_plot,
        width = 12,
        height = 8,
        dpi = 300
      )
    }, error = function(e) {
      cat("第一种方法失败，尝试替代方法...\n")
      # 使用替代方法
      violin_plot <- create_half_violin_alternative(plot_data, pathway, group)
      
      ggsave(
        paste0(aucell_dir, "/HalfViolin_", gsub(" ", "_", pathway), "_", group, ".pdf"),
        violin_plot,
        width = 12,
        height = 8,
        dpi = 300
      )
    })
  }
}

# 创建组合的半小提琴图
create_combined_half_violin_plots <- function() {
  plot_list <- list()
  
  for (pathway in unique(plot_data$Pathway)) {
    tryCatch({
      p_4m <- create_half_violin_plot(plot_data, pathway, "4m") +
        theme(axis.text.x = element_blank(),
              axis.title.x = element_blank())
      
      p_12m <- create_half_violin_plot(plot_data, pathway, "12m")
      
      combined <- p_4m / p_12m +
        plot_annotation(title = paste("AUCell Activity:", pathway, "- WT (left) vs PD (right)"),
                        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold")))
      
      plot_list[[pathway]] <- combined
      
      ggsave(
        paste0(aucell_dir, "/Combined_HalfViolin_", gsub(" ", "_", pathway), ".pdf"),
        combined,
        width = 14,
        height = 12,
        dpi = 300
      )
    }, error = function(e) {
      # 使用替代方法
      p_4m <- create_half_violin_alternative(plot_data, pathway, "4m") +
        theme(axis.text.x = element_blank(),
              axis.title.x = element_blank())
      
      p_12m <- create_half_violin_alternative(plot_data, pathway, "12m")
      
      combined <- p_4m / p_12m +
        plot_annotation(title = paste("AUCell Activity:", pathway, "- WT (left) vs PD (right)"),
                        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold")))
      
      plot_list[[pathway]] <- combined
      
      ggsave(
        paste0(aucell_dir, "/Combined_HalfViolin_", gsub(" ", "_", pathway), ".pdf"),
        combined,
        width = 14,
        height = 12,
        dpi = 300
      )
    })
  }
  
  return(plot_list)
}

# 生成组合图
combined_half_violin_plots <- create_combined_half_violin_plots()

cat("半小提琴图生成完成！\n")



# 2025.10.14 AUCell分析Lipid
library(AUCell)
library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)
library(patchwork)
library(openxlsx)

# 明确指定dplyr的函数
select <- dplyr::select
filter <- dplyr::filter
mutate <- dplyr::mutate
group_by <- dplyr::group_by
summarise <- dplyr::summarise

# 设置输出目录
aucell_dir <- "AUCell_Lipid_Analysis"
if (!dir.exists(aucell_dir)) {
  dir.create(aucell_dir)
}

# 定义感兴趣的脂质通路
Lipid_pathways <- c(
  "GOBP_LIPID_HOMEOSTASIS",
  "GOBP_LIPID_METABOLIC_PROCESS", 
  "GOBP_LIPID_PHOSPHORYLATION",
  "GOBP_LIPID_OXIDATION",
  "GOBP_LIPID_DROPLET_DISASSEMBLY",
  "GOBP_LIPID_DROPLET_FORMATION",
  "GOBP_LIPID_DROPLET_ORGANIZATION",
  "GOBP_LIPID_DROPLET_FUSION"
)

# 获取通路基因集（使用MSigDB）

# 获取小鼠GOBP基因集
msigdb_genesets <- msigdbr(species = "Mus musculus", category = "C5", subcategory = "BP")

# 筛选感兴趣的脂质通路
pathway_genesets <- list()
for (pathway in Lipid_pathways) {
  genes <- msigdb_genesets %>%
    dplyr::filter(gs_name == pathway) %>%
    pull(gene_symbol) %>%
    unique()
  
  if (length(genes) > 5) {  # 确保基因集有足够基因
    pathway_genesets[[pathway]] <- genes
    cat("通路", pathway, "包含", length(genes), "个基因\n")
  }
}

# 检查基因集
print("可用的通路基因集：")
print(names(pathway_genesets))

# 准备表达矩阵
expr_matrix <- GetAssayData(Microglia, assay = "RNA", slot = "data")  # 使用log归一化数据

# 运行AUCell计算通路活性
cat("正在计算AUCell通路活性...\n")

# 设置AUCell参数
aucell_regulon <- AUCell_buildRankings(
  expr_matrix,
  plotStats = FALSE,
  verbose = FALSE
)

# 计算每个通路的AUC值
aucell_results <- AUCell_calcAUC(
  pathway_genesets,
  aucell_regulon,
  aucMaxRank = ceiling(0.05 * nrow(aucell_regulon)),  # 使用前5%的基因
  verbose = FALSE
)

# 提取AUC矩阵
auc_matrix <- getAUC(aucell_results)

# 将AUC分数添加到Seurat对象
for (pathway in rownames(auc_matrix)) {
  pathway_name <- gsub(" ", "_", pathway)
  Microglia[[paste0("AUC_", pathway_name)]] <- auc_matrix[pathway, ]
}

# 修正后的数据准备代码
meta_data <- Microglia@meta.data

# 方法1：使用基础R函数处理数据
plot_data <- meta_data[, c("stim", "subclusters", grep("^AUC_", names(meta_data), value = TRUE))]

# 转换为长格式
plot_data_long <- data.frame()
for (auc_col in grep("^AUC_", names(plot_data), value = TRUE)) {
  temp_df <- data.frame(
    stim = plot_data$stim,
    subclusters = plot_data$subclusters,
    Pathway = gsub("AUC_", "", auc_col),
    AUC_Score = plot_data[[auc_col]]
  )
  plot_data_long <- rbind(plot_data_long, temp_df)
}

# 添加分组信息
plot_data_long$Group <- ifelse(plot_data_long$stim %in% c("Brain_WT_4m", "Brain_PD_4m"), "4m",
                               ifelse(plot_data_long$stim %in% c("Brain_WT_12m", "Brain_PD_12m"), "12m", "Other"))

plot_data_long$Condition <- ifelse(grepl("WT", plot_data_long$stim), "WT",
                                   ifelse(grepl("PD", plot_data_long$stim), "PD", "Other"))

# 过滤数据
plot_data <- plot_data_long[plot_data_long$Group %in% c("4m", "12m") & plot_data_long$Condition %in% c("WT", "PD"), ]

# 统计检验函数
perform_statistical_test <- function(data, pathway_name, cluster_name, group) {
  subset_data <- data %>%
    dplyr::filter(Pathway == pathway_name & subclusters == cluster_name & Group == group)
  
  if (nrow(subset_data) < 3) {
    return(data.frame(
      Pathway = pathway_name,
      Cluster = cluster_name,
      Group = group,
      p_value = NA,
      p_format = "NA",
      method = "Insufficient data"
    ))
  }
  
  wt_scores <- subset_data %>% dplyr::filter(Condition == "WT") %>% dplyr::pull(AUC_Score)
  pd_scores <- subset_data %>% dplyr::filter(Condition == "PD") %>% dplyr::pull(AUC_Score)
  
  # 进行t检验
  t_test <- t.test(pd_scores, wt_scores)
  
  # 也进行Wilcoxon检验作为备选
  wilcox_test <- wilcox.test(pd_scores, wt_scores)
  
  return(data.frame(
    Pathway = pathway_name,
    Cluster = cluster_name,
    Group = group,
    p_value_t = t_test$p.value,
    p_value_wilcox = wilcox_test$p.value,
    mean_diff = mean(pd_scores) - mean(wt_scores),
    mean_WT = mean(wt_scores),
    mean_PD = mean(pd_scores)
  ))
}

# 执行统计检验
stat_results <- data.frame()
for (pathway in unique(plot_data$Pathway)) {
  for (cluster in unique(plot_data$subclusters)) {
    for (group in c("4m", "12m")) {
      result <- perform_statistical_test(plot_data, pathway, cluster, group)
      stat_results <- rbind(stat_results, result)
    }
  }
}

# 调整p值
stat_results <- stat_results %>%
  dplyr::group_by(Group, Pathway) %>%
  dplyr::mutate(
    p_adj_t = p.adjust(p_value_t, method = "BH"),
    p_adj_wilcox = p.adjust(p_value_wilcox, method = "BH"),
    significance_t = dplyr::case_when(
      p_adj_t < 0.001 ~ "***",
      p_adj_t < 0.01 ~ "**",
      p_adj_t < 0.05 ~ "*",
      TRUE ~ "ns"
    ),
    significance_wilcox = dplyr::case_when(
      p_adj_wilcox < 0.001 ~ "***",
      p_adj_wilcox < 0.01 ~ "**",
      p_adj_wilcox < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

# 保存统计结果
write.xlsx(stat_results,
           file = paste0(aucell_dir, "/AUCell_Lipid_Statistical_Results.xlsx"),
           overwrite = TRUE)


# 修改小提琴图可视化函数 - WT在左，PD在右
create_violin_plot <- function(data, pathway_name, group_name) {
  plot_data_sub <- data %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 获取该组的显著性标记
  sig_data <- stat_results %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 确保Condition因子顺序：WT在左，PD在右
  plot_data_sub$Condition <- factor(plot_data_sub$Condition, levels = c("WT", "PD"))
  
  # 创建组合的Condition_Cluster变量用于分组
  plot_data_sub$Condition_Cluster <- paste(plot_data_sub$Condition, plot_data_sub$subclusters, sep = "_")
  
  p <- ggplot(plot_data_sub, aes(x = subclusters, y = AUC_Score, fill = Condition)) +
    geom_violin(
      aes(fill = Condition),
      scale = "width", 
      width = 0.8, 
      alpha = 0.7, 
      trim = TRUE,
      position = position_dodge(width = 0.8)  # 添加位置偏移
    ) +
    geom_boxplot(
      aes(fill = Condition),
      width = 0.2, 
      alpha = 0.8, 
      outlier.shape = NA,
      position = position_dodge(width = 0.8)  # 与violin保持一致的位置偏移
    ) +
    scale_fill_manual(
      values = c("WT" = "#00BFC4", "PD" = "#F8766D"),
      breaks = c("WT", "PD")  # 明确指定顺序
    ) +
    labs(
      title = paste("Pathway Activity:", pathway_name),
      subtitle = paste("Time:", group_name, "- WT (left) vs PD (right)"),
      x = "Microglia Subclusters",
      y = "AUCell Score",
      fill = "Condition"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10),
      legend.position = "right",
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    )
  
  # 添加显著性标记
  for (i in 1:nrow(sig_data)) {
    cluster <- sig_data$Cluster[i]
    sig_label <- sig_data$significance_wilcox[i]
    
    if (sig_label != "ns") {
      # 计算y位置
      cluster_data <- plot_data_sub[plot_data_sub$subclusters == cluster, ]
      y_max <- max(cluster_data$AUC_Score)
      y_pos <- y_max + 0.05
      
      # 计算x位置（对应亚群的中心）
      x_pos <- which(unique(plot_data_sub$subclusters) == cluster)
      
      p <- p + geom_text(
        x = x_pos,
        y = y_pos,
        label = sig_label,
        size = 5,
        fontface = "bold"
      )
    }
  }
  
  return(p)
}

# 为每个通路和时间点创建小提琴图
for (pathway in unique(plot_data$Pathway)) {
  for (group in c("4m", "12m")) {
    cat("创建小提琴图:", pathway, "-", group, "\n")
    
    violin_plot <- create_violin_plot(plot_data, pathway, group)
    
    ggsave(
      paste0(aucell_dir, "/Violin_", gsub(" ", "_", pathway), "_", group, ".pdf"),
      violin_plot,
      width = 12,
      height = 8,
      dpi = 300
    )
  }
}

# 创建组合图
create_combined_plots <- function() {
  plot_list <- list()
  
  for (pathway in unique(plot_data$Pathway)) {
    p_4m <- create_violin_plot(plot_data, pathway, "4m") +
      theme(axis.text.x = element_blank(),
            axis.title.x = element_blank())
    
    p_12m <- create_violin_plot(plot_data, pathway, "12m")
    
    combined <- p_4m / p_12m +
      plot_annotation(
        title = paste("AUCell Activity:", pathway, "- WT (left) vs PD (right)"),
        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold"))
      )
    
    plot_list[[pathway]] <- combined
    
    ggsave(
      paste0(aucell_dir, "/Combined_Violin_", gsub(" ", "_", pathway), ".pdf"),
      combined,
      width = 14,
      height = 12,
      dpi = 300
    )
  }
  
  return(plot_list)
}

combined_plots <- create_combined_plots()

cat("AUCell分析完成！结果保存在", aucell_dir, "目录中\n")


# 打印显著的统计结果
significant_results <- stat_results %>%
  dplyr::filter(p_adj_wilcox < 0.05) %>%
  dplyr::arrange(Group, Pathway, p_adj_wilcox)

if (nrow(significant_results) > 0) {
  cat("\n显著差异的结果:\n")
  print(significant_results)
} else {
  cat("\n未发现显著差异\n")
}


# 修改为半小提琴图，WT在左PD在右
library(ggridges)
library(see)  # 用于geom_violinhalf函数

# 如果see包未安装，可以使用以下替代方案
if (!require(see)) {
  install.packages("see")
  library(see)
}

# 修改小提琴图可视化函数
create_half_violin_plot <- function(data, pathway_name, group_name) {
  plot_data_sub <- data %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 获取该组的显著性标记
  sig_data <- stat_results %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 确保Condition因子顺序：WT在左，PD在右
  plot_data_sub$Condition <- factor(plot_data_sub$Condition, levels = c("WT", "PD"))
  
  # 创建组合的Condition_Cluster变量用于分组
  plot_data_sub$Condition_Cluster <- paste(plot_data_sub$Condition, plot_data_sub$subclusters, sep = "_")
  
  p <- ggplot(plot_data_sub, aes(x = subclusters, y = AUC_Score)) +
    # 左半小提琴图 - WT
    geom_violinhalf(
      data = plot_data_sub[plot_data_sub$Condition == "WT", ],
      aes(fill = Condition),
      side = "l",
      scale = "width",
      width = 0.8,
      alpha = 0.7,
      trim = TRUE
    ) +
    # 右半小提琴图 - PD
    geom_violinhalf(
      data = plot_data_sub[plot_data_sub$Condition == "PD", ],
      aes(fill = Condition),
      side = "r",
      scale = "width",
      width = 0.8,
      alpha = 0.7,
      trim = TRUE
    ) +
    # 添加箱线图显示统计信息
    geom_boxplot(
      aes(group = Condition_Cluster, fill = Condition),
      width = 0.3,
      alpha = 0.8,
      outlier.shape = NA,
      position = position_dodge(width = 0)
    ) +
    scale_fill_manual(values = c("WT" = "#00BFC4", "PD" = "#F8766D")) +
    labs(
      title = paste("Pathway Activity:", pathway_name),
      subtitle = paste("Time:", group_name, "- WT (left) vs PD (right)"),
      x = "Microglia Subclusters",
      y = "AUCell Score",
      fill = "Condition"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10),
      legend.position = "right",
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    )
  
  # 添加显著性标记
  for (i in 1:nrow(sig_data)) {
    cluster <- sig_data$Cluster[i]
    sig_label <- sig_data$significance_wilcox[i]
    
    if (sig_label != "ns") {
      # 计算y位置
      y_max <- max(plot_data_sub$AUC_Score[plot_data_sub$subclusters == cluster])
      y_pos <- y_max + 0.05
      
      p <- p + geom_text(
        x = which(unique(plot_data_sub$subclusters) == cluster),
        y = y_pos,
        label = sig_label,
        size = 5,
        fontface = "bold"
      )
    }
  }
  
  return(p)
}

# 如果see包不可用，使用替代方案创建半小提琴图
create_half_violin_alternative <- function(data, pathway_name, group_name) {
  plot_data_sub <- data %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 获取该组的显著性标记
  sig_data <- stat_results %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 确保Condition因子顺序
  plot_data_sub$Condition <- factor(plot_data_sub$Condition, levels = c("WT", "PD"))
  
  # 创建位置偏移
  plot_data_sub <- plot_data_sub %>%
    dplyr::mutate(
      position = as.numeric(factor(subclusters)),
      dodge_pos = ifelse(Condition == "WT", position - 0.2, position + 0.2)
    )
  
  p <- ggplot(plot_data_sub, aes(x = position, y = AUC_Score)) +
    # WT小提琴图（左侧）
    geom_violin(
      data = plot_data_sub[plot_data_sub$Condition == "WT", ],
      aes(fill = Condition, group = interaction(subclusters, Condition)),
      scale = "width",
      width = 0.4,
      alpha = 0.7,
      trim = TRUE,
      position = position_nudge(x = -0.2)
    ) +
    # PD小提琴图（右侧）
    geom_violin(
      data = plot_data_sub[plot_data_sub$Condition == "PD", ],
      aes(fill = Condition, group = interaction(subclusters, Condition)),
      scale = "width",
      width = 0.4,
      alpha = 0.7,
      trim = TRUE,
      position = position_nudge(x = 0.2)
    ) +
    # 添加箱线图
    geom_boxplot(
      aes(fill = Condition, group = interaction(subclusters, Condition)),
      width = 0.15,
      alpha = 0.8,
      outlier.shape = NA,
      position = position_dodge(width = 0.4)
    ) +
    scale_fill_manual(values = c("WT" = "#00BFC4", "PD" = "#F8766D")) +
    scale_x_continuous(
      breaks = unique(as.numeric(factor(plot_data_sub$subclusters))),
      labels = unique(plot_data_sub$subclusters)
    ) +
    labs(
      title = paste("Pathway Activity:", pathway_name),
      subtitle = paste("Time:", group_name, "- WT (left) vs PD (right)"),
      x = "Microglia Subclusters",
      y = "AUCell Score",
      fill = "Condition"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10),
      legend.position = "right",
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    )
  
  # 添加显著性标记
  for (i in 1:nrow(sig_data)) {
    cluster <- sig_data$Cluster[i]
    sig_label <- sig_data$significance_wilcox[i]
    
    if (sig_label != "ns") {
      # 计算y位置
      y_max <- max(plot_data_sub$AUC_Score[plot_data_sub$subclusters == cluster])
      y_pos <- y_max + 0.05
      x_pos <- which(unique(plot_data_sub$subclusters) == cluster)
      
      p <- p + geom_text(
        x = x_pos,
        y = y_pos,
        label = sig_label,
        size = 5,
        fontface = "bold"
      )
    }
  }
  
  return(p)
}

# 使用ggridges包创建半小提琴图（第三种方案）
create_half_violin_ggridges <- function(data, pathway_name, group_name) {
  plot_data_sub <- data %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 获取该组的显著性标记
  sig_data <- stat_results %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 确保Condition因子顺序
  plot_data_sub$Condition <- factor(plot_data_sub$Condition, levels = c("WT", "PD"))
  
  p <- ggplot(plot_data_sub, aes(x = AUC_Score, y = subclusters, fill = Condition)) +
    # 使用geom_density_ridges创建半密度图
    geom_density_ridges(
      aes(height = after_stat(density)),
      scale = 0.9,
      alpha = 0.7,
      panel_scaling = FALSE,
      jittered_points = TRUE,
      position = position_points_jitter(height = 0),
      point_shape = '|', point_size = 1, point_alpha = 0.5
    ) +
    scale_fill_manual(values = c("WT" = "#00BFC4", "PD" = "#F8766D")) +
    labs(
      title = paste("Pathway Activity:", pathway_name),
      subtitle = paste("Time:", group_name),
      x = "AUCell Score",
      y = "Microglia Subclusters",
      fill = "Condition"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      legend.position = "right",
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    )
  
  return(p)
}

# 为每个通路和时间点创建半小提琴图
for (pathway in unique(plot_data$Pathway)) {
  for (group in c("4m", "12m")) {
    cat("创建半小提琴图:", pathway, "-", group, "\n")
    
    # 尝试第一种方法（see包）
    tryCatch({
      violin_plot <- create_half_violin_plot(plot_data, pathway, group)
      
      ggsave(
        paste0(aucell_dir, "/HalfViolin_", gsub(" ", "_", pathway), "_", group, ".pdf"),
        violin_plot,
        width = 12,
        height = 8,
        dpi = 300
      )
    }, error = function(e) {
      cat("第一种方法失败，尝试替代方法...\n")
      # 使用替代方法
      violin_plot <- create_half_violin_alternative(plot_data, pathway, group)
      
      ggsave(
        paste0(aucell_dir, "/HalfViolin_", gsub(" ", "_", pathway), "_", group, ".pdf"),
        violin_plot,
        width = 12,
        height = 8,
        dpi = 300
      )
    })
  }
}

# 创建组合的半小提琴图
create_combined_half_violin_plots <- function() {
  plot_list <- list()
  
  for (pathway in unique(plot_data$Pathway)) {
    tryCatch({
      p_4m <- create_half_violin_plot(plot_data, pathway, "4m") +
        theme(axis.text.x = element_blank(),
              axis.title.x = element_blank())
      
      p_12m <- create_half_violin_plot(plot_data, pathway, "12m")
      
      combined <- p_4m / p_12m +
        plot_annotation(title = paste("AUCell Activity:", pathway, "- WT (left) vs PD (right)"),
                        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold")))
      
      plot_list[[pathway]] <- combined
      
      ggsave(
        paste0(aucell_dir, "/Combined_HalfViolin_", gsub(" ", "_", pathway), ".pdf"),
        combined,
        width = 14,
        height = 12,
        dpi = 300
      )
    }, error = function(e) {
      # 使用替代方法
      p_4m <- create_half_violin_alternative(plot_data, pathway, "4m") +
        theme(axis.text.x = element_blank(),
              axis.title.x = element_blank())
      
      p_12m <- create_half_violin_alternative(plot_data, pathway, "12m")
      
      combined <- p_4m / p_12m +
        plot_annotation(title = paste("AUCell Activity:", pathway, "- WT (left) vs PD (right)"),
                        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold")))
      
      plot_list[[pathway]] <- combined
      
      ggsave(
        paste0(aucell_dir, "/Combined_HalfViolin_", gsub(" ", "_", pathway), ".pdf"),
        combined,
        width = 14,
        height = 12,
        dpi = 300
      )
    })
  }
  
  return(plot_list)
}

# 生成组合图
combined_half_violin_plots <- create_combined_half_violin_plots()

cat("半小提琴图生成完成！\n")



# 2025.10.14 AUCell分析Glucose
library(AUCell)
library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)
library(patchwork)
library(openxlsx)

# 明确指定dplyr的函数
select <- dplyr::select
filter <- dplyr::filter
mutate <- dplyr::mutate
group_by <- dplyr::group_by
summarise <- dplyr::summarise

# 设置输出目录
aucell_dir <- "AUCell_Glucose_Analysis"
if (!dir.exists(aucell_dir)) {
  dir.create(aucell_dir)
}

# 定义感兴趣的Glucose通路
Glucose_pathways <- c(
  "GOBP_GLUCOSE_CATABOLIC_PROCESS",
  "GOBP_GLUCOSE_METABOLIC_PROCESS",
  "GOBP_INTRACELLULAR_GLUCOSE_HOMEOSTASIS",
  "GOBP_POSITIVE_REGULATION_OF_GLUCOSE_METABOLIC_PROCESS",
  "HP_ABNORMAL_GLUCOSE_HOMEOSTASIS"
)

# 获取通路基因集（使用MSigDB）
if (!require(msigdbr)) install.packages("msigdbr")
library(msigdbr)

# 获取小鼠GOBP基因集
msigdb_genesets <- msigdbr(species = "Mus musculus", category = "C5", subcategory = "BP")

# 筛选感兴趣的脂质通路
pathway_genesets <- list()
for (pathway in Glucose_pathways) {
  genes <- msigdb_genesets %>%
    dplyr::filter(gs_name == pathway) %>%
    pull(gene_symbol) %>%
    unique()
  
  if (length(genes) > 5) {  # 确保基因集有足够基因
    pathway_genesets[[pathway]] <- genes
    cat("通路", pathway, "包含", length(genes), "个基因\n")
  }
}

# 检查基因集
print("可用的通路基因集：")
print(names(pathway_genesets))

# 准备表达矩阵
expr_matrix <- GetAssayData(Microglia, assay = "RNA", slot = "data")  # 使用log归一化数据

# 运行AUCell计算通路活性
cat("正在计算AUCell通路活性...\n")

# 设置AUCell参数
aucell_regulon <- AUCell_buildRankings(
  expr_matrix,
  plotStats = FALSE,
  verbose = FALSE
)

# 计算每个通路的AUC值
aucell_results <- AUCell_calcAUC(
  pathway_genesets,
  aucell_regulon,
  aucMaxRank = ceiling(0.05 * nrow(aucell_regulon)),  # 使用前5%的基因
  verbose = FALSE
)

# 提取AUC矩阵
auc_matrix <- getAUC(aucell_results)

# 将AUC分数添加到Seurat对象
for (pathway in rownames(auc_matrix)) {
  pathway_name <- gsub(" ", "_", pathway)
  Microglia[[paste0("AUC_", pathway_name)]] <- auc_matrix[pathway, ]
}

# 修正后的数据准备代码
meta_data <- Microglia@meta.data

# 方法1：使用基础R函数处理数据
plot_data <- meta_data[, c("stim", "subclusters", grep("^AUC_", names(meta_data), value = TRUE))]

# 转换为长格式
plot_data_long <- data.frame()
for (auc_col in grep("^AUC_", names(plot_data), value = TRUE)) {
  temp_df <- data.frame(
    stim = plot_data$stim,
    subclusters = plot_data$subclusters,
    Pathway = gsub("AUC_", "", auc_col),
    AUC_Score = plot_data[[auc_col]]
  )
  plot_data_long <- rbind(plot_data_long, temp_df)
}

# 添加分组信息
plot_data_long$Group <- ifelse(plot_data_long$stim %in% c("Brain_WT_4m", "Brain_PD_4m"), "4m",
                               ifelse(plot_data_long$stim %in% c("Brain_WT_12m", "Brain_PD_12m"), "12m", "Other"))

plot_data_long$Condition <- ifelse(grepl("WT", plot_data_long$stim), "WT",
                                   ifelse(grepl("PD", plot_data_long$stim), "PD", "Other"))

# 过滤数据
plot_data <- plot_data_long[plot_data_long$Group %in% c("4m", "12m") & plot_data_long$Condition %in% c("WT", "PD"), ]

# 统计检验函数
perform_statistical_test <- function(data, pathway_name, cluster_name, group) {
  subset_data <- data %>%
    dplyr::filter(Pathway == pathway_name & subclusters == cluster_name & Group == group)
  
  if (nrow(subset_data) < 3) {
    return(data.frame(
      Pathway = pathway_name,
      Cluster = cluster_name,
      Group = group,
      p_value = NA,
      p_format = "NA",
      method = "Insufficient data"
    ))
  }
  
  wt_scores <- subset_data %>% dplyr::filter(Condition == "WT") %>% dplyr::pull(AUC_Score)
  pd_scores <- subset_data %>% dplyr::filter(Condition == "PD") %>% dplyr::pull(AUC_Score)
  
  # 进行t检验
  t_test <- t.test(pd_scores, wt_scores)
  
  # 也进行Wilcoxon检验作为备选
  wilcox_test <- wilcox.test(pd_scores, wt_scores)
  
  return(data.frame(
    Pathway = pathway_name,
    Cluster = cluster_name,
    Group = group,
    p_value_t = t_test$p.value,
    p_value_wilcox = wilcox_test$p.value,
    mean_diff = mean(pd_scores) - mean(wt_scores),
    mean_WT = mean(wt_scores),
    mean_PD = mean(pd_scores)
  ))
}

# 执行统计检验
stat_results <- data.frame()
for (pathway in unique(plot_data$Pathway)) {
  for (cluster in unique(plot_data$subclusters)) {
    for (group in c("4m", "12m")) {
      result <- perform_statistical_test(plot_data, pathway, cluster, group)
      stat_results <- rbind(stat_results, result)
    }
  }
}

# 调整p值
stat_results <- stat_results %>%
  dplyr::group_by(Group, Pathway) %>%
  dplyr::mutate(
    p_adj_t = p.adjust(p_value_t, method = "BH"),
    p_adj_wilcox = p.adjust(p_value_wilcox, method = "BH"),
    significance_t = dplyr::case_when(
      p_adj_t < 0.001 ~ "***",
      p_adj_t < 0.01 ~ "**",
      p_adj_t < 0.05 ~ "*",
      TRUE ~ "ns"
    ),
    significance_wilcox = dplyr::case_when(
      p_adj_wilcox < 0.001 ~ "***",
      p_adj_wilcox < 0.01 ~ "**",
      p_adj_wilcox < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

# 保存统计结果
write.xlsx(stat_results,
           file = paste0(aucell_dir, "/AUCell_Glucose_Statistical_Results.xlsx"),
           overwrite = TRUE)


# 修改小提琴图可视化函数 - WT在左，PD在右
create_violin_plot <- function(data, pathway_name, group_name) {
  plot_data_sub <- data %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 获取该组的显著性标记
  sig_data <- stat_results %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 确保Condition因子顺序：WT在左，PD在右
  plot_data_sub$Condition <- factor(plot_data_sub$Condition, levels = c("WT", "PD"))
  
  # 创建组合的Condition_Cluster变量用于分组
  plot_data_sub$Condition_Cluster <- paste(plot_data_sub$Condition, plot_data_sub$subclusters, sep = "_")
  
  p <- ggplot(plot_data_sub, aes(x = subclusters, y = AUC_Score, fill = Condition)) +
    geom_violin(
      aes(fill = Condition),
      scale = "width", 
      width = 0.8, 
      alpha = 0.7, 
      trim = TRUE,
      position = position_dodge(width = 0.8)  # 添加位置偏移
    ) +
    geom_boxplot(
      aes(fill = Condition),
      width = 0.2, 
      alpha = 0.8, 
      outlier.shape = NA,
      position = position_dodge(width = 0.8)  # 与violin保持一致的位置偏移
    ) +
    scale_fill_manual(
      values = c("WT" = "#00BFC4", "PD" = "#F8766D"),
      breaks = c("WT", "PD")  # 明确指定顺序
    ) +
    labs(
      title = paste("Pathway Activity:", pathway_name),
      subtitle = paste("Time:", group_name, "- WT (left) vs PD (right)"),
      x = "Microglia Subclusters",
      y = "AUCell Score",
      fill = "Condition"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10),
      legend.position = "right",
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    )
  
  # 添加显著性标记
  for (i in 1:nrow(sig_data)) {
    cluster <- sig_data$Cluster[i]
    sig_label <- sig_data$significance_wilcox[i]
    
    if (sig_label != "ns") {
      # 计算y位置
      cluster_data <- plot_data_sub[plot_data_sub$subclusters == cluster, ]
      y_max <- max(cluster_data$AUC_Score)
      y_pos <- y_max + 0.05
      
      # 计算x位置（对应亚群的中心）
      x_pos <- which(unique(plot_data_sub$subclusters) == cluster)
      
      p <- p + geom_text(
        x = x_pos,
        y = y_pos,
        label = sig_label,
        size = 5,
        fontface = "bold"
      )
    }
  }
  
  return(p)
}

# 为每个通路和时间点创建小提琴图
for (pathway in unique(plot_data$Pathway)) {
  for (group in c("4m", "12m")) {
    cat("创建小提琴图:", pathway, "-", group, "\n")
    
    violin_plot <- create_violin_plot(plot_data, pathway, group)
    
    ggsave(
      paste0(aucell_dir, "/Violin_", gsub(" ", "_", pathway), "_", group, ".pdf"),
      violin_plot,
      width = 12,
      height = 8,
      dpi = 300
    )
  }
}

# 创建组合图
create_combined_plots <- function() {
  plot_list <- list()
  
  for (pathway in unique(plot_data$Pathway)) {
    p_4m <- create_violin_plot(plot_data, pathway, "4m") +
      theme(axis.text.x = element_blank(),
            axis.title.x = element_blank())
    
    p_12m <- create_violin_plot(plot_data, pathway, "12m")
    
    combined <- p_4m / p_12m +
      plot_annotation(
        title = paste("AUCell Activity:", pathway, "- WT (left) vs PD (right)"),
        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold"))
      )
    
    plot_list[[pathway]] <- combined
    
    ggsave(
      paste0(aucell_dir, "/Combined_Violin_", gsub(" ", "_", pathway), ".pdf"),
      combined,
      width = 14,
      height = 12,
      dpi = 300
    )
  }
  
  return(plot_list)
}

combined_plots <- create_combined_plots()

cat("AUCell分析完成！结果保存在", aucell_dir, "目录中\n")



# 2025.10.14 AUCell分析Glycolysis
library(AUCell)
library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)
library(patchwork)
library(openxlsx)

# 明确指定dplyr的函数
select <- dplyr::select
filter <- dplyr::filter
mutate <- dplyr::mutate
group_by <- dplyr::group_by
summarise <- dplyr::summarise

# 设置输出目录
aucell_dir <- "AUCell_Glycolysis_Analysis"
if (!dir.exists(aucell_dir)) {
  dir.create(aucell_dir)
}

# 定义感兴趣的Glycolysis通路
Glycolysis_pathways <- c(
  "HALLMARK_GLYCOLYSIS",
  "REACTOME_GLYCOLYSIS",
  "BIOCARTA_GLYCOLYSIS_PATHWAY",
  "KEGG_GLYCOLYSIS_GLUCONEOGENESIS", 
  "GOBP_GLYCOLYTIC_PROCESS_THROUGH_FRUCTOSE_6_PHOSPHATE",
  "GOBP_GLYCOLYTIC_PROCESS_THROUGH_GLUCOSE_6_PHOSPHATE",
  "GOBP_REGULATION_OF_GLYCOLYTIC_PROCESS",
  "GOBP_OXIDATIVE_PHOSPHORYLATION",
  "GOBP_REGULATION_OF_OXIDATIVE_PHOSPHORYLATION",
  "GOBP_RESPONSE_TO_OXIDATIVE_STRESS",
  "KEGG_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "WP_OXIDATIVE_PHOSPHORYLATION"
)

# 获取通路基因集（使用MSigDB）
if (!require(msigdbr)) install.packages("msigdbr")
library(msigdbr)

# 获取小鼠GOBP基因集
msigdb_genesets <- msigdbr(species = "Mus musculus", category = "C5", subcategory = "BP")

# 筛选感兴趣的脂质通路
pathway_genesets <- list()
for (pathway in Glycolysis_pathways) {
  genes <- msigdb_genesets %>%
    dplyr::filter(gs_name == pathway) %>%
    pull(gene_symbol) %>%
    unique()
  
  if (length(genes) > 5) {  # 确保基因集有足够基因
    pathway_genesets[[pathway]] <- genes
    cat("通路", pathway, "包含", length(genes), "个基因\n")
  }
}

# 检查基因集
print("可用的通路基因集：")
print(names(pathway_genesets))

# 准备表达矩阵
expr_matrix <- GetAssayData(Microglia, assay = "RNA", slot = "data")  # 使用log归一化数据

# 运行AUCell计算通路活性
cat("正在计算AUCell通路活性...\n")

# 设置AUCell参数
aucell_regulon <- AUCell_buildRankings(
  expr_matrix,
  plotStats = FALSE,
  verbose = FALSE
)

# 计算每个通路的AUC值
aucell_results <- AUCell_calcAUC(
  pathway_genesets,
  aucell_regulon,
  aucMaxRank = ceiling(0.05 * nrow(aucell_regulon)),  # 使用前5%的基因
  verbose = FALSE
)

# 提取AUC矩阵
auc_matrix <- getAUC(aucell_results)

# 将AUC分数添加到Seurat对象
for (pathway in rownames(auc_matrix)) {
  pathway_name <- gsub(" ", "_", pathway)
  Microglia[[paste0("AUC_", pathway_name)]] <- auc_matrix[pathway, ]
}

# 修正后的数据准备代码
meta_data <- Microglia@meta.data

# 方法1：使用基础R函数处理数据
plot_data <- meta_data[, c("stim", "subclusters", grep("^AUC_", names(meta_data), value = TRUE))]

# 转换为长格式
plot_data_long <- data.frame()
for (auc_col in grep("^AUC_", names(plot_data), value = TRUE)) {
  temp_df <- data.frame(
    stim = plot_data$stim,
    subclusters = plot_data$subclusters,
    Pathway = gsub("AUC_", "", auc_col),
    AUC_Score = plot_data[[auc_col]]
  )
  plot_data_long <- rbind(plot_data_long, temp_df)
}

# 添加分组信息
plot_data_long$Group <- ifelse(plot_data_long$stim %in% c("Brain_WT_4m", "Brain_PD_4m"), "4m",
                               ifelse(plot_data_long$stim %in% c("Brain_WT_12m", "Brain_PD_12m"), "12m", "Other"))

plot_data_long$Condition <- ifelse(grepl("WT", plot_data_long$stim), "WT",
                                   ifelse(grepl("PD", plot_data_long$stim), "PD", "Other"))

# 过滤数据
plot_data <- plot_data_long[plot_data_long$Group %in% c("4m", "12m") & plot_data_long$Condition %in% c("WT", "PD"), ]

# 统计检验函数
perform_statistical_test <- function(data, pathway_name, cluster_name, group) {
  subset_data <- data %>%
    dplyr::filter(Pathway == pathway_name & subclusters == cluster_name & Group == group)
  
  if (nrow(subset_data) < 3) {
    return(data.frame(
      Pathway = pathway_name,
      Cluster = cluster_name,
      Group = group,
      p_value = NA,
      p_format = "NA",
      method = "Insufficient data"
    ))
  }
  
  wt_scores <- subset_data %>% dplyr::filter(Condition == "WT") %>% dplyr::pull(AUC_Score)
  pd_scores <- subset_data %>% dplyr::filter(Condition == "PD") %>% dplyr::pull(AUC_Score)
  
  # 进行t检验
  t_test <- t.test(pd_scores, wt_scores)
  
  # 也进行Wilcoxon检验作为备选
  wilcox_test <- wilcox.test(pd_scores, wt_scores)
  
  return(data.frame(
    Pathway = pathway_name,
    Cluster = cluster_name,
    Group = group,
    p_value_t = t_test$p.value,
    p_value_wilcox = wilcox_test$p.value,
    mean_diff = mean(pd_scores) - mean(wt_scores),
    mean_WT = mean(wt_scores),
    mean_PD = mean(pd_scores)
  ))
}

# 执行统计检验
stat_results <- data.frame()
for (pathway in unique(plot_data$Pathway)) {
  for (cluster in unique(plot_data$subclusters)) {
    for (group in c("4m", "12m")) {
      result <- perform_statistical_test(plot_data, pathway, cluster, group)
      stat_results <- rbind(stat_results, result)
    }
  }
}

# 调整p值
stat_results <- stat_results %>%
  dplyr::group_by(Group, Pathway) %>%
  dplyr::mutate(
    p_adj_t = p.adjust(p_value_t, method = "BH"),
    p_adj_wilcox = p.adjust(p_value_wilcox, method = "BH"),
    significance_t = dplyr::case_when(
      p_adj_t < 0.001 ~ "***",
      p_adj_t < 0.01 ~ "**",
      p_adj_t < 0.05 ~ "*",
      TRUE ~ "ns"
    ),
    significance_wilcox = dplyr::case_when(
      p_adj_wilcox < 0.001 ~ "***",
      p_adj_wilcox < 0.01 ~ "**",
      p_adj_wilcox < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

# 保存统计结果
write.xlsx(stat_results,
           file = paste0(aucell_dir, "/AUCell_Glycolysis_Statistical_Results.xlsx"),
           overwrite = TRUE)


# 修改小提琴图可视化函数 - WT在左，PD在右
create_violin_plot <- function(data, pathway_name, group_name) {
  plot_data_sub <- data %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 获取该组的显著性标记
  sig_data <- stat_results %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 确保Condition因子顺序：WT在左，PD在右
  plot_data_sub$Condition <- factor(plot_data_sub$Condition, levels = c("WT", "PD"))
  
  # 创建组合的Condition_Cluster变量用于分组
  plot_data_sub$Condition_Cluster <- paste(plot_data_sub$Condition, plot_data_sub$subclusters, sep = "_")
  
  p <- ggplot(plot_data_sub, aes(x = subclusters, y = AUC_Score, fill = Condition)) +
    geom_violin(
      aes(fill = Condition),
      scale = "width", 
      width = 0.8, 
      alpha = 0.7, 
      trim = TRUE,
      position = position_dodge(width = 0.8)  # 添加位置偏移
    ) +
    geom_boxplot(
      aes(fill = Condition),
      width = 0.2, 
      alpha = 0.8, 
      outlier.shape = NA,
      position = position_dodge(width = 0.8)  # 与violin保持一致的位置偏移
    ) +
    scale_fill_manual(
      values = c("WT" = "#00BFC4", "PD" = "#F8766D"),
      breaks = c("WT", "PD")  # 明确指定顺序
    ) +
    labs(
      title = paste("Pathway Activity:", pathway_name),
      subtitle = paste("Time:", group_name, "- WT (left) vs PD (right)"),
      x = "Microglia Subclusters",
      y = "AUCell Score",
      fill = "Condition"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10),
      legend.position = "right",
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    )
  
  # 添加显著性标记
  for (i in 1:nrow(sig_data)) {
    cluster <- sig_data$Cluster[i]
    sig_label <- sig_data$significance_wilcox[i]
    
    if (sig_label != "ns") {
      # 计算y位置
      cluster_data <- plot_data_sub[plot_data_sub$subclusters == cluster, ]
      y_max <- max(cluster_data$AUC_Score)
      y_pos <- y_max + 0.05
      
      # 计算x位置（对应亚群的中心）
      x_pos <- which(unique(plot_data_sub$subclusters) == cluster)
      
      p <- p + geom_text(
        x = x_pos,
        y = y_pos,
        label = sig_label,
        size = 5,
        fontface = "bold"
      )
    }
  }
  
  return(p)
}

# 为每个通路和时间点创建小提琴图
for (pathway in unique(plot_data$Pathway)) {
  for (group in c("4m", "12m")) {
    cat("创建小提琴图:", pathway, "-", group, "\n")
    
    violin_plot <- create_violin_plot(plot_data, pathway, group)
    
    ggsave(
      paste0(aucell_dir, "/Violin_", gsub(" ", "_", pathway), "_", group, ".pdf"),
      violin_plot,
      width = 12,
      height = 8,
      dpi = 300
    )
  }
}

# 创建组合图
create_combined_plots <- function() {
  plot_list <- list()
  
  for (pathway in unique(plot_data$Pathway)) {
    p_4m <- create_violin_plot(plot_data, pathway, "4m") +
      theme(axis.text.x = element_blank(),
            axis.title.x = element_blank())
    
    p_12m <- create_violin_plot(plot_data, pathway, "12m")
    
    combined <- p_4m / p_12m +
      plot_annotation(
        title = paste("AUCell Activity:", pathway, "- WT (left) vs PD (right)"),
        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold"))
      )
    
    plot_list[[pathway]] <- combined
    
    ggsave(
      paste0(aucell_dir, "/Combined_Violin_", gsub(" ", "_", pathway), ".pdf"),
      combined,
      width = 14,
      height = 12,
      dpi = 300
    )
  }
  
  return(plot_list)
}

combined_plots <- create_combined_plots()

cat("AUCell分析完成！结果保存在", aucell_dir, "目录中\n")



# 2025.10.14 AUCell分析Amino_acids
library(AUCell)
library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)
library(patchwork)
library(openxlsx)

# 明确指定dplyr的函数
select <- dplyr::select
filter <- dplyr::filter
mutate <- dplyr::mutate
group_by <- dplyr::group_by
summarise <- dplyr::summarise

# 设置输出目录
aucell_dir <- "AUCell_Amino_acids_Analysis"
if (!dir.exists(aucell_dir)) {
  dir.create(aucell_dir)
}

# 定义感兴趣的Amino_acids通路
Amino_acids_pathways <- c(
  "GOBP_GLUTAMINE_FAMILY_AMINO_ACID_BIOSYNTHETIC_PROCESS",
  "GOBP_GLUTAMINE_FAMILY_AMINO_ACID_CATABOLIC_PROCESS",
  "GOBP_GLUTAMINE_FAMILY_AMINO_ACID_METABOLIC_PROCESS",
  "GOBP_GLUTAMINE_METABOLIC_PROCESS",
  "GOBP_GLUTAMINE_TRANSPORT",
  "GOBP_L_GLUTAMINE_IMPORT_ACROSS_PLASMA_MEMBRANE",
  "GOBP_AMINO_ACID_BIOSYNTHETIC_PROCESS",
  "GOBP_AMINO_ACID_METABOLIC_PROCESS",
  "GOBP_AMINO_ACID_CATABOLIC_PROCESS",
  "GOBP_AMINO_ACID_IMPORT_ACROSS_PLASMA_MEMBRANE"
)

# 获取通路基因集（使用MSigDB）
if (!require(msigdbr)) install.packages("msigdbr")
library(msigdbr)

# 获取小鼠GOBP基因集
msigdb_genesets <- msigdbr(species = "Mus musculus", category = "C5", subcategory = "BP")

# 筛选感兴趣的Amino_acids通路
pathway_genesets <- list()
for (pathway in Amino_acids_pathways) {
  genes <- msigdb_genesets %>%
    dplyr::filter(gs_name == pathway) %>%
    pull(gene_symbol) %>%
    unique()
  
  if (length(genes) > 5) {  # 确保基因集有足够基因
    pathway_genesets[[pathway]] <- genes
    cat("通路", pathway, "包含", length(genes), "个基因\n")
  }
}

# 检查基因集
print("可用的通路基因集：")
print(names(pathway_genesets))

# 准备表达矩阵
expr_matrix <- GetAssayData(Microglia, assay = "RNA", slot = "data")  # 使用log归一化数据

# 运行AUCell计算通路活性
cat("正在计算AUCell通路活性...\n")

# 设置AUCell参数
aucell_regulon <- AUCell_buildRankings(
  expr_matrix,
  plotStats = FALSE,
  verbose = FALSE
)

# 计算每个通路的AUC值
aucell_results <- AUCell_calcAUC(
  pathway_genesets,
  aucell_regulon,
  aucMaxRank = ceiling(0.05 * nrow(aucell_regulon)),  # 使用前5%的基因
  verbose = FALSE
)

# 提取AUC矩阵
auc_matrix <- getAUC(aucell_results)

# 将AUC分数添加到Seurat对象
for (pathway in rownames(auc_matrix)) {
  pathway_name <- gsub(" ", "_", pathway)
  Microglia[[paste0("AUC_", pathway_name)]] <- auc_matrix[pathway, ]
}

# 修正后的数据准备代码
meta_data <- Microglia@meta.data

# 方法1：使用基础R函数处理数据
plot_data <- meta_data[, c("stim", "subclusters", grep("^AUC_", names(meta_data), value = TRUE))]

# 转换为长格式
plot_data_long <- data.frame()
for (auc_col in grep("^AUC_", names(plot_data), value = TRUE)) {
  temp_df <- data.frame(
    stim = plot_data$stim,
    subclusters = plot_data$subclusters,
    Pathway = gsub("AUC_", "", auc_col),
    AUC_Score = plot_data[[auc_col]]
  )
  plot_data_long <- rbind(plot_data_long, temp_df)
}

# 添加分组信息
plot_data_long$Group <- ifelse(plot_data_long$stim %in% c("Brain_WT_4m", "Brain_PD_4m"), "4m",
                               ifelse(plot_data_long$stim %in% c("Brain_WT_12m", "Brain_PD_12m"), "12m", "Other"))

plot_data_long$Condition <- ifelse(grepl("WT", plot_data_long$stim), "WT",
                                   ifelse(grepl("PD", plot_data_long$stim), "PD", "Other"))

# 过滤数据
plot_data <- plot_data_long[plot_data_long$Group %in% c("4m", "12m") & plot_data_long$Condition %in% c("WT", "PD"), ]

# 统计检验函数
perform_statistical_test <- function(data, pathway_name, cluster_name, group) {
  subset_data <- data %>%
    dplyr::filter(Pathway == pathway_name & subclusters == cluster_name & Group == group)
  
  if (nrow(subset_data) < 3) {
    return(data.frame(
      Pathway = pathway_name,
      Cluster = cluster_name,
      Group = group,
      p_value = NA,
      p_format = "NA",
      method = "Insufficient data"
    ))
  }
  
  wt_scores <- subset_data %>% dplyr::filter(Condition == "WT") %>% dplyr::pull(AUC_Score)
  pd_scores <- subset_data %>% dplyr::filter(Condition == "PD") %>% dplyr::pull(AUC_Score)
  
  # 进行t检验
  t_test <- t.test(pd_scores, wt_scores)
  
  # 也进行Wilcoxon检验作为备选
  wilcox_test <- wilcox.test(pd_scores, wt_scores)
  
  return(data.frame(
    Pathway = pathway_name,
    Cluster = cluster_name,
    Group = group,
    p_value_t = t_test$p.value,
    p_value_wilcox = wilcox_test$p.value,
    mean_diff = mean(pd_scores) - mean(wt_scores),
    mean_WT = mean(wt_scores),
    mean_PD = mean(pd_scores)
  ))
}

# 执行统计检验
stat_results <- data.frame()
for (pathway in unique(plot_data$Pathway)) {
  for (cluster in unique(plot_data$subclusters)) {
    for (group in c("4m", "12m")) {
      result <- perform_statistical_test(plot_data, pathway, cluster, group)
      stat_results <- rbind(stat_results, result)
    }
  }
}

# 调整p值
stat_results <- stat_results %>%
  dplyr::group_by(Group, Pathway) %>%
  dplyr::mutate(
    p_adj_t = p.adjust(p_value_t, method = "BH"),
    p_adj_wilcox = p.adjust(p_value_wilcox, method = "BH"),
    significance_t = dplyr::case_when(
      p_adj_t < 0.001 ~ "***",
      p_adj_t < 0.01 ~ "**",
      p_adj_t < 0.05 ~ "*",
      TRUE ~ "ns"
    ),
    significance_wilcox = dplyr::case_when(
      p_adj_wilcox < 0.001 ~ "***",
      p_adj_wilcox < 0.01 ~ "**",
      p_adj_wilcox < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

# 保存统计结果
write.xlsx(stat_results,
           file = paste0(aucell_dir, "/AUCell_Amino_acids_Statistical_Results.xlsx"),
           overwrite = TRUE)


# 修改小提琴图可视化函数 - WT在左，PD在右
create_violin_plot <- function(data, pathway_name, group_name) {
  plot_data_sub <- data %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 获取该组的显著性标记
  sig_data <- stat_results %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 确保Condition因子顺序：WT在左，PD在右
  plot_data_sub$Condition <- factor(plot_data_sub$Condition, levels = c("WT", "PD"))
  
  # 创建组合的Condition_Cluster变量用于分组
  plot_data_sub$Condition_Cluster <- paste(plot_data_sub$Condition, plot_data_sub$subclusters, sep = "_")
  
  p <- ggplot(plot_data_sub, aes(x = subclusters, y = AUC_Score, fill = Condition)) +
    geom_violin(
      aes(fill = Condition),
      scale = "width", 
      width = 0.8, 
      alpha = 0.7, 
      trim = TRUE,
      position = position_dodge(width = 0.8)  # 添加位置偏移
    ) +
    geom_boxplot(
      aes(fill = Condition),
      width = 0.2, 
      alpha = 0.8, 
      outlier.shape = NA,
      position = position_dodge(width = 0.8)  # 与violin保持一致的位置偏移
    ) +
    scale_fill_manual(
      values = c("WT" = "#00BFC4", "PD" = "#F8766D"),
      breaks = c("WT", "PD")  # 明确指定顺序
    ) +
    labs(
      title = paste("Pathway Activity:", pathway_name),
      subtitle = paste("Time:", group_name, "- WT (left) vs PD (right)"),
      x = "Microglia Subclusters",
      y = "AUCell Score",
      fill = "Condition"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10),
      legend.position = "right",
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    )
  
  # 添加显著性标记
  for (i in 1:nrow(sig_data)) {
    cluster <- sig_data$Cluster[i]
    sig_label <- sig_data$significance_wilcox[i]
    
    if (sig_label != "ns") {
      # 计算y位置
      cluster_data <- plot_data_sub[plot_data_sub$subclusters == cluster, ]
      y_max <- max(cluster_data$AUC_Score)
      y_pos <- y_max + 0.05
      
      # 计算x位置（对应亚群的中心）
      x_pos <- which(unique(plot_data_sub$subclusters) == cluster)
      
      p <- p + geom_text(
        x = x_pos,
        y = y_pos,
        label = sig_label,
        size = 5,
        fontface = "bold"
      )
    }
  }
  
  return(p)
}

# 为每个通路和时间点创建小提琴图
for (pathway in unique(plot_data$Pathway)) {
  for (group in c("4m", "12m")) {
    cat("创建小提琴图:", pathway, "-", group, "\n")
    
    violin_plot <- create_violin_plot(plot_data, pathway, group)
    
    ggsave(
      paste0(aucell_dir, "/Violin_", gsub(" ", "_", pathway), "_", group, ".pdf"),
      violin_plot,
      width = 12,
      height = 8,
      dpi = 300
    )
  }
}

# 创建组合图
create_combined_plots <- function() {
  plot_list <- list()
  
  for (pathway in unique(plot_data$Pathway)) {
    p_4m <- create_violin_plot(plot_data, pathway, "4m") +
      theme(axis.text.x = element_blank(),
            axis.title.x = element_blank())
    
    p_12m <- create_violin_plot(plot_data, pathway, "12m")
    
    combined <- p_4m / p_12m +
      plot_annotation(
        title = paste("AUCell Activity:", pathway, "- WT (left) vs PD (right)"),
        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold"))
      )
    
    plot_list[[pathway]] <- combined
    
    ggsave(
      paste0(aucell_dir, "/Combined_Violin_", gsub(" ", "_", pathway), ".pdf"),
      combined,
      width = 14,
      height = 12,
      dpi = 300
    )
  }
  
  return(plot_list)
}

combined_plots <- create_combined_plots()

cat("AUCell分析完成！结果保存在", aucell_dir, "目录中\n")


save(Microglia, file="Microglia_Aucell.Rdata")



# 2025.10.14 AUCell分析Interferon
library(AUCell)
library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)
library(patchwork)
library(openxlsx)

# 明确指定dplyr的函数
select <- dplyr::select
filter <- dplyr::filter
mutate <- dplyr::mutate
group_by <- dplyr::group_by
summarise <- dplyr::summarise

# 设置输出目录
aucell_dir <- "AUCell_Interferon_Analysis"
if (!dir.exists(aucell_dir)) {
  dir.create(aucell_dir)
}

# 定义感兴趣的干扰素通路
interferon_pathways <- c(
  "GOBP_RESPONSE_TO_TYPE_I_INTERFERON",
  "GOBP_RESPONSE_TO_INTERFERON_ALPHA",
  "GOBP_RESPONSE_TO_INTERFERON_BETA",
  "GOBP_RESPONSE_TO_TYPE_II_INTERFERON", 
  "GOBP_INTERFERON_MEDIATED_SIGNALING_PATHWAY",
  "GOBP_TYPE_II_INTERFERON_MEDIATED_SIGNALING_PATHWAY"
)

# 获取通路基因集（使用MSigDB）
if (!require(msigdbr)) install.packages("msigdbr")
library(msigdbr)

# 获取小鼠GOBP基因集
msigdb_genesets <- msigdbr(species = "Mus musculus", category = "C5", subcategory = "BP")

# 筛选感兴趣的干扰素通路
pathway_genesets <- list()
for (pathway in interferon_pathways) {
  genes <- msigdb_genesets %>%
    dplyr::filter(gs_name == pathway) %>%
    pull(gene_symbol) %>%
    unique()
  
  if (length(genes) > 5) {  # 确保基因集有足够基因
    pathway_genesets[[pathway]] <- genes
    cat("通路", pathway, "包含", length(genes), "个基因\n")
  }
}

# 检查基因集
print("可用的通路基因集：")
print(names(pathway_genesets))

# 准备表达矩阵
expr_matrix <- GetAssayData(Microglia, assay = "RNA", slot = "data")  # 使用log归一化数据

# 运行AUCell计算通路活性
cat("正在计算AUCell通路活性...\n")

# 设置AUCell参数
aucell_regulon <- AUCell_buildRankings(
  expr_matrix,
  plotStats = FALSE,
  verbose = FALSE
)

# 计算每个通路的AUC值
aucell_results <- AUCell_calcAUC(
  pathway_genesets,
  aucell_regulon,
  aucMaxRank = ceiling(0.05 * nrow(aucell_regulon)),  # 使用前5%的基因
  verbose = FALSE
)

# 提取AUC矩阵
auc_matrix <- getAUC(aucell_results)

# 将AUC分数添加到Seurat对象
for (pathway in rownames(auc_matrix)) {
  pathway_name <- gsub(" ", "_", pathway)
  Microglia[[paste0("AUC_", pathway_name)]] <- auc_matrix[pathway, ]
}

# 修正后的数据准备代码
meta_data <- Microglia@meta.data

# 方法1：使用基础R函数处理数据
plot_data <- meta_data[, c("stim", "subclusters", grep("^AUC_", names(meta_data), value = TRUE))]

# 转换为长格式
plot_data_long <- data.frame()
for (auc_col in grep("^AUC_", names(plot_data), value = TRUE)) {
  temp_df <- data.frame(
    stim = plot_data$stim,
    subclusters = plot_data$subclusters,
    Pathway = gsub("AUC_", "", auc_col),
    AUC_Score = plot_data[[auc_col]]
  )
  plot_data_long <- rbind(plot_data_long, temp_df)
}

# 添加分组信息
plot_data_long$Group <- ifelse(plot_data_long$stim %in% c("Brain_WT_4m", "Brain_PD_4m"), "4m",
                               ifelse(plot_data_long$stim %in% c("Brain_WT_12m", "Brain_PD_12m"), "12m", "Other"))

plot_data_long$Condition <- ifelse(grepl("WT", plot_data_long$stim), "WT",
                                   ifelse(grepl("PD", plot_data_long$stim), "PD", "Other"))

# 过滤数据
plot_data <- plot_data_long[plot_data_long$Group %in% c("4m", "12m") & plot_data_long$Condition %in% c("WT", "PD"), ]

# 统计检验函数
perform_statistical_test <- function(data, pathway_name, cluster_name, group) {
  subset_data <- data %>%
    dplyr::filter(Pathway == pathway_name & subclusters == cluster_name & Group == group)
  
  if (nrow(subset_data) < 3) {
    return(data.frame(
      Pathway = pathway_name,
      Cluster = cluster_name,
      Group = group,
      p_value = NA,
      p_format = "NA",
      method = "Insufficient data"
    ))
  }
  
  wt_scores <- subset_data %>% dplyr::filter(Condition == "WT") %>% dplyr::pull(AUC_Score)
  pd_scores <- subset_data %>% dplyr::filter(Condition == "PD") %>% dplyr::pull(AUC_Score)
  
  # 进行t检验
  t_test <- t.test(pd_scores, wt_scores)
  
  # 也进行Wilcoxon检验作为备选
  wilcox_test <- wilcox.test(pd_scores, wt_scores)
  
  return(data.frame(
    Pathway = pathway_name,
    Cluster = cluster_name,
    Group = group,
    p_value_t = t_test$p.value,
    p_value_wilcox = wilcox_test$p.value,
    mean_diff = mean(pd_scores) - mean(wt_scores),
    mean_WT = mean(wt_scores),
    mean_PD = mean(pd_scores)
  ))
}

# 执行统计检验
stat_results <- data.frame()
for (pathway in unique(plot_data$Pathway)) {
  for (cluster in unique(plot_data$subclusters)) {
    for (group in c("4m", "12m")) {
      result <- perform_statistical_test(plot_data, pathway, cluster, group)
      stat_results <- rbind(stat_results, result)
    }
  }
}

# 调整p值
stat_results <- stat_results %>%
  dplyr::group_by(Group, Pathway) %>%
  dplyr::mutate(
    p_adj_t = p.adjust(p_value_t, method = "BH"),
    p_adj_wilcox = p.adjust(p_value_wilcox, method = "BH"),
    significance_t = dplyr::case_when(
      p_adj_t < 0.001 ~ "***",
      p_adj_t < 0.01 ~ "**",
      p_adj_t < 0.05 ~ "*",
      TRUE ~ "ns"
    ),
    significance_wilcox = dplyr::case_when(
      p_adj_wilcox < 0.001 ~ "***",
      p_adj_wilcox < 0.01 ~ "**",
      p_adj_wilcox < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

# 保存统计结果
write.xlsx(stat_results,
           file = paste0(aucell_dir, "/AUCell_Interferon_Statistical_Results.xlsx"),
           overwrite = TRUE)

# 修改小提琴图可视化函数 - WT在左，PD在右
create_violin_plot <- function(data, pathway_name, group_name) {
  plot_data_sub <- data %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 获取该组的显著性标记
  sig_data <- stat_results %>%
    dplyr::filter(Pathway == pathway_name & Group == group_name)
  
  # 确保Condition因子顺序：WT在左，PD在右
  plot_data_sub$Condition <- factor(plot_data_sub$Condition, levels = c("WT", "PD"))
  
  # 创建组合的Condition_Cluster变量用于分组
  plot_data_sub$Condition_Cluster <- paste(plot_data_sub$Condition, plot_data_sub$subclusters, sep = "_")
  
  p <- ggplot(plot_data_sub, aes(x = subclusters, y = AUC_Score, fill = Condition)) +
    geom_violin(
      aes(fill = Condition),
      scale = "width", 
      width = 0.8, 
      alpha = 0.7, 
      trim = TRUE,
      position = position_dodge(width = 0.8)  # 添加位置偏移
    ) +
    geom_boxplot(
      aes(fill = Condition),
      width = 0.2, 
      alpha = 0.8, 
      outlier.shape = NA,
      position = position_dodge(width = 0.8)  # 与violin保持一致的位置偏移
    ) +
    scale_fill_manual(
      values = c("WT" = "#00BFC4", "PD" = "#F8766D"),
      breaks = c("WT", "PD")  # 明确指定顺序
    ) +
    labs(
      title = paste("Pathway Activity:", pathway_name),
      subtitle = paste("Time:", group_name, "- WT (left) vs PD (right)"),
      x = "Microglia Subclusters",
      y = "AUCell Score",
      fill = "Condition"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10),
      legend.position = "right",
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    )
  
  # 添加显著性标记
  for (i in 1:nrow(sig_data)) {
    cluster <- sig_data$Cluster[i]
    sig_label <- sig_data$significance_wilcox[i]
    
    if (sig_label != "ns") {
      # 计算y位置
      cluster_data <- plot_data_sub[plot_data_sub$subclusters == cluster, ]
      y_max <- max(cluster_data$AUC_Score)
      y_pos <- y_max + 0.05
      
      # 计算x位置（对应亚群的中心）
      x_pos <- which(unique(plot_data_sub$subclusters) == cluster)
      
      p <- p + geom_text(
        x = x_pos,
        y = y_pos,
        label = sig_label,
        size = 5,
        fontface = "bold"
      )
    }
  }
  
  return(p)
}

# 为每个通路和时间点创建小提琴图
for (pathway in unique(plot_data$Pathway)) {
  for (group in c("4m", "12m")) {
    cat("创建小提琴图:", pathway, "-", group, "\n")
    
    violin_plot <- create_violin_plot(plot_data, pathway, group)
    
    ggsave(
      paste0(aucell_dir, "/Violin_", gsub(" ", "_", pathway), "_", group, ".pdf"),
      violin_plot,
      width = 12,
      height = 8,
      dpi = 300
    )
  }
}

# 创建组合图
create_combined_plots <- function() {
  plot_list <- list()
  
  for (pathway in unique(plot_data$Pathway)) {
    p_4m <- create_violin_plot(plot_data, pathway, "4m") +
      theme(axis.text.x = element_blank(),
            axis.title.x = element_blank())
    
    p_12m <- create_violin_plot(plot_data, pathway, "12m")
    
    combined <- p_4m / p_12m +
      plot_annotation(
        title = paste("AUCell Activity:", pathway, "- WT (left) vs PD (right)"),
        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold"))
      )
    
    plot_list[[pathway]] <- combined
    
    ggsave(
      paste0(aucell_dir, "/Combined_Violin_", gsub(" ", "_", pathway), ".pdf"),
      combined,
      width = 14,
      height = 12,
      dpi = 300
    )
  }
  
  return(plot_list)
}

combined_plots <- create_combined_plots()

save(Microglia, file="Microglia_All_Aucell.Rdata")

cat("AUCell分析完成！结果保存在", aucell_dir, "目录中\n")
