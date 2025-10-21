################################################
### 作者：Leo
### 更新时间：2023-02-06
### 微信公众号:Leo的生信笔记
### Github: https://github.com/liujialeo

rm(list = ls())
library(Seurat)
library(ggplot2)

scobj <-  qs::qread("output/hamony_seurat_unannotaion.qs")
#scobj <- readRDS(file = "output/hamony_seurat_unannotaion.rds")

DimPlot(scobj, reduction = "umap", label = T)
ggsave("output/Dimplot_umap_unannotated.pdf",width = 6,height = 5)
DimPlot(scobj, reduction = "umap", label = T,split.by = "group")
table(scobj@meta.data$group)
scobj@meta.data$group <- factor(scobj@meta.data$group,levels = c("CM1","CM2","CM3"))
DimPlot(scobj, reduction = "umap", label = T,split.by = "group") ##分组
ggsave("output/Dimplot_umap_unannotated_group.pdf",width = 10,height = 5)

### 先分大群, 如何知道群? marker哪里来
### http://bio-bigdata.hrbmu.edu.cn/CellMarker/
# EPI：Sfn, Krt14
# ANA：Mgst1, Msx2
# FIB：Gsn, Lum
# IMM：Cd74, Tyrobp
# VASC：Cldn5, Fabp4
# NC：Enho, Tyr
# MISC：Hbb-bt, Acta1

#marker genes from cell stem cell (cuiming skin data)
# marker_genes <- c("SFN", "KRT14") ##EPI [0,1,2,3,4,5,6,7,8,9,10,11,13,14,20,25,28,29,30]
# marker_genes <- c("MGST1", "MSX2")   ##ANA [23]
# marker_genes <- c("GSN","LUM") ##FIB [12,15,21]
# marker_genes <- c("CD74", "TYROBP") ## IMM [17,19]
# marker_genes <- c("CLDN5","FABP4") ## VASC [19,22]
# marker_genes <- c("ENHO", "TYR") ## NC [15]
# marker_genes <- c("VIM", "ZEB1", "ZEB2") ##INT [15] 间质细胞 
# marker_genes <- c("ACTA1") ##MISC [24]
# markers.to.plot <- c("Vim", "Zeb1", "Zeb2")
# marker_genes <- c("CCNA2","KPNA2","MYC")
# FeaturePlot(scobj, features = markers.to.plot, order = TRUE,ncol=3)
# plot_density(scobj,features = markers.to.plot,size = 0.05) + plot_layout(ncol = 2)

marker_genes <- c("KRT14", "KRT5") ##BC [19] Basal cell
marker_genes <- c("MKI67", "TK1")   ##MC [10] Mitotic cell
#marker_genes <- c("SOX9","SFRP1") ##VHF [0,2] Vellus hair follicle
marker_genes <- c("DCT", "TYR") ## ME [0,2,3,9,14,18] Melanocyte
marker_genes <- c("CLDN5","FLT1") ##EC [11] 间质细胞  Endothelial cell
marker_genes <- c("PTPRC") ##IC [1,4,5,6,7,8,16,17] Immune cell
marker_genes <- c("PDGFRA","DCN","MEG3") ##FB [12] Fibroblast cell
marker_genes <- c("RGS5","PDGFRB") ##PT [13] Pericyte
marker_genes <- c("PAGE2","PAGE2B") ##MPC [15]Meiotic prophase  

library(Nebulosa)
### 使用VlnPlot画marker小提琴图
VlnPlot(scobj, features = marker_genes,ncol=2)
### 使用FeaturePlot画出特征分布图
FeaturePlot(scobj, features = marker_genes, order = TRUE,ncol=2)
FeaturePlot(
  scobj,
  features = marker_genes,
  order = TRUE,
  ncol = 2,  # 或 其他你需要的列数
  cols = c("lightgrey", "red")
)
plot_density(scobj,features = marker_genes,size = 0.5) + plot_layout(ncol = 2)

### 汇总画图
# marker_genes <- c("MS4A1",
#                   "GNLY", "NKG7",
#                   "CD3E","CD8A","CD4","IL7R", 
#                   "CD14", "FCGR3A", "LYZ", 
#                   "FCER1A",
#                   "PPBP"
# )
# FeaturePlot(scobj, features = marker_genes, order = TRUE,ncol=4)
# 
# ################################################
# ### 找出所有的marker
# scobj <- JoinLayers(object = scobj)
all_markers <- FindAllMarkers(object = scobj)
saveRDS(all_markers,file = "output/Seurat_HSM_markers.rds")
all_markers <- readRDS(file = "./output/Seurat_HSM_markers.rds")
library(dplyr)
top_markers <- all_markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC))%>%
  slice(1:15) %>%
  ungroup()
write.table(top_markers,
            file="./output/top15markers.txt",
            sep="\t",quote = F,row.names = T)
write.table(top_markers,file = "./output/top15markers.csv",sep = ",",row.names = F)
### 不好确定的时候,换一种作图方式
# if (!requireNamespace("BiocManager", quietly = TRUE))install.packages("BiocManager")
# BiocManager::install("Nebulosa")

# library("scRNAtoolVis")
# #scobj@meta.data$group <- factor(scobj@meta.data$group,levels = c("WT","TAI","T5AE42"))
# FeatureCornerAxes(object = scobj,reduction = 'umap',
#                   groupFacet = 'group',
#                   relLength = 0.5,
#                   relDist = 0.2,
#                   pSize = 0.01,
#                   features = c("Ms4a1", "Cd79a","Cd19","Sell"),
#                   themebg = 'bwCorner',
#                   minExp = 0,maxExp = 2)
# ggsave("./output/Featureplot_B_cell_markergenes_group.pdf",width = 8,height = 5)

################################################
### 确定注释结果三部曲
### A.确认群的个数
head(Idents(scobj))
Idents(scobj) <- "seurat_clusters"
### B.给每个群添加注释
scobj <- RenameIdents(scobj,
                      "0"= "ME",
                      "1"= "IC", 
                      "2"= "ME", 
                      "3"= "ME", 
                      "4"= "IC", 
                      "5"= "IC",
                      "6"= "IC", 
                      "7"= "IC", 
                      "8"= "IC",
                      "9"= "ME", 
                      "10"= "MC", 
                      "11"= "EC",
                      "12"= "FB", 
                      "13"= "PT",
                      "14"= "ME",
                      "15"= "MPC",
                      "16"= "IC", 
                      "17"= "IC",
                      "18"= "ME", 
                      "19"= "BC"
)
head(Idents(scobj))
### C.保存注释的结果
metadata <- scobj@meta.data
scobj@meta.data$celltype = Idents(scobj)

### 保存注释前的数据
DimPlot(scobj, reduction = "umap", label = T)
#saveRDS(scobj,file = "output/hamony_seurat_annotaion.rds")
qs::qsave(scobj,"output/hamony_seurat_annotaion.qs")
###将注释后的数据重新做一下差异分析
#scobj <- JoinLayers(object = scobj)
all_markers <- FindAllMarkers(object = scobj)
saveRDS(all_markers,file = "output/Seurat_HSM_markers_annotation.rds")
library(dplyr)
top_markers <- all_markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC))%>%
  slice(1:15) %>%
  ungroup() 
write.table(top_markers,
            file="./output/top15markers.txt",
            sep="\t",quote = F,row.names = T)

### 推荐阅读
### https://hbctraining.github.io/scRNA-seq_online/lessons/09_merged_SC_marker_identification.html
### https://satijalab.org/seurat/articles/integration_introduction.html
### https://satijalab.org/seurat/archive/v3.0/immune_alignment.html