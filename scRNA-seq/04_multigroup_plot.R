################################################
### 作者：Leo
### 更新时间：2023-02-06
### 微信公众号:Leo的生信笔记
### Github: https://github.com/liujialeo

### 注释结果可视化
rm(list = ls())
library(ggplot2)
library(Seurat)
scobj <- qs::qread("output/hamony_seurat_annotaion.qs")
metadata <- scobj@meta.data

scobj@meta.data$group <- factor(scobj@meta.data$group,levels = c("CM1","CM2","CM3"))
################################################
### Dimplot
mycolor <-  c("#fee0d2","#ef3e2f","#08519c","#984ea3","#4daf4a","#b2df8a","#9ecae1","#00fefe")
#mycolor <-  c("#fee0d2","#fc9272","#ef3e2f","#a50f15","#08519c","#9ecae1","#4292c6","#d6e3ee","#fce6ce","#fdae6c","#f16a15","#4daf4a","#b2df8a","#984ea3")
DimPlot(scobj, reduction = "umap",pt.size = 0.01,cols = mycolor)+  scale_color_nejm()
ggsave("./output/Dimplot_umap_annotated.pdf",width = 6,height = 5)
DimPlot(scobj, reduction = "umap", label = T,pt.size = 0.01,cols = mycolor)
ggsave("./output/Dimplot_umap_annotated_labeled.pdf",width = 6,height = 5) 
DimPlot(scobj, reduction = "umap", label = T,pt.size = 0.01,cols = mycolor)+NoLegend()
ggsave("./output/Dimplot_umap_annotated_labeled_nolegend.pdf",width = 6,height = 5) 

scCustomize::DimPlot_scCustom(scobj, figure_plot = TRUE)
ggsave("./output/Dimplot_umap_annotated_labeled_scCustom.pdf",width = 6,height = 5) 

DimPlot(scobj, reduction = "umap",split.by = "group",pt.size = 0.01,cols = mycolor)
ggsave("./output/Dimplot_umap_annotated_group.pdf",width = 12,height = 5)

DimPlot(scobj, reduction = "umap",split.by = "group",label = T,pt.size = 0.01,cols = mycolor) + NoLegend()
ggsave("./output/Dimplot_umap_annotated_labeled_group.pdf",width = 9,height = 5)

################################################
### 比例改变
## 计算比例
data <- as.data.frame(table(scobj$group,scobj$celltype))
colnames(data) <- c("group","CellType","Freq")
library(dplyr)
df <- data %>% 
  group_by(group) %>% 
  mutate(Total = sum(Freq)) %>% 
  ungroup() %>% 
  mutate(Percent = Freq/Total)

df$CellType  <- factor(df$CellType,levels = unique(df$CellType))

write.csv(df,file = "output/cell_percent.csv",row.names = F,quote = F)

library(ggplot2)
p <- ggplot(df, aes(x = group, y = Percent, fill = CellType)) +
  geom_bar(position = "fill", stat="identity", color = 'white', alpha = 1, width = 0.95) +
  scale_fill_manual(values = mycolor) +
  scale_y_continuous(expand = c(0,0)) +
  theme_classic()
p
ggsave("./output/stackplot_cell_percentance.pdf",width = 5,height = 5)
### 换种形式
### facet_wrap 可以设置行列参数
ggplot(df,aes(x = group, y = Percent,fill=group))+
  geom_bar(stat="identity")+
  facet_wrap(~ CellType, nrow = 2)+
  theme_bw()+
  NoLegend()


source("./R/projectSVR_utils.R")
AlluviaPlot(scobj@meta.data, by = "group", fill = "celltype",
            colors = mycolor,
            bar.width = .5)

ggsave("./output/barplot_cell_percentance.pdf",width = 5,height = 5)
################################################
### 可视化展示DotPlot 和 Clustered_DotPlot
all_markers <- readRDS(file = "output/Seurat_HSM_markers_annotation.rds")
library(dplyr)
top_markers <- all_markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC))%>%
  slice(1:5) %>%
  ungroup() %>%
  pull(gene) %>%
  unique()

DotPlot(scobj, features = top_markers)
ggsave("./output/Dotplot_top_markers.pdf",width = 16,height = 8)
DotPlot(scobj, features = top_markers) + RotatedAxis()
ggsave("./output/Dotplot_top_markers_rotated.pdf",width = 16,height = 8)
DotPlot(scobj, features = top_markers) + coord_flip()+ RotatedAxis()
ggsave("./output/Dotplot_top_markers_rotated_flip.pdf",width = 8,height = 12)
DotPlot(scobj, features = top_markers,dot.scale = 3) + coord_flip()+ RotatedAxis()+
  theme(axis.text.y = element_text(size = 8))

scCustomize::Clustered_DotPlot(scobj, features = top_markers)
ggsave("./output/Dotplot_top_markers_scCustomize.pdf",width = 12,height = 8)
### 分组dotplot
### 注意事项, 不要在命名时出现+号，会导致画图失败，比如CD8+ T
dput(levels(Idents(scobj)))
### 调整顺序
# Idents(scobj) <- factor(Idents(scobj), 
#                         levels = c("Memory B cell", "Cycling B cell",  "pre-B cell",
#                                    "Enterocyte", "CD8 T cell", "CD4 T cell", 
#                                    "Paneth cell",  "DC", "Stem/Brush cell", "Goblet cell", 
#                                   "Macrophage", "NK cell", "Enteroendocrine cell"
#                         ))
###将三种B细胞合并之后重新作图
Idents(scobj) <- factor(Idents(scobj), 
                        levels = c("ME", "IC", "MC", "EC", "FB", "PT", "MPC", "BC"))
### 选择作图基因

markers.to.plot <- c("DCT","TYR",                    #ME
                     "PTPRC",                  #IC
                     "MKI67","TK1",                  #MC
                     "FLT1","CLDN5",                   #EC
                     "DCN", "MEG3",                   #FB
                     "RGS5", "PDGFRB",                   #PT
                     "PAGE2", "PAGE2B",                 #MPC   
                     "KRT14","KRT5"                   #BC

)
FeaturePlot(scobj, features = markers.to.plot, order = TRUE,ncol=4)
ggsave("./output/Dimplot_selected_markers.pdf",width = 30,height = 12)
FeaturePlot(
  scobj,
  features = markers.to.plot,
  order = TRUE,
  ncol = 4,  # 或 其他你需要的列数
  cols = c("lightgrey", "red")
)
ggsave("./output/Dimplot_selected_markers_2.pdf",width = 30,height = 12)

plot_density(scobj,features = markers.to.plot,size = 0.5) + plot_layout(ncol = 4)
ggsave("./output/Dimplot_selected_markers_3.pdf",width = 30,height = 12)


### 绘图,主要时候cols参数，给了两个颜色，split.by区分多组
mycolor <- c("#fee0d2","#fc9272","#ef3e2f","#a50f15","#d6e3ee","#9ecae1","#4292c6","#08519c","#fdae6c","#f16a15","#4daf4a","#b2df8a","#984ea3")
DotPlot(scobj, features = markers.to.plot, 
        #cols = c("blue", "red","pink"), 
        cols = mycolor,
        dot.scale = 6, 
        split.by = "group") +
  RotatedAxis()
ggsave("./output/Dotplot_mymarkers_group.pdf",width = 13,height = 6)
DotPlot(scobj, features = markers.to.plot, 
        #cols = c("blue", "red","pink"), 
        cols = c("#b3eebe", "#46bac2"),
        dot.scale = 6) +
  RotatedAxis()
ggsave("./output/Dotplot_mymarkers.pdf",width = 8,height = 6)


################################################
### marker 热图,需要scale data
scobj <- ScaleData(scobj, features = rownames(scobj))
DoHeatmap(scobj, features = markers.to.plot)

### Identity的大小修改，通过size参数
DoHeatmap(scobj, features = markers.to.plot,size = 3)

### 基因的大小修改theme(axis.text.y = element_text(size = 8))
DoHeatmap(scobj, features = markers.to.plot,size = 3)+
  theme(axis.text.y = element_text(size = 8))

### subset和downsample 可以随机取每个群的细胞数
DoHeatmap(subset(scobj, downsample = 50), features = markers.to.plot,size = 3)+
  theme(axis.text.y = element_text(size = 8))

#install.packages('devtools')
devtools::install_github('junjunlab/scRNAtoolVis')
#devtools::install_github("sajuukLyu/ggunchull", type = "source")
#devtools::install_github("junjunlab/jjAnno")
library(scRNAtoolVis)
AverageHeatmap(object = scobj,markerGene = markers.to.plot)

ggsave("./output/Heatmap_mymarkers.pdf",width = 20,height = 15)
## 修改基因的字号
AverageHeatmap(object = scobj,markerGene = markers.to.plot,fontsize = 6)
## 组间比较
AverageHeatmap(object = subset(scobj,group=="normal"),markerGene = markers.to.plot,fontsize = 8)+
  AverageHeatmap(object = subset(scobj,group=="tumor"),markerGene = markers.to.plot,fontsize = 8)
## 标记出特别的基因
annoGene <- c("Ms4a1", "Cd79a","Cd19",
              "Epcam","Fabp1", "Aldob","Apoa4")
AverageHeatmap(object = scobj,
               markerGene = markers.to.plot,
               clusterAnnoName = F,
               showRowNames = F,
               markGenes = annoGene)

###给umap的cell type画圈
clusterCornerAxes(object = scobj,reduction = 'umap',
                  noSplit = T,
                  cornerTextSize = 3.5,
                  themebg = 'bwCorner',
                  addCircle = TRUE,
                  cicAlpha = 0.2,
                  #clusterCol = 'active.ident',
                  pSize = 0.01,
                  nbin = 200)
##markerVocalno is used to plot vocalno-plot for marker genes.
markerVocalno(markers = all_markers,
              topn = 5,
              labelCol = ggsci::pal_npg()(17))
##将marker用俊俊的包展示出来
jjVolcano(diffData = all_markers,
          tile.col = corrplot::COL2('PiYG', 15)[1:17],
          #log2FC.cutoff = 0.5,
          #col.type = "adjustP",
          topGeneN = 3,
          pSize = 0.01,
          fontface = 'italic',
          #flip = T,
          polar = T,
          legend.position = c(0.85,0.9))
##展示自己感兴趣的基因

jjVolcano(diffData = all_markers,
          myMarkers = markers.to.plot,
          tile.col = corrplot::COL2('PiYG', 15)[1:17],)





markers.to.plot <- c("MYC",                   
                     "CCNA2",                 
                     "KPNA2"
)
FeaturePlot(scobj, features = markers.to.plot, order = TRUE,ncol=3)
ggsave("./output/Dimplot_MYC_CCNA2_KPNA2.pdf",width = 20,height = 6)

plot_density(scobj,features = markers.to.plot,size = 0.5) + plot_layout(ncol = 3)
ggsave("./output/Dimplot_MYC_CCNA2_KPNA2_2.pdf",width = 20,height = 6)
