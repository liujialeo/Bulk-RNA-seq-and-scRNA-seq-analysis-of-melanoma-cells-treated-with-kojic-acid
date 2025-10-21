################################################
### 作者：Leo
### 更新时间：2023-02-06
### 微信公众号:Leo的生信笔记
### Github: https://github.com/liujialeo

rm(list = ls())
library(Seurat)
### 读入数据
scobj <- qs::qread("output/hamony_seurat_annotaion.qs")
DimPlot(scobj, label = TRUE)

########################################################
### 基于群marker的富集分析策略
### https://mp.weixin.qq.com/s/nvOXM2hpZq3UI_Npjhk8HQ
### 神奇操作, 制作新的分组
# scobj$celltype.HSM <- scobj$celltype
# metadata <- scobj@meta.data
# Idents(scobj) <- "celltype.HSM"
# table(scobj$celltype.HSM)
# 
# ### 找差异，每个亚群的marker
# sce.markers <- FindAllMarkers(object = scobj,
#                               only.pos = TRUE,
#                               min.pct = 0.25,
#                               thresh.use = 0.25)
# saveRDS(sce.markers,file = "output/Seurat_sce_split_markers.rds")
# sce.markers <- readRDS(file = "output/Seurat_sce_split_markers.rds")
sce.markers <- readRDS(file = "output/Seurat_HSM_markers_annotation.rds")
library(dplyr)
markers <- sce.markers %>%
  filter(p_val_adj < 0.05) 

library(clusterProfiler)
### 名称转换
gid <- bitr(unique(markers$gene), 'SYMBOL', 'ENTREZID', OrgDb= 'org.Hs.eg.db')
### 交叉合并
colnames(gid)[1] <- "gene"
markers <- merge(markers, gid, by='gene')
### 数据预处理
### https://mp.weixin.qq.com/s/4cV8R4NxNklW4jIzsqLGbg
library(tidyr)
markers <- markers  %>%
  separate(cluster,into = c("celltype","group"),sep = "_",remove = F)

### 多组富集分析
x = compareCluster(ENTREZID ~ celltype+group, data = markers, fun='enrichPathway')

### 绘图
library(ggplot2)
dotplot(x, label_format=60,x="group") + 
  facet_grid(~celltype)+
  theme(axis.text.x = element_text(angle=45, hjust=1)) 
ggsave(filename = "output/GSEA.pdf",width = 12,height = 6)
### 换风格
dotplot(x, label_format=60,x="celltype") + 
  facet_grid(~group)+
  theme(axis.text.x = element_text(angle=45, hjust=1)) 
ggsave(filename = "output/GSEA_2.pdf",width = 16,height = 8)

#################################################################################
### 基于差异分析的GSEA分析策略(对接GZ00技能)B cell
### 同一群细胞中, 处理和对照的差异,ident.1比ident.2
################################################################################
################################################################################
###naive B cell Tumor比Normal
interferon.response <- FindMarkers(scobj, 
                                   ident.1 = "Memory_B_cell_P3_Tumor",
                                   ident.2 = "Memory_B_cell_P3_Normal", 
                                   logfc.threshold = 0)
head(interferon.response, n = 15)
saveRDS(interferon.response,file = "output/Bcell_findmarkers_Bcell_TAI_WT.rds")
interferon.response <- readRDS("./output/Bcell_findmarkers_Bcell_TAI_WT.rds")
### GSEA 分析
## geneList 三部曲
gene_df <- interferon.response
## 1.获取基因logFC
geneList <- gene_df$avg_log2FC
## 2.命名
names(geneList) =  rownames(gene_df)
## 3.排序很重要
geneList = sort(geneList, decreasing = TRUE)

head(geneList)

library(clusterProfiler)
library(enrichplot)
#BiocManager::install("enrichplot")

#################################################################
### 1.hallmarks gene set
genesets <- read.gmt("resource/h.all.v2022.1.Hs.symbols.gmt")
### 主程序GSEA
y <- GSEA(geneList,TERM2GENE = genesets)
yd <- as.data.frame(y)
library(ggplot2)
dotplot(y,showCategory=20,split=".sign")+facet_grid(~.sign)
### 自定义画图
ggplot(y, showCategory = 34, aes(NES, forcats::fct_reorder(Description, NES))) + 
  geom_segment(aes(xend=0, yend = Description)) + ##原点上连接直线
  geom_point(aes(color=p.adjust, size = Count)) +
  scale_colour_gradientn(colours=c("#b3eebe", "#46bac2", "#371ea3")) +
  #scale_colour_gradientn(colours= c("#f7ca64", "#46bac2","#7e62a3")) +
  #scale_colour_gradientn(colours=c("#7fc97f","#984ea3")) +
  #scale_color_viridis_c(guide=guide_colorbar(reverse=TRUE)) +
  #scale_color_continuous(low='red', high='blue', guide=guide_colorbar(reverse=TRUE))+
  scale_size_continuous(range=c(2, 10)) +
  theme_bw() + 
  xlab("Normalized Enrichment Score") +
  ylab(NULL)

library(enrichplot)
gseaplot2(y, "HALLMARK_E2F_TARGETS",color = "red",pvalue_table = T)
###提取指定通路的基因列表-E2F Targets
GSEAset_genes <- yd$core_enrichment[2]
GSEAset_genes
GSEAset_genes_TAI_WT_E2F <- as.data.frame(unlist(strsplit(GSEAset_genes,split = "/"))) 
save(GSEAset_genes_TAI_WT_E2F,file = "./output/GSEA_genes_TAI_WT_E2F.Rda")

###提取指定通路的基因列表-G2M_CHECKPOINT
GSEAset_genes <- yd$core_enrichment[3]
GSEAset_genes
GSEAset_genes_TAI_WT_G2M <- as.data.frame(unlist(strsplit(GSEAset_genes,split = "/"))) 
save(GSEAset_genes_TAI_WT_G2M,file = "./output/GSEA_genes_TAI_WT_G2M.Rda")

###提取指定通路的基因列表-MYC_TARGETS_V1
GSEAset_genes <- yd$core_enrichment[11]
GSEAset_genes
GSEAset_genes_TAI_WT_MYC <- as.data.frame(unlist(strsplit(GSEAset_genes,split = "/"))) 
save(GSEAset_genes_TAI_WT_MYC,file = "./output/GSEA_genes_TAI_WT_MYC.Rda")
#write.table(GSEAset_genes_TAI_WT,file = paste0("output/GSEA_out/GSEAset_genes.csv") ,sep = ",",row.names = F)
# ###批量输出特定通路的基因列表
# dir.create("./output/GSEA_out")
# for (i in 1:nrow(yd)) {
#   print(i)
#   GSEAset = yd$ID[i]
#   GSEAset_genes = yd$core_enrichment[i]
#   data = as.data.frame(unlist(strsplit(GSEAset_genes,split = "/")))
#   write.table(data,file = paste0("output/GSEA_out/",GSEAset,".csv") ,sep = ",",row.names = F)
#   
# }




### 同一群细胞中, 处理和对照的差异,ident.1比ident.2
################################################################################
################################################################################
### B cell T5AE42比TAI
interferon.response <- FindMarkers(scobj, 
                                   ident.1 = "B cell_T5AE42",
                                   ident.2 = "B cell_TAI", 
                                   logfc.threshold = 0)
head(interferon.response, n = 15)
saveRDS(interferon.response,file = "output/Bcell_findmarkers_Bcell_T5AE42_TAI.rds")
interferon.response <- readRDS("./output/Bcell_findmarkers_Bcell_T5AE42_TAI.rds")
### GSEA 分析
## geneList 三部曲
gene_df <- interferon.response
## 1.获取基因logFC
geneList <- gene_df$avg_log2FC
## 2.命名
names(geneList) =  rownames(gene_df)
## 3.排序很重要
geneList = sort(geneList, decreasing = TRUE)

head(geneList)

library(clusterProfiler)
library(enrichplot)
#BiocManager::install("enrichplot")

#################################################################
### 1.hallmarks gene set
genesets <- read.gmt("resource/mh.all.v2022.1.Mm.symbols.gmt")
### 主程序GSEA
y <- GSEA(geneList,TERM2GENE = genesets)
yd <- as.data.frame(y)
library(ggplot2)
dotplot(y,showCategory=20,split=".sign")+facet_grid(~.sign)
### 自定义画图
ggplot(y, showCategory = 34, aes(NES, forcats::fct_reorder(Description, NES))) + 
  geom_segment(aes(xend=0, yend = Description)) + ##原点上连接直线
  geom_point(aes(color=p.adjust, size = Count)) +
  scale_colour_gradientn(colours=c("#b3eebe", "#46bac2", "#371ea3")) +
  #scale_colour_gradientn(colours= c("#f7ca64", "#46bac2","#7e62a3")) +
  #scale_colour_gradientn(colours=c("#7fc97f","#984ea3")) +
  #scale_color_viridis_c(guide=guide_colorbar(reverse=TRUE)) +
  #scale_color_continuous(low='red', high='blue', guide=guide_colorbar(reverse=TRUE))+
  scale_size_continuous(range=c(2, 10)) +
  theme_bw() + 
  xlab("Normalized Enrichment Score") +
  ylab(NULL)
library(enrichplot)
gseaplot2(y, "HALLMARK_INTERFERON_ALPHA_RESPONSE",color = "red",pvalue_table = T)
###标记特定基因的GSEA图需要enrichplot更新版本，服务器下不下来，已经在自己的电脑上做了
###提取指定通路的基因列表-E2F
GSEAset_genes <- yd$core_enrichment[1]
GSEAset_genes
GSEAset_genes_T5AE42_TAI_E2F <- as.data.frame(unlist(strsplit(GSEAset_genes,split = "/"))) 
save(GSEAset_genes_T5AE42_TAI_E2F,file = "./output/GSEAset_genes_T5AE42_TAI_WT_E2F.Rda")
##统一列名
colnames(GSEAset_genes_TAI_WT_E2F)[1] <- "gene"
colnames(GSEAset_genes_T5AE42_TAI_E2F)[1] <- "gene"
##合并TAI VS WT和T5AE42 VS TAI的基因
GSEAset_genes_Bcell_T5AE42_TAI_WT_E2F <- inner_join(GSEAset_genes_TAI_WT_E2F,GSEAset_genes_T5AE42_TAI_E2F, by = "gene")
save(GSEAset_genes_Bcell_T5AE42_TAI_WT_E2F,file = "./output/GSEAset_genes_Bcell_T5AE42_TAI_WT_E2F.Rda")

###提取指定通路的基因列表-G2M
GSEAset_genes <- yd$core_enrichment[2]
GSEAset_genes
GSEAset_genes_T5AE42_TAI_G2M <- as.data.frame(unlist(strsplit(GSEAset_genes,split = "/"))) 
save(GSEAset_genes_T5AE42_TAI_G2M,file = "./output/GSEAset_genes_T5AE42_TAI_WT_G2M.Rda")
##统一列名
colnames(GSEAset_genes_TAI_WT_G2M)[1] <- "gene"
colnames(GSEAset_genes_T5AE42_TAI_G2M)[1] <- "gene"
##合并TAI VS WT和T5AE42 VS TAI的基因
GSEAset_genes_Bcell_T5AE42_TAI_WT_G2M <- inner_join(GSEAset_genes_TAI_WT_G2M,GSEAset_genes_T5AE42_TAI_G2M, by = "gene")
save(GSEAset_genes_Bcell_T5AE42_TAI_WT_G2M,file = "./output/GSEAset_genes_Bcell_T5AE42_TAI_WT_G2M.Rda")

###提取指定通路的基因列表-MYC
GSEAset_genes <- yd$core_enrichment[5]
GSEAset_genes
GSEAset_genes_T5AE42_TAI_MYC <- as.data.frame(unlist(strsplit(GSEAset_genes,split = "/"))) 
save(GSEAset_genes_T5AE42_TAI_MYC,file = "./output/GSEAset_genes_T5AE42_TAI_WT_MYC.Rda")
##统一列名
colnames(GSEAset_genes_TAI_WT_MYC)[1] <- "gene"
colnames(GSEAset_genes_T5AE42_TAI_MYC)[1] <- "gene"
##合并TAI VS WT和T5AE42 VS TAI的基因
GSEAset_genes_Bcell_T5AE42_TAI_WT_MYC <- inner_join(GSEAset_genes_TAI_WT_MYC,GSEAset_genes_T5AE42_TAI_MYC, by = "gene")
save(GSEAset_genes_Bcell_T5AE42_TAI_WT_MYC,file = "./output/GSEAset_genes_Bcell_T5AE42_TAI_WT_MYC.Rda")

GSEAset_genes_Bcell_T5AE42_TAI_WT_E2F_G2M_MYC <- inner_join(GSEAset_genes_Bcell_T5AE42_TAI_WT_E2F,
                                                            GSEAset_genes_Bcell_T5AE42_TAI_WT_G2M,
                                                            GSEAset_genes_Bcell_T5AE42_TAI_WT_MYC, 
                                                            by = "gene")
save(GSEAset_genes_Bcell_T5AE42_TAI_WT_E2F_G2M_MYC,file = "output/GSEAset_genes_Bcell_T5AE42_TAI_WT_E2F_G2M_MYC.Rda")

# ###批量输出特定通路的基因列表
# dir.create("./output/GSEA_out")
# for (i in 1:nrow(yd)) {
#   print(i)
#   GSEAset = yd$ID[i]
#   GSEAset_genes = yd$core_enrichment[i]
#   data = as.data.frame(unlist(strsplit(GSEAset_genes,split = "/")))
#   write.table(data,file = paste0("output/GSEA_out/",GSEAset,".csv") ,sep = ",",row.names = F)
#   
# }



### 这些gene set从哪来的
### 1.board 官网
### 2.https://amp.pharm.mssm.edu/Enrichr/#stats
### 该部分所有数据集已经下载，在附赠教程中
### 3.自己自作或者收集

#################################################################
## GZ06_必备技能GSEA，富集分析的神器，量化一切通路。 (课程赠送) 
## https://weidian.com/item.html?itemID=3749911422
## 原理文字版
## https://mp.weixin.qq.com/s/FyXMarhQY6r-oymTd491Sw
## 还可以选择火山图来呈现
## https://mp.weixin.qq.com/s/jolWmKoLic5m_M5F1E8K2g
## 其他物种的GSEA，比如老鼠该怎么做呢
### 使用msigdbr包
### https://cran.r-project.org/web/packages/msigdbr/vignettes/msigdbr-intro.html


### 关于comparecluster,可以阅读材料是
### 用clusterProfiler一行代码对单细胞的marker genes做功能富集分析
### https://mp.weixin.qq.com/s/nvOXM2hpZq3UI_Npjhk8HQ
### 把compareCluster富集后缺失的组显示出来
### https://mp.weixin.qq.com/s/dHQtS18FsyRT-0XSieCXWQ
### 做通路富集分析的时候究竟输入多少个基因？
### https://mp.weixin.qq.com/s/4cV8R4NxNklW4jIzsqLGbg