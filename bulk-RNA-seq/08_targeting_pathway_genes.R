###画特定通路基因表达热图


### 加载差异基因列表
rm(list = ls())
library(tidyr)
library(dplyr)
library(ggplot2)

load(file = "output/DEseq2_A375_4000_2000_Diff.Rdata")

### 加载表达数据，这是vst标准化后的数据
load(file = "output/exprSet_heatmap.Rdata")

##加载特定通路基因列表
subset_genes = data.table::fread(file = "output/GSEA_out_A375_2000_0/HALLMARK_MYC_TARGETS_V1.csv",data.table = F)
colnames(subset_genes) <- "gene"

subset_genes_diff <- inner_join(subset_genes,res,by = "gene")

subset_genes_diff <- subset_genes_diff %>%  
  filter(gene !="") %>% 
  filter(adj.P.Val < 0.01) %>% 
  filter(abs(logFC) >0.5)

subset_genes_diff_A375_2000_0 <- subset_genes_diff

##加载特定通路基因列表
subset_genes = data.table::fread(file = "output/GSEA_out_A375_4000_0/HALLMARK_MYC_TARGETS_V1.csv",data.table = F)
colnames(subset_genes) <- "gene"

subset_genes_diff <- inner_join(subset_genes,res,by = "gene")

subset_genes_diff <- subset_genes_diff %>%  
  filter(gene !="") %>% 
  filter(adj.P.Val < 0.01) %>% 
  filter(abs(logFC) >0.5)

subset_genes_diff_A375_4000_0 <- subset_genes_diff

##加载特定通路基因列表
subset_genes = data.table::fread(file = "output/GSEA_out_A375_4000_2000/HALLMARK_MYC_TARGETS_V1.csv",data.table = F)
colnames(subset_genes) <- "gene"

subset_genes_diff <- inner_join(subset_genes,res,by = "gene")

subset_genes_diff <- subset_genes_diff %>%  
  filter(gene !="") %>% 
  filter(adj.P.Val < 0.01) %>% 
  filter(abs(logFC) >0.5)

subset_genes_diff_A375_4000_2000 <- subset_genes_diff


# ##加载特定通路基因列表
# subset_genes = data.table::fread(file = "output/GSEA_out_A2058_4000_0/HALLMARK_TNFA_SIGNALING_VIA_NFKB.csv",data.table = F)
# colnames(subset_genes) <- "gene"
# 
# subset_genes_diff <- inner_join(subset_genes,res,by = "gene")
# 
# subset_genes_diff <- subset_genes_diff %>%  
#   filter(gene !="") %>% 
#   filter(adj.P.Val < 0.05) %>% 
#   filter(abs(logFC) >0)
# 
# subset_genes_diff_A2058_4000_0 <- subset_genes_diff
# 
# ##加载特定通路基因列表
# subset_genes = data.table::fread(file = "output/GSEA_out_A2058_4000_2000/HALLMARK_TNFA_SIGNALING_VIA_NFKB.csv",data.table = F)
# colnames(subset_genes) <- "gene"
# 
# subset_genes_diff <- inner_join(subset_genes,res,by = "gene")
# 
# subset_genes_diff <- subset_genes_diff %>%  
#   filter(gene !="") %>% 
#   filter(adj.P.Val < 0.05) %>% 
#   filter(abs(logFC) >0)
# 
# subset_genes_diff_A2058_4000_2000 <- subset_genes_diff
# 
# 
# subset_genes_diff <-inner_join(inner_join(inner_join(inner_join(subset_genes_diff_A375_2000_0,
#                                                                 subset_genes_diff_A375_4000_0,
#                                                                 by ="gene"),
#                                                      subset_genes_diff_A375_4000_2000,by ="gene"),
#                                           subset_genes_diff_A2058_4000_0,by ="gene"),
#                                subset_genes_diff_A2058_4000_2000,by ="gene")

subset_genes_diff <-inner_join(inner_join(subset_genes_diff_A375_2000_0,
                                                                subset_genes_diff_A375_4000_0,
                                                                by ="gene"),
                                                     subset_genes_diff_A375_4000_2000,by ="gene")
### 加载热图的R包
library(pheatmap)
### 用名称提取部分数据用作热图绘制
heatdata <- exprSet[subset_genes_diff$gene,]

#heatdata <- heatdata[,13:24]

### 制作一个分组信息用于注释
load(file = "output/metadata.Rdata")

annotation_col <- data.frame(group=metadata$group)
rownames(annotation_col) <- metadata$sample

### 直接作图
pheatmap(heatdata)

### 如果注释出界, 可以通过调整格子比例和字体修正
p <- pheatmap(heatdata, #热图的数据
              cluster_rows = TRUE,#行聚类
              cluster_cols = F,#列聚类，可以看出样本之间的区分度
              annotation_col =annotation_col, #标注样本分类
              annotation_legend=TRUE, # 显示注释
              show_rownames = T,# 显示行名
              show_colnames = T,# 显示列名
              scale = "row", #以行来标准化，这个功能很不错
              color =colorRampPalette(c("blue", "white","red"))(100),#调色
              border_color = NA,
              cutree_cols = 3,
              #filename = "heatmap_F.pdf",#是否保存
              cellwidth = 30, cellheight = 30,# 格子比例
              fontsize = 10)
p
ggsave(p, filename = "output/MYC_TARGETS_V1_genes.pdf", width = 10, height = 20)
ggsave(p, filename = "output/MYC_TARGETS_V1_genes.tiff", width = 6, height = 8)

write.table(subset_genes_diff,file = "output/MYC_TARGETS_V1.csv",sep = ",",row.names = F)
