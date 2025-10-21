rm(list = ls())

##############################################################
### GSEA 分析
load(file = "output/DEseq2_A2058_4000_2000_Diff.Rdata")

library(dplyr)
gene_df <- res %>%
  dplyr::select(gene_id,logFC,gene) %>%
  ## 去掉NA
  filter(gene!="") %>%
  ## 去掉重复
  distinct(gene,.keep_all = T)
gene_df <- gene_df %>%
  mutate(gene_upper = toupper(.$gene))

### 1.获取基因logFC
geneList <- gene_df$logFC
### 2.命名
names(geneList) = gene_df$gene_upper
## 3.排序很重要
geneList = sort(geneList, decreasing = TRUE)

head(geneList)
library(clusterProfiler)


################################################################
### 3.转录因子
## 读入转录因子,高能，需要专业知识消化
ENCODE_TF <- read.gmt("resource/ENCODE_TF_ChIP-seq_2015.txt")
tfbs <- GSEA(geneList,TERM2GENE = ENCODE_TF)
tfbsd <- as.data.frame(tfbs)
### 看整体分布
dotplot(tfbs,showCategory=30,split=".sign")+facet_grid(~.sign)

gseaplot2(tfbs,"E2F4 MEL cell line mm9",color = "red",pvalue_table = T)
