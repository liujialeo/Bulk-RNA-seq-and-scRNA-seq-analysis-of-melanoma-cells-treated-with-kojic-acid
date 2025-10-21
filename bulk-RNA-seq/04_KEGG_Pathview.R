### 作者：果子
### 更新时间：2021-06-22
### 微信公众号:果子学生信
### 私人微信：guotosky
### 个人博客: https://codingsoeasy.com/
### 个人邮箱：hello_guozi@126.com

### 本节任务：KEGG分析

library(clusterProfiler)
load(file = "output/DEseq2_A375_2000_0_Diff.Rdata")
### 筛选差异基因
library(dplyr)
diffgene_A375_2000_0 <- res %>% 
  filter(gene !="") %>% 
  filter(adj.P.Val < 0.05) %>% 
  filter(abs(logFC) >0)
diffgene <- diffgene_A375_2000_0
##############################################################
#**KEGG分析**
##############################################################
library(KEGG.db)
EGG <- enrichKEGG(gene = diffgene$entrez,
                  organism = 'hsa',
                  pvalueCutoff = 0.05)
KEGG_df <- as.data.frame(EGG)
## 画图
barplot(EGG)
dotplot(EGG)
ggsave(filename = "./output/KEGG.pdf",width = 7, height = 6)
######################################################################
### KEGG的富集分析比较特殊，他的背后是个网站

browseKEGG(EGG, 'mmu05321')


library(clusterProfiler)
diffgene <- res %>% 
  filter(gene !="") %>% 
  filter(adj.P.Val < 0.05) %>% 
  filter(abs(logFC) >1)

## geneList 三部曲
## 1.获取基因logFC
geneList <- diffgene$logFC
## 2.命名
names(geneList) = diffgene$entrez
## 3.排序很重要
geneList = sort(geneList, decreasing = TRUE)

head(geneList)
############################################################################
### pathview可视化
library(pathview)
pathway.id = "mmu05321"
pv.out <- pathview(gene.data  = geneList,
                   pathway.id = pathway.id,
                   species    = "mmu")

#########################################################################
### pathview批量画图
### 新建文件夹，
dir.create("output/pathview_out")
### 设置工作目录到想要的地方
getwd()
### 然后循环绘图
for (pathway.id in KEGG_df$ID ){
  pathview(gene.data  = geneList,
           pathway.id = pathway.id,
           species    = "mmu"
  )
}

### 结束后切换回原来的工作目录
### 确认
getwd()


