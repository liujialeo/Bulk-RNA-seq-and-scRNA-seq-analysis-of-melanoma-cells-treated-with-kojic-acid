### 作者：果子
### 更新时间：2021-06-22
### 微信公众号:果子学生信
### 私人微信：guotosky
### 个人博客: https://codingsoeasy.com/
### 个人邮箱：hello_guozi@126.com

### 本节任务：如何展示一群基因的表达结果
### 热图！
###############
### heatmap热图
#用行名提取数据
rm(list = ls())
### 加载表达数据，这是vst标准化后的数据
load(file = "output/exprSet_heatmap.Rdata")
### 加载差异基因列表
load(file = "output/DEseq2_A375_2000_0_Diff.Rdata")
### 筛选差异基因
library(dplyr)
diffgene_A375_2000_0 <- res %>% 
  filter(gene !="") %>% 
  filter(adj.P.Val < 0.01) %>% 
  filter(abs(logFC) >0)
save(diffgene_A375_2000_0,file = "output/diffgene_A375_2000_0.Rdata")

load(file = "output/DEseq2_A375_4000_0_Diff.Rdata")
### 筛选差异基因
library(dplyr)
diffgene_A375_4000_0 <- res %>% 
  filter(gene !="") %>% 
  filter(adj.P.Val < 0.01) %>% 
  filter(abs(logFC) >0)
save(diffgene_A375_4000_0,file = "output/diffgene_A375_4000_0.Rdata")

load(file = "output/DEseq2_A375_4000_2000_Diff.Rdata")
### 筛选差异基因
library(dplyr)
diffgene_A375_4000_2000 <- res %>% 
  filter(gene !="") %>% 
  filter(adj.P.Val < 0.01) %>% 
  filter(abs(logFC) >0)
save(diffgene_A375_4000_2000,file = "output/diffgene_A375_4000_2000.Rdata")

# load(file = "output/DEseq2_A2058_2000_0_Diff.Rdata")
# ### 筛选差异基因
# library(dplyr)
# diffgene_A2058_2000_0 <- res %>% 
#   filter(gene !="") %>% 
#   filter(adj.P.Val < 0.05) %>% 
#   filter(abs(logFC) >0)
# save(diffgene_A2058_2000_0,file = "output/diffgene_A2058_2000_0.Rdata")
# 
# 
# load(file = "output/DEseq2_A2058_4000_0_Diff.Rdata")
# ### 筛选差异基因
# library(dplyr)
# diffgene_A2058_4000_0 <- res %>% 
#   filter(gene !="") %>% 
#   filter(adj.P.Val < 0.05) %>% 
#   filter(abs(logFC) >0)
# save(diffgene_A2058_4000_0,file = "output/diffgene_A2058_4000_0.Rdata")
# 
# load(file = "output/DEseq2_A2058_4000_2000_Diff.Rdata")
# ### 筛选差异基因
# library(dplyr)
# diffgene_A2058_4000_2000 <- res %>% 
#   filter(gene !="") %>% 
#   filter(adj.P.Val < 0.05) %>% 
#   filter(abs(logFC) >0)
# save(diffgene_A2058_4000_2000,file = "output/diffgene_A2058_4000_2000.Rdata")

diffgene_A375_1 <- inner_join(diffgene_A375_2000_0,
                                        diffgene_A375_4000_0,
                                        by="gene")
diffgene_A375_2 <- inner_join(diffgene_A375_2000_0,
                                        diffgene_A375_4000_2000,
                                        by="gene")
diffgene_A375 <- inner_join(diffgene_A375_1,diffgene_A375_2, by="gene")

# diffgene_A2058_1 <- inner_join(diffgene_A2058_2000_0,
#                               diffgene_A2058_4000_0,
#                               by="gene")
# diffgene_A2058_2 <- inner_join(diffgene_A2058_2000_0,
#                               diffgene_A2058_4000_2000,
#                               by="gene")
# diffgene_A2058 <- inner_join(diffgene_A2058_1,diffgene_A2058_2, by="gene")

# diffgene <- inner_join(diffgene_A375,diffgene_A2058, by="gene")
diffgene <- diffgene_A375
### 加载热图的R包
library(pheatmap)
### 用名称提取部分数据用作热图绘制
heatdata <- exprSet[diffgene$gene,]

### 制作一个分组信息用于注释
load(file = "output/metadata.Rdata")

annotation_col <- data.frame(group=metadata$group)
rownames(annotation_col) <- metadata$sample
annotation_col$group <- factor(annotation_col$group,levels = c("A375_0","A375_2000","A375_4000"))
### 直接作图
pheatmap(heatdata)
pheatmap(heatdata,scale = "row")
### 如果注释出界, 可以通过调整格子比例和字体修正
pheatmap(heatdata, #热图的数据
         cluster_rows = T,#行聚类
         cluster_cols = F,#列聚类，可以看出样本之间的区分度
         annotation_col =annotation_col, #标注样本分类
         annotation_legend=TRUE, # 显示注释
         show_rownames = F,# 显示行名
         show_colnames = F,# 显示行名
         scale = "row", #以行来标准化，这个功能很不错
         color =colorRampPalette(c("blue", "white","red"))(100),#调色
         #filename = "heatmap_F.pdf",#是否保存
         cellwidth = 20, cellheight = 1,# 格子比例
         fontsize = 10)

### 加载R包
library(export)
### 导成PPT可编辑的格式
graph2ppt(file="output/heatmap.pptx")


################################################################
### 如何展示所有的基因变化
### 火山图
library(ggplot2)
library(ggrepel)
data <- res
data$significant <- as.factor(data$P.Value<0.05 & abs(data$logFC) > 0)
ggplot(data=data, aes(x=logFC, y =-log10(P.Value),color=significant)) +
  geom_point(alpha=0.8, size=1.2,col="black")+
  geom_point(data=subset(data, logFC > 1),alpha=0.8, size=1.4,col="red")+
  geom_point(data=subset(data, logFC < -1),alpha=0.6, size=1.4,col="blue")+
  labs(x="log2 (fold change)",y="-log10 (adj.P.Val)")+
  theme(plot.title = element_text(hjust = 0.4))+
  geom_hline(yintercept = -log10(0.05),lty=4,lwd=0.6,alpha=0.8)+
  geom_vline(xintercept = c(-1,1),lty=4,lwd=0.6,alpha=0.8)+
  theme_bw()+
  theme(panel.border = element_blank(),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),   
        axis.line = element_line(colour = "black")) +
  geom_point(data=subset(data, abs(logFC) >= 0.5),alpha=0.8, size=3,col="green")+
  geom_text_repel(data=subset(data, abs(logFC) > 0.5), 
                  aes(label=gene),col="black",alpha = 0.8)
