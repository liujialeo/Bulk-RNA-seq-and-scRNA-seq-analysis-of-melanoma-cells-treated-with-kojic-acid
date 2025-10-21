rm(list = ls())
library(DESeq2)

load(file = "output/vsd.Rdata")
exprSet_df <- as.data.frame(assay(vsd))
exprSet_df <- as.data.frame(t(exprSet_df)) 
test <- exprSet_df[1:5,1:5]

load("output/metadata.Rdata")

rownames(metadata) <- metadata[,1]
colnames(metadata) <- c("sample","group")
metadata2 <- as.data.frame(metadata[,2]) 
colnames(metadata2) <- "group"
rownames(metadata2) <- rownames(metadata)
meta_df <- metadata2
#用`prcomp`进行PCA分析
pca.results <- prcomp(exprSet_df, center = TRUE, scale. = FALSE)

#定义足够多的颜色，用于展示分组
mycol <- c("#fee0d2","#fc9272","#ef3e2f","#a50f15","#08519c","#9ecae1","#4292c6","#d6e3ee","#fce6ce","#fdae6c","#f16a15","#4daf4a","#b2df8a","#e9f6a4","#984ea3","#7CC767")
mycol <- c("#ef3e2f","#a50f15","#4292c6","#08519c","#4daf4a","#984ea3")
mycol <- c("#ef3e2f","#4daf4a","#984ea3")
########经典版
library(ggplot2)
library(plyr)
library(ggord)
library(yyplot)
library(ggsci)

#有可能你的网络在安装yyplot时遇到困难，我把geom_ord_ellipse函数单独下载，通过本地进行加载。
#调用yyplot包里的geom_ord_ellipse函数
source('resource/geom_ord_ellipse.R') #该文件位于当前文件夹

#用ggord画基本PCA图
p <- ggord(pca.results, grp_in = meta_df$group, repel=TRUE,
      ellipse = FALSE, #不显示置信区间背景色
      size = 6, #样本的点大小
      alpha=0.3, #设置点为半透明，出现叠加的效果
      xlim= c(-10,15),
      ylim= c(-10,15),
      #如果用自定义的颜色，就运行下面这行
      cols = mycol[1:length(unique(meta_df$group))],
      arrow = NULL,txt = NULL) + #不画箭头和箭头上的文字
  #theme(panel.grid =element_blank()) + #去除网格线
  
  #用yyplot添加置信区间圆圈
  geom_ord_ellipse(ellipse_pro = .95, #先画个.95的圆圈
                   color='darkgrey', #圈圈的颜色
                   size=0.5, lty=1 ) + #画成虚线，可以用1-6的数字设置为其他线型
  geom_ord_ellipse(ellipse_pro = .98, #再画个.98的圆圈
                   #color='grey', #把这行注释掉，就是跟点一样的颜色
                   size=0.5, lty=1 ) 
p
#p+scale_color_nejm()  #新英格兰风格
#p+scale_color_lancet() #柳叶刀风格

#保存到pdf文件
ggsave("output/PCA_classic.pdf", width = 6, height = 4)
ggsave("output/PCA_classic.tiff", width = 6, height = 4)
