################################################
################################################
### 作者：果子
### 更新时间：2021-08-31
### 微信公众号:果子学生信
### 私人微信：guotosky
### 个人博客: https://codingsoeasy.com/
### 个人邮箱：hello_guozi@126.com

rm(list = ls())
### 加载表达数据，这是vst标准化后的数据
load(file = "output/exprSet_heatmap.Rdata")
exprSet <- as.data.frame(t(exprSet))
test <- exprSet[1:6,1:6]


##1.设定容器
correlation <- data.frame()
##2.准备数据

data <- exprSet
test <- data[1:6,1:6]
##3.获取基因列表
genelist <- colnames(data)
##4.指定基因
gene <- "KPNA2"
genedata <- as.numeric(data[,gene])
##5.开始for循环
for(i in 1:length(genelist)){
  ## 1.指示
  print(i)
  ## 2.计算
  dd = cor.test(genedata,as.numeric(data[,i]),method="spearman")
  ## 3.填充
  correlation[i,1] = gene
  correlation[i,2] = genelist[i]
  correlation[i,3] = dd$estimate
  correlation[i,4] = dd$p.value
}

colnames(correlation) <- c("gene1","gene2","cor","p.value")

## 排序
library(dplyr)
genelist = correlation$cor
names(genelist) = correlation$gene2
genelist = sort(genelist,decreasing = T)
head(genelist)
##############################
## 基因集 
library(msigdbr)
h_df <- msigdbr(species = "Homo sapiens") %>% 
  filter(gs_cat == "C2") %>% 
  dplyr::select(gs_name,gene_symbol)
###相关性作图
library(ggstatsplot)
library(ggplot2)
ggscatterstats(data = exprSet, 
               
               y = KPNA2, 
               
               x = CDC20,
               
               centrality.para = "mean",                              
               
               margins = "both",                                         
               
               xfill = "#CC79A7", 
               
               yfill = "#009E73", 
               
               marginal.type = "histogram",
               
               title = "Relationship between PDCD1 and IL2RG")


#################################
## enrichr
## 选取一定数目上调基因
upgene = head(names(genelist),2000)
## 选取一定数目下调基因
dngene = tail(names(genelist),2000)
## 输入文件
gcSample = list(up = upgene,down = dngene,all = c(upgene,dngene))

## 万能代码！！
library(clusterProfiler)
xx <- compareCluster(gcSample,
                     fun="enricher",
                     TERM2GENE = h_df)

library(clusterProfiler)
library(ggplot2)
# 只保留基因集名称包含 "proliferation" 的条目
xx@compareClusterResult <- xx@compareClusterResult[grep("proliferation", xx@compareClusterResult$Description, ignore.case = TRUE), ]
## 作图,
p1 <- dotplot(xx)
p1
p2 <- p1+ scale_color_continuous(low="#BF3EFF",high = "#00FF00")
p2
#保存到pdf文件
ggsave("output/KPNA2_correlation_KEGG.pdf", width = 10, height = 8)
ggsave("output/KPNA2_correlation_KEGG.tiff", width = 10, height = 8)


#################################
## GSEA
y <- GSEA(genelist,TERM2GENE = h_df)
yd <- as.data.frame(y)
library(ggplot2)
# 只保留基因集名称包含 "proliferation" 的条目
y@result <- y@result[grep("proliferation", y@result$Description, ignore.case = TRUE), ]

###气泡图
dotplot(y,showCategory=10,split=".sign")+facet_grid(~.sign)+ scale_color_continuous(low="#BF3EFF",high = "#00FF00")
#保存到pdf文件
ggsave("output/KPNA2_correlation_GSEA.pdf", width = 10, height = 8)
ggsave("output/KPNA2_correlation_GSEA.tiff", width = 10, height = 8)

####柱状图
# 展现前6个上调通路和6个下调通路
#down_k <- y[tail(order(y$enrichmentScore,decreasing = F)),];down_k$group=-1
#up_k <- y[head(order(y$enrichmentScore,decreasing = F)),];up_k$group=1

##将富集分数大于0.4或者小于-0.3的提取出来作图
down_k <- y[y$enrichmentScore<0,];down_k$group=-1
up_k <- y[y$enrichmentScore>0.4,];up_k$group=1
dat=rbind(up_k,down_k)
colnames(dat)
dat$pvalue = -log10(dat$pvalue)
dat$pvalue=dat$pvalue*dat$group 
dat=dat[order(dat$pvalue,decreasing = F),]
# gsea分析结果p7
p7<- ggplot(dat, aes(x=reorder(Description,order(pvalue, decreasing = F)), y=pvalue, fill=group)) + 
  geom_bar(stat="identity") + 
  scale_fill_gradient(low="#34bfb5",high="#ff6633",guide = FALSE) + 
  scale_x_discrete(name ="Pathway names") +
  scale_y_continuous(name ="log10(P-value)") +
  coord_flip() + 
  theme_ggstatsplot()+
  theme(plot.title = element_text(size = 15,hjust = 0.5),  
        axis.text = element_text(size = 12,face = 'bold'),
        panel.grid = element_blank())+
  ggtitle("Pathway Enrichment") 
p7

####通路名有HALLMARK_，感觉太难看，去掉，用separate函数，切割,用gsub去除_
library(tidyr)
library(stringr)

dat_col <- separate(dat, Description, into= c("hallmark", "Description"), sep = 9)

abc <- dat_col$Description[1]
abc <- gsub("_", " ",abc)
abc <- tolower(abc)
str_to_title(abc)

##批量操作
for (i in 1:nrow(dat_col)) {
 print(i)
 dat_col$Description[i] <- gsub("_", " ",dat_col$Description[i])
 dat_col$Description[i] <- tolower(dat_col$Description[i])
 dat_col$Description[i] <- str_to_title(dat_col$Description[i])
 
}

# gsea分析结果p7
p9<- ggplot(dat_col, aes(x=reorder(Description,order(pvalue, decreasing = F)), y=pvalue, fill=group)) + 
  geom_bar(stat="identity") + 
  scale_fill_gradient(low="#34bfb5",high="#ff6633",guide = FALSE) + 
  scale_x_discrete(name ="Pathway names") +
  scale_y_continuous(name ="log10(P-value)") +
  coord_flip() + 
  theme_ggstatsplot()+
  theme(plot.title = element_text(size = 15,hjust = 0.5),  
        axis.text = element_text(size = 12,face = 'bold'),
        panel.grid = element_blank())+
  ggtitle("Pathway Enrichment") 
p9
#保存到pdf文件
ggsave("output/CDC20_correlation_GSEA_2.pdf", width = 10, height = 8)
ggsave("output/CDC20_correlation_GSEA_2.tiff", width = 10, height = 8)

#具体看上面条形图里面的每个通路的gsea分布情况p8,多个通路作图
library(enrichplot)
p8 <- gseaplot2(y, geneSetID = rownames(down_k))+
  gseaplot2(y, geneSetID = rownames(up_k))
p8

##############通路单独做图
library(enrichplot)
pathway.id = "HALLMARK_IL6_JAK_STAT3_SIGNALING"
gseaplot2(y,color = "red",geneSetID = pathway.id,pvalue_table = T)
pathway.id = "HALLMARK_ALLOGRAFT_REJECTION"
gseaplot2(y,color = "red",geneSetID = pathway.id,pvalue_table = T)

## R 包和网站 GTBA
## 如何用?
## 单基因批量相关性分析的妙用
## https://mp.weixin.qq.com/s/TfE2koPhSkFxTWpb7TlGKA
## 单基因批量相关性分析的GSEA
## https://mp.weixin.qq.com/s/sZJPW8OWaLNBiXXrs7UYFw