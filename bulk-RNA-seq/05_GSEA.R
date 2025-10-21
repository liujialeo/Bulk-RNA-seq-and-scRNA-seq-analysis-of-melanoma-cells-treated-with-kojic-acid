### 作者：果子
### 更新时间：2021-06-22
### 微信公众号:果子学生信
### 私人微信：guotosky
### 个人博客: https://codingsoeasy.com/
### 个人邮箱：hello_guozi@126.com

rm(list = ls())
dir.create("output/GSEA_out_A375_2000_0") ###需要分别替换A375_2000_0 和A375_2000_0
##############################################################
### GSEA 分析
load(file = "output/DEseq2_A375_2000_0_Diff.Rdata")

library(dplyr)
gene_df <- res %>%
  dplyr::select(gene_id,logFC,gene) %>%
  ## 去掉NA
  filter(gene!="") %>%
  ## 去掉重复
  distinct(gene,.keep_all = T)

### 1.获取基因logFC
geneList <- gene_df$logFC
### 2.命名
names(geneList) = gene_df$gene
## 3.排序很重要
geneList = sort(geneList, decreasing = TRUE)

head(geneList)
library(clusterProfiler)


### 准备基因集
library(msigdbr)
msigdbr_species()
msigdbr_collections()
library(dplyr)
## Hallmarks gene set
h_df <- msigdbr(species = "Homo sapiens") %>% 
  filter(gs_cat == "H") %>% 
  dplyr::select(gs_name,gene_symbol)

y <- GSEA(geneList,TERM2GENE =h_df)
yd <- as.data.frame(y)
library(ggplot2)
dotplot(y,showCategory=15,split=".sign")+facet_grid(~.sign)
ggsave("output/GSEA_out_A375_2000_0/GSEA_dotploot_A375_2000_0.pdf", width = 9, height = 10)

### 自定义画图
ggplot(y, showCategory = 20, aes(NES, forcats::fct_reorder(tolower(gsub("HALLMARK_", "", Description)), NES))) + 
  geom_segment(aes(xend=0, yend = tolower(gsub("HALLMARK_", "", Description)))) +
  geom_point(aes(color=p.adjust, size = Count)) +
  scale_colour_gradientn(colours=c("#7fc97f","#984ea3")) +
  #scale_color_viridis_c(guide=guide_colorbar(reverse=TRUE)) +
  #scale_color_continuous(low='red', high='blue', guide=guide_colorbar(reverse=TRUE))+
  scale_size_continuous(range=c(2, 10)) +
  theme_bw() + 
  xlab("Normalized Enrichment Score") +
  ylab(NULL)
ggsave("output/GSEA_out_A375_2000_0/GSEA_dotploot_A375_2000_0.pdf", width = 6, height = 10)
ggsave("output/GSEA_out_A375_2000_0/GSEA_dotploot_A375_2000_0.tiff", width = 6, height = 10)

####################################################################
### 火山图展示
hallmarks <- h_df
y <- GSEA(geneList,TERM2GENE =hallmarks,pvalueCutoff = 1)
yd <- as.data.frame(y)
### 看整体分布
dotplot(y,showCategory=30,split=".sign")+facet_grid(~.sign)
y1 <- filter(y,p.adjust < 0.05)
dotplot(y1,showCategory=30,split=".sign")+facet_grid(~.sign)
yd1 <- as.data.frame(y1)

library(ggrepel)
yd$sig = ifelse(yd$p.adjust<0.05,ifelse(yd$NES>0,"pos","neg"),"none")
yd$sig = factor(yd$sig,levels = c("pos","neg","none"),
                labels = c("pos","neg","none"))

ggplot(yd,aes(-log10(p.adjust),NES)) + 
  geom_point(aes(color=sig,size = NES))+
  geom_vline(xintercept = -log10(0.05),lty=4,lwd=0.6,alpha=0.8)+
  geom_hline(yintercept = 0,lty=4,lwd=0.6,alpha=0.8)+
  ## 主题
  theme_bw()+
  theme(panel.border = element_blank(),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),   
        axis.line = element_line(colour = "black"))+
  #labs(x="log2 (fold change)",y="-log10 (q-value)")+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position='none')+
  ## 标签
  geom_text_repel(data=subset(yd, p.adjust < 0.05), 
                  aes(label=ID),col="black",
                  force        = 1.2,
                  nudge_x      = 0.3,
                  direction    = "y",
                  hjust        = 0,
                  segment.size = 0.3)
ggsave("output/GSEA_out_A375_2000_0/GSEA_dotploot_volcano_A375_2000_0.pdf", width = 15, height = 12)
#######单独画特定通路的GSEA图

library(enrichplot)
pathway.id = "HALLMARK_TNFA_SIGNALING_VIA_NFKB"
gseaplot2(y,color = "green",geneSetID = pathway.id,pvalue_table = T)
ggsave("output/GSEA_out_A375_2000_0/GSEA_TNFA_SIGNALING_VIA_NFKB.pdf", width = 12, height = 8)

pathway.id = "HALLMARK_P53_PATHWAY"
gseaplot2(y,color = "green",geneSetID = pathway.id,pvalue_table = T)
ggsave("output/GSEA_out_A375_2000_0/GSEA_HALLMARK_IL6_JAK_STAT3_SIGNALING.pdf", width = 12, height = 8)

###批量GSEA作图
### 新建文件夹，

for (i in 1:nrow(yd1) ) {
  print(i)
  pathway.id = yd1$ID[i]
  p = gseaplot2(y,color = "green",geneSetID = pathway.id,pvalue_table = T)
  ggsave(p, filename = paste0("output/GSEA_out_A375_2000_0/GSEA_",pathway.id,".pdf"), width = 12, height = 8)
  ggsave(p, filename = paste0("output/GSEA_out_A375_2000_0/GSEA_",pathway.id,".tiff"), width = 12, height = 8)
}

### cutting edge作图
if(!requireNamespace("ggnewscale",quietly = TRUE)){
  options("repos"=c(CRAN="https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
  install.packages("ggnewscale",update = F,ask = F)
}
##将yd1按照enrichmentSore升序排列
yd1 <- arrange(yd1,enrichmentScore)
##将y1中受到激活的通路筛选出来
y1_down <- filter(y,enrichmentScore > 0)
y1_down_df <- as.data.frame(y1_down)
##展示前五个通路
cnetplot(y1_down,showCategory = 5,foldChange = geneList,colorEdge = T)
ggsave("output/GSEA_out_A375_2000_0/GSEA_cnetplot_up_top5.pdf", width = 20, height = 20)


####提取特定通路的基因
GSEAset_genes <- yd1$core_enrichment[23]
GSEAset_genes
GSEAset_genes <- as.data.frame(unlist(strsplit(GSEAset_genes,split = "/"))) 

write.table(GSEAset_genes,file = paste0("output/GSEA_out_A375_2000_0/GSEAset_genes.csv") ,sep = ",",row.names = F)
###批量输出特定通路的基因列表
for (i in 1:nrow(yd1)) {
  print(i)
  GSEAset = yd1$ID[i]
  GSEAset_genes = yd1$core_enrichment[i]
  data = as.data.frame(unlist(strsplit(GSEAset_genes,split = "/")))
  write.table(data,file = paste0("output/GSEA_out_A375_2000_0/",GSEAset,".csv") ,sep = ",",row.names = F)
  
}



### 转录组数据还可以参考这个帖子
### https://mp.weixin.qq.com/s/7BBJGTlOa5i6YPMlrRqw2w
