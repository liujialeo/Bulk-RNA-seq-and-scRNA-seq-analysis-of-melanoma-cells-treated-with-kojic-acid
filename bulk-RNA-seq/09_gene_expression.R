rm(list = ls())
library(ggplot2)
### 加载表达数据，这是vst标准化后的数据
load(file = "output/exprSet_heatmap.Rdata")

exprSet_t <- as.data.frame(t(exprSet))
test <- exprSet_t[1:5,1:5]
# metadata <- data.table::fread("data/metadata.txt",data.table = F,header = F)
load(file = "output/metadata.Rdata")
exprSet_plot <- cbind(sample=metadata$group,exprSet_t)
test <- exprSet_plot[,1:10]

exprSet <- exprSet_plot

#成功后，尝试一下 TP53，ERBB2，ESR1，修改y的值就可以
ggplot(exprSet,aes(x=sample,y=PLK2))+
  geom_boxplot()


#试试你知道的gene，要注意这里没有非编码的gene

## 美图是个刚需，任何时候都需要，但是不用刻意去学
## 试试下面这个更加简洁的代码，你会有新的认识。
# 需要安装这个包
if(! require("ggstatsplot")) install.packages("ggstatsplot")

## 开始！！
library(ggstatsplot)
ggbetweenstats(data = exprSet, 
               x = sample, 
               y = MYC,
               title = "SUCLG2 in GSE3189")
###多个基因的表达量

test <- exprSet[1:10,1:10]
# index <- which(colnames(exprSet) %in% c("Nfkbia","Nfkbib","Nfkbie"))
# index <- which(colnames(exprSet) %in% c("Nfkbie","Il1a","Il6","Tnf","Tnfaip3",
#                                         "Nfkb1","Rel","Cxcl10","Tlr2","Icam1"))
genes <- data.table::fread(file = "output/MYC_TARGETS_V1.csv",data.table = F)
genes <- dput(genes$gene)
genes <- c("MYC")
index <- which(colnames(exprSet) %in% genes)
# index <- which(colnames(exprSet) %in% c("CDKN1A","GADD45A","SQSTM1","TNFAIP3","CLCF1",
#                                         "DUSP4","TNFSF9","NR4A2","CXCL3","MXD1","LIF",
#                                         "CEBPB","LAMB3"))
expr8 <- exprSet[c(1,index)]

expr_gather <- tidyr::gather(expr8,key = Genenames, value = Geneexpr,-c(sample))

class(expr_gather$sample)
expr_gather$sample <- factor(expr_gather$sample,levels=c("A375_0","A375_2000","A375_4000","A2058_0","A2058_2000","A2058_4000"),ordered = TRUE)

library(ggplot2)
# 箱线图,分基因查看癌和癌旁

ggplot(
  expr_gather, 
  aes(x = sample, y = Geneexpr,color=sample)
) +
  geom_boxplot()+
  facet_wrap(~Genenames,nrow = 5)

####################################调整配色R包！
if(!require(paletteer))install.packages("paletteer")
if(!require(scico))install.packages('scico')
if(!require(nord))install.packages('nord')
library(paletteer)
paletteer_c("scico::berlin", n = 10)
library(ggpubr)

library(ggsignif)
my_comparisons=list(c("A375_0","A375_2000"),c("A375_0","A375_4000"),c("A375_2000","A375_4000"))
# 箱线图,分基因查看癌和癌旁

ggplot(
  expr_gather, 
  aes(x = sample, y = Geneexpr,color=sample)
) +
  geom_boxplot()+
  facet_wrap(~Genenames,nrow = 1) +
  #scale_color_paletteer_d("basetheme::minimal")
  scale_color_manual(values = c("#ef3e2f","#4daf4a","#984ea3"))+
  geom_jitter(position = position_jitter(0.4), alpha = 0.6, size=3)+
  #theme_classic()+
  #geom_signif(color="black",comparisons=my_comparisons,map_signif_level=T,test=t.test) 
  stat_compare_means(comparisons = my_comparisons, label = "p.signif",method = "t.test")

#保存到pdf文件
ggsave("output/MYC_TARGETS_V1_gene_expression.pdf", width = 5, height = 4)
# ggsave("output/TNF_signaling_gene_expression.pdf", width = 10, height = 8)
# ggsave("output/TNF_signaling_gene_expression.tiff", width = 10, height = 8)

# ggsave("output/Ikbs_gene_expression.pdf", width = 5, height = 3)

##绘制特定通路的热图
rm(list = ls())
### 加载表达数据，这是vst标准化后的数据
load(file = "output/exprSet_heatmap.Rdata")
genes <- data.table::fread(file = "output/GSEA_out_A375_2000_0/HALLMARK_MYC_TARGETS_V1.csv",data.table = F)
colnames(genes) <- "gene"
### 加载热图的R包
library(pheatmap)
### 用名称提取部分数据用作热图绘制
heatdata <- exprSet[genes$gene,]

### 制作一个分组信息用于注释
load(file = "output/metadata.Rdata")

annotation_col <- data.frame(group=metadata$group)
rownames(annotation_col) <- metadata$sample
annotation_col$group <- factor(annotation_col$group,levels = c("A375_0","A375_2000","A375_4000"))
### 直接作图
library(ComplexHeatmap)
library(circlize)

# 1. 标准化数据
heatdata_scaled <- t(scale(t(heatdata)))
heatdata_scaled[is.na(heatdata_scaled)] <- 0

# 2. 标注基因
genelist <- c("CCNA2","CDC20", "KPNA2","MAD2L1")
index <- which(rownames(heatdata_scaled) %in% genelist)
labs <- rownames(heatdata_scaled)[index]
lab_anno <- rowAnnotation(marked_genes = anno_mark(
  at = index,
  labels = labs,
  labels_gp = gpar(fontsize = 10),
  lines_gp = gpar()
))

# 3. 样本注释
# 原色 + 50% 透明度
library(scales)
group_colors <- structure(c(
  alpha("#ef3e2f", 0.5),   # 红
  alpha("#4daf4a", 0.5),   # 绿
  alpha("#984ea3", 0.5)    # 紫
), names = c("A375_0", "A375_2000", "A375_4000"))
ha_col <- HeatmapAnnotation(group = annotation_col$group,
                            col = list(group = group_colors))

# 4. 自动颜色
col_fun <- colorRamp2(quantile(heatdata_scaled, probs = c(0.01, 0.5, 0.99)),
                      c("blue", "white", "red"))

# 5. 设置热图尺寸
n_genes <- nrow(heatdata_scaled)
n_samples <- ncol(heatdata_scaled)
heatmap_height <- unit(n_genes * 1, "mm")     # 每行5mm
heatmap_width <- unit(n_samples * 8, "mm")    # 每列4mm
column_split = annotation_col$group
# 6. 绘图
Heatmap(heatdata_scaled,
        name = "Z-score",
        col = col_fun,
        column_split = column_split,
        cluster_rows = TRUE,
        cluster_columns = FALSE,
        show_row_dend = FALSE,
        show_row_names = FALSE,
        show_column_names = FALSE,
        top_annotation = ha_col,
        right_annotation = lab_anno,
        row_names_gp = gpar(fontsize = 6),
        column_names_gp = gpar(fontsize = 8),
        #rect_gp = gpar(col = "white"),
        height = heatmap_height,
        width = heatmap_width)
### 加载R包
library(export)
### 导成PPT可编辑的格式
graph2ppt(file="output/heatmap_MYC_target_V1.pptx")
