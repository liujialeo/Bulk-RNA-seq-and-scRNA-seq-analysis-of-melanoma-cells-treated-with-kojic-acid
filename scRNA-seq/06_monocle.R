# 该代码用于进行拟时序分析

#加载分析使用的包
rm(list = ls())
library(Seurat)
library(monocle)
library(ggplot2)
library(cowplot)
library(Matrix)
library(dplyr)
scobj <- qs::qread("output/hamony_seurat_annotaion.qs")
#创建一个文件夹用于写分析结果

scobj$celltype <- Idents(scobj)
experiment.aggregate <- scobj
##使用monocle2进行拟时序分析
#构造表达及注释数据，提取CCA之后的数据
exp.matrix<-as(as.matrix(experiment.aggregate@assays$RNA@data), 'sparseMatrix')
feature_ann<-data.frame(gene_id=rownames(exp.matrix),gene_short_name=rownames(exp.matrix))
rownames(feature_ann)<-rownames(exp.matrix)
exp_fd<-new("AnnotatedDataFrame", data = feature_ann)
sample_ann<-experiment.aggregate@meta.data
rownames(sample_ann)<-colnames(exp.matrix)
exp_pd<-new("AnnotatedDataFrame", data =sample_ann)

#生成monocle对象
exp.monocle<-newCellDataSet(exp.matrix,phenoData =exp_pd,featureData =exp_fd,expressionFamily=negbinomial.size())
head(pData(exp.monocle))
head(fData(exp.monocle))

#计算sizefactor
exp.monocle <- estimateSizeFactors(exp.monocle)
exp.monocle <- estimateDispersions(exp.monocle)

#根据seurat cluster计算差异表达基因并挑选用于构建拟时序轨迹的基因
diff_test_res<-differentialGeneTest(exp.monocle,fullModelFormulaStr = "~seurat_clusters") 
ordering_genes<-row.names (subset(diff_test_res, qval < 0.01))
exp.monocle<-setOrderingFilter(exp.monocle, ordering_genes)
plot_ordering_genes(exp.monocle)

#DDRTree的方法降维并构建拟时序
exp.monocle<-reduceDimension(exp.monocle, max_components = 2, reduction_method = "DDRTree")
exp.monocle<-orderCells(exp.monocle)
colnames(pData(exp.monocle))

#修改monocle对象中的列名示例
names(pData(exp.monocle))[names(pData(exp.monocle))=="seurat_clusters"]="Cluster"

###保存结果
saveRDS(exp.monocle,file = "output/monocle_result.rds")
exp.monocle <- readRDS("output/monocle_result.rds")
#########################绘图
result.name <- "output"
#以state来展示
pdf(paste0("./",result.name,"/trajectory_state.pdf"),width = 16,height = 10)
plot_cell_trajectory(exp.monocle,color_by = "Cluster")
dev.off()

#以细胞类型来展示
pdf(paste0("./",result.name,"/trajectory_celltype.pdf"),width = 8,height = 5)
plot_cell_trajectory(exp.monocle, color_by = 'celltype') 
dev.off()

#分别展示每一个细胞类型的发育轨迹
pdf(paste0("./",result.name,"/trajectory_celltype_separate.pdf"),width = 16,height = 10)
plot_cell_trajectory(exp.monocle, color_by = 'celltype')+ facet_wrap(~celltype, nrow = 3) + NoLegend()+scale_color_nejm()
dev.off()

#展示拟时序分析的结果
pdf(paste0("./",result.name,"/Pseudotime.pdf"),width = 8,height = 5)
plot_cell_trajectory(exp.monocle, color_by = "Pseudotime")
dev.off()
#查看特定的gene在发育轨迹上的表达情况
pdf(paste0("./",result.name,"/5gene_trajectory.pdf"),width = 12,height = 6)
plot_cell_trajectory(exp.monocle,markers=c("KPNA2"),use_color_gradient=T)
dev.off()

#heatmap
all.markers <- readRDS(file = "output/Seurat_HSM_markers_annotation.rds")
top5=all.markers %>% group_by(cluster) %>% top_n(n = 100, wt = avg_log2FC)
sig_gene_names <- unique(top5$gene)
pseudotemporalplot<- plot_pseudotime_heatmap(exp.monocle[sig_gene_names,],
                                             num_clusters = 3,  #亚群数需要对应修改
                                             cores = 1,
                                             hmcols = NULL,
                                             show_rownames = T,
                                             return_heatmap = T)
pdf(paste0("./",result.name,"/monocle_heatmap.pdf"),width = 6,height = 8)
pseudotemporalplot
dev.off()

monocle::plot_cell_trajectory(exp.monocle, color_by = "Pseudotime")

###Visualize gene expression
my_genes <- c("MYC", "CCNA2", "KPNA2")



#将不同分组情况的拟时序轨迹图画到一起
plot1<-plot_cell_trajectory(exp.monocle, color_by = "celltype",cell_size=1)
# plot2<-plot_cell_trajectory(exp.monocle, color_by = "sample",cell_size=1)
# plot3<-plot_cell_trajectory(exp.monocle, color_by = "batch",cell_size=1)
plot4<-plot_cell_trajectory(exp.monocle, color_by = "State",cell_size=1)
plot5<-plot_cell_trajectory(exp.monocle, color_by = "Pseudotime",cell_size=1)
plot6 <- plot_cell_trajectory(exp.monocle,markers=my_genes,use_color_gradient=T)
pdf(paste0("./",result.name,"/trajectory_plot.pdf"),width = 16,height = 10)
CombinePlots(plots = list(plot1,plot5,plot6),legend = NULL,ncol = 2) 
dev.off()
rm(plot1,plot2,plot3,plot4,plot5,plot6)


library(ggsci)
# p1 <- plot_cell_trajectory(exp.monocle,color_by = "celltype")+scale_color_npg()
# p1
# ggsave("./output/pesudotime_celltype.pdf",width = 8,height = 6)

p2 <- plot_cell_trajectory(exp.monocle,color_by = "celltype")+scale_color_nejm()
p2
ggsave("./output/pesudotime_celltype.pdf",width = 8,height = 6)

# colour <- c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#F08080","#08519c")
p3 <- plot_complex_cell_trajectory(exp.monocle,x=1,y=2,color_by = "celltype")+
  scale_color_manual(values = colour)+
  scale_color_nejm()+
  theme(legend.title = element_blank())
p3
ggsave("./output/pesudotime_celltype_2.pdf",width = 8,height = 6)
##沿时间轴的细胞密度图
library(ggpubr)
df <- pData(exp.monocle)
View(df)
ggplot(df, aes(Pseudotime, fill = celltype, color = celltype)) +
  geom_density(
    bw = 0.5,
    size = 0.5,      # 边线粗细
    alpha = 0.5    # 填充透明度
  ) +
  scale_fill_nejm() +   # 替换成 NPG 色板
  scale_color_nejm() +  # 填充和描边都用 NPG 配色
  theme_classic()
ggsave("./output/pesudotime_celltye_indensity.pdf",width = 12,height = 8)

###指定基因可视化
#colour <- c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#F08080","#08519c")
s.genes <- c("MYC")
# p1 <- plot_genes_jitter(exp.monocle[s.genes,],grouping = "celltype",color_by = "celltype")
# p2 <- plot_genes_violin(exp.monocle[s.genes,],grouping = "celltype",color_by = "celltype")
p3 <- plot_genes_in_pseudotime(exp.monocle[s.genes,],color_by = "celltype")+
  scale_color_nejm()
  #scale_color_nejm()
  #scale_color_manual(values = colour)
p3
ggsave("./output/pesudotime_MYC_Jitterplot.pdf",width = 7,height = 4)


###拟时序展示单个基因表达量
colnames(pData(exp.monocle))
pData(exp.monocle)$MYC=log2(exprs(exp.monocle)['MYC',]+1)
p1 <- plot_cell_trajectory(exp.monocle,color_by = "MYC")+scale_color_gsea()
pData(exp.monocle)$CCNA2=log2(exprs(exp.monocle)['CCNA2',]+1)
p2 <- plot_cell_trajectory(exp.monocle,color_by = "CCNA2")+scale_color_gsea()
pData(exp.monocle)$KPNA2=log2(exprs(exp.monocle)['KPNA2',]+1)
p3 <- plot_cell_trajectory(exp.monocle,color_by = "KPNA2")+scale_color_gsea()
p1+p2+p3
ggsave("./output/pesudotime_MYC_CCNA2_KPNA2.pdf",width = 18,height = 6)
