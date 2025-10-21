#使用国内镜像安装包
#options("repos"= c(CRAN="https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
#options(BioC_mirror="http://mirrors.ustc.edu.cn/bioc/")
rm(list = ls())
library(ggplot2)
library(ggrepel)
#library(ggthemes)
library(dplyr)
### 加载差异基因列表
load(file = "output/DEseq2_A375_4000_2000_Diff.Rdata")

ensemble_symbol = res %>% 
  filter(gene !="") %>%
  arrange(desc(baseMean)) %>% #把表达量的平均值按从大到小排序
  distinct(gene,.keep_all = T)# gene留下第一个

  
rownames(ensemble_symbol) <- ensemble_symbol$gene

data <- ensemble_symbol



## logFC，P.Value，gene
p1 <- ggplot(data=data, aes(x=logFC, y =-log10(P.Value))) +
  ## 三个部分分别画点
  geom_point(data=subset(data,abs(data$logFC) <= 1),aes(size=abs(logFC)),color="black",alpha=0.05) +
  geom_point(data=subset(data,data$P.Value<0.05 & data$logFC > 0.3),aes(size=abs(logFC)),color="#d38283",alpha=0.5) +
  geom_point(data=subset(data,data$P.Value<0.05 & data$logFC < -0.3),aes(size=abs(logFC)),color="#4b9b87",alpha=0.5) +
  ## 画线
  geom_hline(yintercept = -log10(0.05),lty=4,lwd=0.6,alpha=0.8)+
  geom_vline(xintercept = c(0.3,-0.3),lty=4,lwd=0.6,alpha=0.8)+
  ## 主题
  theme_bw()+
  theme(panel.border = element_blank(),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),   
        axis.line = element_line(colour = "black"))+
  labs(x="log2 (fold change)",y="-log10 (q-value)")+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position='none')#+
  ## 标签
  geom_text_repel(data=subset(data, abs(logFC) > 3), aes(label=gene),col="black",alpha = 0.8)
p1

# 突出展示感兴趣的基因
selectedGeneID <- as.data.frame(c("Il1a","Tnf","Il6","Tnfaip3","Nfkb1",
                                  "Rel","Nfkbie","Cxcl10","Tlr2","Icam1"))
colnames(selectedGeneID)[1] <- "gsym"
rownames(selectedGeneID) <- selectedGeneID[,1]
head(selectedGeneID)

# 提取感兴趣的基因的差异分析结果
ensemble_symbol$gsym <- row.names(ensemble_symbol)
selectgenes <- merge(selectedGeneID, ensemble_symbol, by = "gsym")
head(selectgenes)

# 基因名的颜色，需大于等于pathway的数量，这里自定义了足够多的颜色
mycol <- c("darkgreen","chocolate4","blueviolet","#223D6C","#D20A13","#088247","#58CDD9","#7A142C","#5D90BA","#431A3D","#91612D","#6E568C","#E0367A","#D8D155","#64495D","#7CC767")

colnames(selectgenes)[1] <- "label"
# 突出显示候选基因
p2 <- p1 + 
  # 在感兴趣的基因外面画个黑色圈
  geom_point(data = selectgenes, alpha = 1, size = 5, shape = 1, 
             stroke = 1, #圈粗细
             color = "brown") +
  
  # 显示感兴趣的基因的基因名
  scale_color_manual(values = mycol) + 
  geom_text_repel(data = selectgenes, 
                  label = selectgenes$label,
                  show.legend = FALSE, #不显示图例
                  size = 5, box.padding = unit(0.35, "lines"), 
                  point.padding = unit(0.3, "lines")) +
  guides(color=guide_legend(title = NULL)) 

p2

#保存到pdf文件
ggsave("output/volcano_A375_4000_0.pdf", width = 6, height = 6)

selectgenes_up <- res %>%
  filter(adj.P.Val < 0.05, logFC > 0.3)

selectgenes_down <- res %>%
  filter(adj.P.Val < 0.05, logFC < -0.3)
