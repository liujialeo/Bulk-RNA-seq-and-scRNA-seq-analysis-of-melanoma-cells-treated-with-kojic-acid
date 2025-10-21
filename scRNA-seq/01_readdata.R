rm(list = ls())
library(Seurat)
dir.create("output")

# 读取数据
seurat_data <- Read10X_h5("GSM6622299_CM1_filtered_feature_bc_matrix.h5")
# 创建 Seurat 对象
scobj <- CreateSeuratObject(counts = seurat_data)
### metadata 增加分组信息
metadata = scobj@meta.data
scobj@meta.data$group = "CM1"
saveRDS(scobj,file = "output/CM1_seurat.rds")

# 读取数据
seurat_data <- Read10X_h5("GSM6622300_CM2_filtered_feature_bc_matrix.h5")
# 创建 Seurat 对象
scobj <- CreateSeuratObject(counts = seurat_data)
### metadata 增加分组信息
metadata = scobj@meta.data
scobj@meta.data$group = "CM2"
saveRDS(scobj,file = "output/CM2_seurat.rds")

# 读取数据
seurat_data <- Read10X_h5("GSM6622301_CM3_filtered_feature_bc_matrix.h5")
# 创建 Seurat 对象
scobj <- CreateSeuratObject(counts = seurat_data)
### metadata 增加分组信息
metadata = scobj@meta.data
scobj@meta.data$group = "CM3"
saveRDS(scobj,file = "output/CM3_seurat.rds")
