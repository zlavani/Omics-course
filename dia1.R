getwd()
setwd("D:/Lorenzo/Cursos/SAI/files/")
getwd()
list.files()
list.files("scTCR_workshop_data_2025")

library(tidyverse)
library(cowplot)
library(Seurat)
library(clustree)
set.seed(123)
list.files('GSE280311_P5CRC')

tumor1.data<- Read10X_h5(filename = "GSE280311_P5CRC/GSM8594537_P2L1_P5CRC_BC3_count_filtered_feature_bc_matrix.h5")
tumor1.data %>% dim()
tumor1.data %>% head()

tumor1 <- CreateSeuratObject(
          counts = tumor1.data,
          project = "tumor1",
          min.cells = 3, #gen expresado en solo 3 cel
          min.features = 200 # celulas con menos de 200 genes
          )
tumor1
tumor1[["percent.mt"]] <- PercentageFeatureSet(tumor1,
                                               pattern ="^MT-" )

VlnPlot(tumor1, features = c("nFeature_RNA","nCount_RNA","percent.mt"),ncol = 3)
# Graficamente vemos las min cel con 3 genes, 
# count de cant celulas con 200 genes al menos
# y mitocondirales

tumor.qc <- FetchData(tumor1 , vars = c("nFeature_RNA","nCount_RNA","percent.mt"))
tumor.qc %>% ggplot()+ geom_histogram(aes(x=nCount_RNA),bins=10)
tumor.qc %>% ggplot()+ geom_histogram(aes(x=percent.mt),bins=500)

FeatureScatter(tumor1, feature1 = "nCount_RNA",feature2 = "percent.mt")

FeatureScatter(tumor1, feature1 = "nCount_RNA",feature2 = "nFeature_RNA")

tumor.qc %>% ggplot() + geom_point(aes(nCount_RNA,percent.mt))+
  geom_hline(yintercept = 10, linetype = "dashed", color ="red") 


#sacamos muerte
tumor1 <- subset(tumor1, subset = percent.mt < 10 )

tumor1
# solo 40 cels

tumor1 <- FindVariableFeatures(tumor1,selection.method = "vst", nfeatures = 2000)

# vemos top genes
top10 <- head(VariableFeatures(tumor1),10)
top10

plot1 <- VariableFeaturePlot(tumor1)
LabelPoints(plot = plot1, points = top10, repel = T,xnudge = 0,ynudge = 0)+
  theme(legend.position = "none")
VariableFeaturePlot(tumor1) + theme(legend.position = "none")

# Normalizacion
tumor1 <- NormalizeData(tumor1, normalization.method = "LogNormalize",
                        scale.factor = 10000)
all.genes <- rownames(tumor1)
tumor1 <- ScaleData(tumor1, features = all.genes)

tumor1 <- RunPCA(tumor1, features = VariableFeatures(tumor1))
DimPlot(tumor1, reduction = "pca")


FeaturePlot(tumor1, features = c("nCount_RNA"))


DimHeatmap(tumor1,dims = 1,cells = 500, balanced = T)
DimHeatmap(tumor1,dims = 1:5,cells = 500, balanced = T)
ElbowPlot(tumor1)


# COn los dos primeros CPA es ridiculo hacer esto
tumor1 <- RunUMAP(tumor1,dims = 1:2, verbose = F)
DimPlot(tumor1, label = T)+NoLegend()

# COn los tres primeros CPA 
tumor1 <- RunUMAP(tumor1,dims = 1:3, verbose = F)
DimPlot(tumor1, label = T)+NoLegend()

# COn los dos primeros CPA 
tumor1 <- RunUMAP(tumor1,dims = 1:15, verbose = F)
DimPlot(tumor1, label = T)+NoLegend()

FeaturePlot(tumor1, features = c("percent.mt"))

FeaturePlot(tumor1, features = c("PC_1"))
FeaturePlot(tumor1, features = c("PC_2"))
FeaturePlot(tumor1, features = c("PTPRC"))
FeaturePlot(tumor1, features = c("FAP"))
FeaturePlot(tumor1, features = c("EPCAM"))

# Vecinos mas cercanos
tumor1 <- FindNeighbors(tumor1,dims = 1:15)
tumor1 <- FindClusters(tumor1)
DimPlot(tumor1, reduction = "umap")
tumor1 <- FindClusters(tumor1,resolution = 0.25)
clustree(tumor1,prefix = "RNA_snn_res.")

# miramos en detalle el cluster 0
cluster0.markers <- FindMarkers(tumor1, ident.1=0, min.pct = 0.25)
head(cluster0.markers)
FeaturePlot(tumor1,features = "PHGR1")


# miramos en detalle el cluster 1
cluster1.markers <- FindMarkers(tumor1, ident.1=1, min.pct = 0.25,
                                only.pos=T)
head(cluster1.markers)
FeaturePlot(tumor1,features = "PHGR1")
# Veamos todo
tumor1.markers <- FindAllMarkers(tumor1, only.pos = T,
                                 min.pct = 0.25,logfc.threshold = 0.25 )
topMarkers <- tumor1.markers %>% group_by(cluster) %>% top_n(
  n=10,wt = avg_log2FC)
DoHeatmap(tumor1,features = topMarkers$gene) + NoLegend()
topMarkers$gene
FeaturePlot(tumor1,features = "MKI67")


# # # # # 
list.files("GSE280311_P5NAT")
healthy1.data <- Read10X_h5(filename ="GSE280311_P5NAT/GSM8594541_P3L1_P5NAT_BC3_count_filtered_feature_bc_matrix.h5")
healthy1 <- CreateSeuratObject(counts = healthy1.data,
                               project="healthy1",
                               min.cells = 3,
                               min.features = 200
                               )

healthy1[["percent.mt"]]<- PercentageFeatureSet(healthy1,pattern ="^MT-" )
healthy1 <- subset(healthy1,subset = percent.mt<10)

healthy1
tnMrg <- merge(tumor1,healthy1,add.cell.ids=c("tumor1","healthy1"),
               project="CRCptnt5")
tnMrg
table(tnMrg$orig.ident)

VlnPlot(tnMrg,features = c("nFeature_RNA","nCount_RNA","percent.mt"),
                           ncol=3,group.by="orig.ident")
tnMrgNorm <- FindVariableFeatures(tnMrg, selection.method = "vst",
                                  nfeatures = 2000)
tnMrgNorm <- NormalizeData(tnMrgNorm,
                           normalization.method = "LogNormalize",
                           scale.factor = 10000)
tnMrgNorm <- ScaleData(tnMrgNorm, features = all.genes)
tnMrgNorm <- RunPCA(tnMrgNorm,verbose = F)
DimPlot(tnMrgNorm,reduction ="pca", group.by = "orig.ident")
tnMrgNorm <- RunUMAP(tnMrgNorm, dims=1:20,verbose=F)
DimPlot(tnMrgNorm,reduction ="umap", group.by = "orig.ident")
FeaturePlot(tnMrgNorm, features= c("CEACAMS","PTPRC"))
tnlist <- SplitObject(tnMrgNorm, split.by = "orig.ident")
tnlist <- lapply(x=tnlist,FUN = function(x){
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x,selection.method = "vst", nfeatures = 2000)
})

tn <- FindIntegrationAnchors(objects.list =tnList, dims = 1:20)