################################################################################
# 4th Franco-Austral workshop on bioinformatics applied to immunology
# Visium HD workshop
# Dataset: deOliveira et al. 2025, Nature Genetics
# GEO accession code: GSE280315
# Sample: P5 Human Colon Cancer (GSM8594569)

# We'll explore a Visium HD dataset, clean it, reduce its size for class
# (so laptops survive), cluster it two ways (standard vs spatial-aware with
# BANKSY), look at marker genes, run one deconvolution example (RCTD) and cell-
# cell interaction analysis with CellChat.
# This is a teaching script: parameters are for learning, not publications.
################################################################################

# ------------------------------- Libraries ------------------------------------

set.seed(1234) # Makes random steps repeatable across runs

library(Seurat) # core single-cell/spatial analysis (Load10X_Spatial, PCA, etc.) 
library(clustree)  # visualize how clusters split/merge across resolutions
library(Banksy) # spatially aware feature augmentation and clustering 
library(SeuratWrappers) # glue code to interoperate Seurat with other tools
library(spacexr) # RCTD decomposition of mixtures in spatial spots
library(tidyverse) # plotting/transforms (ggplot2, dplyr, etc.)
library(CellChat) # ligand–receptor communication inference 
library(jsonlite) # read Visium scalefactors JSON
library(presto) # fast differential expression; Seurat uses it internally
library(patchwork) # plot layouts (p1 | p2)

##############################################################################
######## Run this part of the script if you are on a > 32 GB computer ########
##############################################################################

# If you have lots of RAM, start from raw Visium HD outputs and make a “sketch”.
# Otherwise skip to “Workshop start” and load the pre-made sketch object.

# Load Visium HD (expects a folder with spatial image + H5 matrix).
# bin.size = 8 reads the 8 μm binned feature-barcode matrix if present. 
# (Docs: Seurat::Load10X_Spatial)

# Modify the directory according to the location of the data in your computer
crc5 <- Load10X_Spatial(data.dir = "/home/andres/ST_course/Oliveira_2025/GEO_CRC5_VHD/outs/",
                        bin.size = 8)

crc5$orig.ident <- "CRC5"

Idents(crc5) <- "orig.ident"

# ---------------------- QC (counts, genes, mito%) --------------------------

# Why: keep bins with “enough” signal (counts/genes) and not too high mito%
# (often a proxy for stressed/low-quality content). Dashed lines are didactic.

# Visual QC: counts (UMIs per 8 μm bin)

summary(crc5$nCount_Spatial.008um)

plot_hd1 <- VlnPlot(crc5, 
                    features = "nCount_Spatial.008um", 
                    pt.size = 0) +
  xlab("") +
  geom_hline(yintercept = c(45, 900),
             linetype = "dashed")


plot_hd1

plot_hd2 <- SpatialFeaturePlot(crc5, 
                               features = "nCount_Spatial.008um", 
                               pt.size.factor = 8)

plot_hd2

plot_hd3 <- crc5@meta.data %>%
  ggplot(aes(x=nCount_Spatial.008um)) +
  geom_density(alpha = 0.2) +
  scale_x_log10() +
  theme_classic() +
  ylab("Bin density") +
  xlab("Number of Counts (UMIs) / bin") +
  ggtitle('Pre-QC UMIs/Bin CRC5') +
  theme(plot.title = element_text(hjust = 0.5)) +
  geom_vline(xintercept = c(45, 900),
             linetype = "dashed")

plot_hd3

# print(plot_hd1 | plot_hd2 | plot_hd3)

# Visual QC: features (unique genes per 8 μm bin)

summary(crc5$nFeature_Spatial.008um)

plot_hd4 <- VlnPlot(crc5, 
                    features = "nFeature_Spatial.008um", 
                    pt.size = 0) +
  xlab("") +
  geom_hline(yintercept = c(30, 600),
             linetype = "dashed")

plot_hd4

plot_hd5 <- SpatialFeaturePlot(crc5, 
                               features = "nFeature_Spatial.008um", 
                               pt.size.factor = 8)

plot_hd5

plot_hd6 <- crc5@meta.data %>%
  ggplot(aes(x=nFeature_Spatial.008um)) +
  geom_density(alpha = 0.2) +
  scale_x_log10() +
  theme_classic() +
  ylab("Cell density") +
  xlab("Number of Genes / bin") +
  ggtitle('Pre-QC Genes/Bin CRC5') +
  theme(plot.title = element_text(hjust = 0.5)) +
  geom_vline(xintercept = c(30, 600),
             linetype = "dashed")

plot_hd6

# print(plot_hd4 | plot_hd5 | plot_hd6)

# Visual QC: mitochondrial percentage per 8 μm bin

crc5 <- PercentageFeatureSet(crc5,
                             pattern = "^MT-",
                             col.name = "mito_percent")

summary(crc5$mito_percent)

plot_hd7 <- VlnPlot(crc5, 
                    features = "mito_percent", 
                    pt.size = 0) +
  xlab("") +
  geom_hline(yintercept = 20,
                      linetype = "dashed")

plot_hd7

plot_hd8 <- SpatialFeaturePlot(crc5, 
                               features = "mito_percent", 
                               pt.size.factor = 8)

plot_hd8

plot_hd9 <- crc5@meta.data %>%
  ggplot(aes(x=mito_percent)) +
  geom_density(alpha = 0.2) +
  scale_x_log10() +
  theme_classic() +
  ylab("Bin density") +
  xlab("Mito % / bin") +
  ggtitle('Pre-QC Mitochondrial percentage/Bin CRC5') +
  theme(plot.title = element_text(hjust = 0.5)) +
  geom_vline(xintercept = 20,
             linetype = "dashed")

plot_hd9

# print(plot_hd7 | plot_hd8 | plot_hd9)

# Apply QC filters (teaching defaults; feel free to discuss alternatives)
crc5_subset <- subset(crc5, subset = nCount_Spatial.008um >= 45 &
                        nCount_Spatial.008um <= 900 &
                        nFeature_Spatial.008um >= 30 &
                        nFeature_Spatial.008um <= 600 &
                        mito_percent < 20)

# rm(crc5)
# gc()

# ------------------------- Create the sketch set ---------------------------

# Why: the full dataset is large; sketching selects a representative subset so
# laptops can keep up while preserving main patterns. (Seurat v5 sketch) 

# Log normalize data
crc5_subset <- NormalizeData(crc5_subset)

# Feature selection (which genes vary the most)
crc5_subset <- FindVariableFeatures(crc5_subset)

# Sketch 50,000 bins using LeverageScore
# Docs: Seurat::SketchData (v5)
crc5_subset <- SketchData(crc5_subset,
                          assay = "Spatial.008um",
                          ncells = 50000,
                          method = "LeverageScore",
                          sketched.assay = "sketch",
                          features = VariableFeatures(crc5_subset))
cells_sketch <- colnames(crc5_subset[["sketch"]])
crc5_sketch <- subset(crc5_subset, 
                      cells = cells_sketch)

# rm(crc5_subset)
# gc()

# This is the file that students will use for the workshop
saveRDS(crc5_sketch, file = "crc5_sketch.rds")

################################################################################
########################### Workshop start from here ###########################
################################################################################

# --------------------------- Section 1: Seurat -------------------------------
# Goal: compress the data (PCA), connect similar bins (neighbors), group them
# (clusters), and draw a 2D map (UMAP) to see structure.

# Load the sketch Seurat object
# Sketch file must be located in working directory
crc5_sketch <- readRDS("/home/andres/ST_course/Oliveira_2025/scRNA_atlas/crc5_sketch.rds")

# Feature selection (which genes vary the most)
crc5_sketch <- FindVariableFeatures(crc5_sketch)

# Checkpoint 1
# crc5_varfeat <- readRDS("crc5_varfeat.rds")

# Scale (puts genes on comparable ranges)
crc5_sketch <- ScaleData(crc5_sketch)

# Checkpoint 2
# crc5_scale <- readRDS("crc5_scale.rds")

# PCA (simplifies the dataset into key axes of variation)
crc5_sketch <- RunPCA(crc5_sketch, 
                      assay = "sketch", 
                      reduction.name = "pca.sketch")

# Checkpoint 3
# crc5_pca <- readRDS("crc5_pca.rds")

plot_hd10 <- ElbowPlot(crc5_sketch, 
                       ndims = 50, 
                       reduction = "pca.sketch")

plot_hd10

# Build the neighborhood graph & cluster
crc5_sketch <- FindNeighbors(crc5_sketch, 
                             assay = "sketch", 
                             reduction = "pca.sketch",
                             dims = 1:30)

# Checkpoint 4
# crc5_neighb <- readRDS("crc5_neighb.rds")

crc5_sketch <- FindClusters(crc5_sketch,
                            resolution = seq(0.1, 2, by = 0.1), # higher → more/smaller clusters
                            algorithm = 4, # Leiden in Seurat
                            random.seed = 1234)

# Checkpoint 5
# crc5_clust <- readRDS("crc5_clust.rds")

# clustree: shows how assignments change as resolution increases
plot_hd11 <- clustree(crc5_sketch, 
                      prefix = "sketch_snn_res.")

plot_hd11

Idents(crc5_sketch) <- "sketch_snn_res.0.6" # complete with desired resolution

# UMAP (2D map just to view patterns)
crc5_sketch <- RunUMAP(crc5_sketch,
                       reduction = "pca.sketch",
                       reduction.name = "umap.sketch",
                       return.model = TRUE,
                       dims = 1:30)

# Checkpoint 6
# crc5_umap <- readRDS("crc5_umap.rds")

plot_hd12 <- DimPlot(crc5_sketch,
                     group.by = "sketch_snn_res.0.6", # complete with desired resolution
                     reduction = "umap.sketch",
                     label = TRUE,
                     raster = FALSE)

plot_hd12

plot_hd13 <- SpatialDimPlot(crc5_sketch,
                            group.by = "sketch_snn_res.0.6", # complete with desired resolution
                            pt.size.factor = 15,
                            label = TRUE,
                            repel = TRUE)

plot_hd13

# print(plot_hd12 | plot_hd13)

# ---------------------- Section 2: BANKSY (spatial) --------------------------

# BANKSY uses neighborhood information (who is next to whom) so clusters
# better match the tissue architecture, not just gene values.
# Goal: include context from each bin’s neighbors so clusters better match
# tissue architecture.
# how many neighbors are considered

crc5_sketch <- RunBanksy(crc5_sketch,
                         lambda = 0.8, # weight on neighbor information (0 = none; ↑ → more spatial smoothing)
                         verbose = TRUE,
                         assay = "sketch",
                         slot = "data",
                         features = "variable",
                         k_geom = 50) # how many neighbors are considered

# Checkpoint 7
# crc5_banksy <- readRDS("crc5_banksy.rds")

DefaultAssay(crc5_sketch) <- "BANKSY"  # make it clear we now use BANKSY features

# PCA (simplifies the dataset into key axes of variation)
crc5_sketch <- RunPCA(crc5_sketch,
                      assay = "BANKSY",
                      reduction.name = "pca.banksy",
                      features = rownames(crc5_sketch))

# Checkpoint 8
# crc5_banksy_pca <- readRDS("crc5_banksy_pca.rds")

plot_hd14 <- ElbowPlot(crc5_sketch, 
                       reduction = "pca.banksy", 
                       ndims = 50)

plot_hd14

crc5_sketch <- FindNeighbors(crc5_sketch,
                             reduction = "pca.banksy",
                             dims = 1:30)

# Checkpoint 9
# crc5_banksy_neighb <- readRDS("crc5_banksy_neighb.rds")

crc5_sketch <- FindClusters(crc5_sketch,
                            resolution = seq(0.1, 2, by = 0.1),
                            algorithm = 4,
                            random.seed = 1234)

# Checkpoint 9
# crc5_banksy_clust <- readRDS("crc5_banksy_clust.rds")

# clustree: shows how assignments change as resolution increases
plot_hd15 <- clustree(crc5_sketch, prefix = "BANKSY_snn_res.")

plot_hd15

crc5_sketch <- RunUMAP(crc5_sketch,
                       reduction = "pca.banksy",
                       reduction.name = "umap.banksy",
                       dims = 1:30)

# Checkpoint 10
# crc5_banksy_umap <- readRDS("crc5_banksy_umap.rds")

# Pick one BANKSY resolution for the rest of the workshop
Idents(crc5_sketch) <- "BANKSY_snn_res.0.7"

plot_hd16 <- DimPlot(crc5_sketch,
                     reduction = "umap.banksy",
                     label = TRUE,
                     raster = FALSE)

plot_hd16

plot_hd17 <- SpatialDimPlot(crc5_sketch,
                            group.by = "BANKSY_snn_res.0.7",
                            pt.size.factor = 15,
                            label = TRUE,
                            repel = TRUE)

plot_hd17

# print(plot_hd16 | plot_hd17)

# Compare BANKSY

print(plot_hd12 | plot_hd16)

print(plot_hd13 | plot_hd17)

# ----------------- Section 3: Gene expression & markers ----------------------

# Goal: for each cluster, find genes that stand out (markers) and compare to
# a familiar list to guess likely cell identities. (Quick, not definitive)

DefaultAssay(crc5_sketch) <- "sketch"

degs_sketch <- FindAllMarkers(crc5_sketch,
                              only.pos = TRUE,
                              logfc.threshold = 0.25,
                              min.pct = 0.25,
                              group.by = "BANKSY_snn_res.0.7")

degs_sketch_sign <- degs_sketch %>%
  filter(p_val_adj < 0.05)

top3 <- degs_sketch_sign %>%
  group_by(cluster) %>%
  slice_head(n = 3) %>%
  ungroup()

plot_hd18 <- DotPlot(crc5_sketch,
                     group.by = "BANKSY_snn_res.0.5",
                     dot.min = 0.1,
                     features = unique(top3$gene)) +
  RotatedAxis()

plot_hd18

scrna_genes <- c("EPCAM","KRT8","KRT19","MUC2","MKI67",
                 "PECAM1","VWF","KDR","COL1A1","COL1A2","COL3A1","CLCA1","FCGBP",
                 "FAP", "ACTA2", "PDGFRA", "PDGFRB",
                 "PLIN1","PLIN4","ADIPOQ","S100B","ALPI","FABP1","APOA1","TFF3","PROX1",
                 "CPA3","CCR7","MYH11","TAGLN","CHGA","CHGB","S100A8",
                 "RGS5","COL15A1","POU2F3",
                 "PTPRC","CD3E","CD8A","CD4","TRAC", "TRBC1", "TRBC2", 
                 "PDCD1", "HAVCR2", "LAG3", "ITGAE","CXCR6", "NKG7", "GNLY", "PRF1",
                 "CD68","HLA-DRA","LYZ","CD86","TYROBP","FCER1G","CD14","FCGR3A","ITGAM","ITGAX",
                 "LILRA4", "XCR1", "CLEC9A", "BATF3", "CD1C", "LAMP3", "CLEC10A",
                 "CD79A","MS4A1","BANK1","CD19", "SDC1", "IGKC", "IGHG1")

plot_hd19 <- DotPlot(crc5_sketch,
                     group.by = "BANKSY_snn_res.0.7",
                     dot.min = 0.1,
                     features = scrna_genes) +
  RotatedAxis()

plot_hd19

plot_hd20 <- SpatialFeaturePlot(crc5_sketch, 
                                features = c("EPCAM", "CD8A"), 
                                pt.size.factor = 15)

plot_hd20

# Checkpoint 11
# degs_sketch <- read.csv("degs_sketch.csv")

# ------------------- Section 4: Deconvolution (RCTD) --------------------------

# Here we “ask” a scRNA-seq atlas what mix of cell types likely explains the
# gene signals in each spatial bin. This is illustrative (not a full pipeline).

# Load reference atlas
# Modify the directory according to the location of the data in your computer
crc_integrated <- readRDS("/home/andres/ST_course/Oliveira_2025/scRNA_atlas/referenceatlas_CRC.rds")

# Prepare query (our Visium HD sketch)
DefaultAssay(crc5_sketch) <- "sketch"
counts_hd <- crc5_sketch[["sketch"]]$counts
cells_hd <- colnames(crc5_sketch[["sketch"]])
coords <- GetTissueCoordinates(crc5_sketch)[cells_hd, 1:2]
query <- SpatialRNA(coords, counts_hd, colSums(counts_hd))

# Checkpoint 10
# query <- readRDS("query_rctd.rds")

# Prepare reference (the single-cell atlas)
Idents(crc_integrated) <- "seurat_clusters"
counts <- crc_integrated[["RNA"]]$counts
cluster <- as.factor(crc_integrated$seurat_clusters)
nUMI <- crc_integrated$nCount_RNA
cluster <- droplevels(cluster)
reference <- Reference(counts, cluster, nUMI)

# Checkpoint 10
# reference <- readRDS("reference_rctd.rds")

# Run RCTD (this section takes time)
RCTD <- create.RCTD(query, reference, max_cores = 4)
RCTD <- run.RCTD(RCTD, doublet_mode = "doublet")

# Checkpoint 11
# rctd <- readRDS("rctd.rds")

# Add results to Seurat metadata
crc5_sketch <- AddMetaData(crc5_sketch, metadata = RCTD@results$results_df)
crc5_sketch$first_type <- as.character(crc5_sketch$first_type)
crc5_sketch$first_type[is.na(crc5_sketch$first_type)] <- "Unknown"
Idents(crc5_sketch) <- "first_type"

# Spatial map of predicted main cell type
plot_hd21 <- SpatialDimPlot(crc5_sketch, 
                            group.by = "first_type", 
                            pt.size.factor = 15,
                            label = TRUE,
                            repel = TRUE)

plot_hd21

# Compare

print(plot_hd17 | plot_hd21)

################################################################################
###################### This section is only demonstrative ######################
################################################################################

# -------- Section 5: (Optional) Cell–cell communication (CellChat) -----------

# Goal: infer likely communication patterns between groups using curated
# ligand–receptor pairs; with spatial mode, we can limit to plausible neighbors.

# Extract expression data (log-normalized) and coordinates

Idents(crc5_sketch) <- "BANKSY_snn_res.0.7"

data_input <- GetAssayData(crc5_sketch,
                           layer = "data",
                           assay = "sketch")
spatial_locs <- GetTissueCoordinates(crc5_sketch,
                                     cols = c("imagerow", "imagecol"))
spatial_locs <- spatial_locs[,1:2]

# Visium HD pixel scaling (use 8μm bin; full-res diameter from scalefactors)
# Modify the directory according to the location of the data in your computer
scale_factors <- fromJSON(txt = "/home/andres/ST_course/Oliveira_2025/GEO_CRC5_VHD/outs/binned_outputs/square_008um/spatial/scalefactors_json.json")

# Approximate pixel diameter of 8μm “spot” at full-res image (adjust if needed)
spot_size <- 64
conversion_factor <- spot_size/scale_factors$spot_diameter_fullres
spatial_factors <- data.frame(ratio = conversion_factor,
                              tol = spot_size/2)
meta = data.frame(labels = Idents(crc5_sketch), 
                  samples = "CRC5", 
                  row.names = names(Idents(crc5_sketch)))

# Compute distance matrix (may be heavy)
spatial <- computeCellDistance(coordinates = spatial_locs, 
                               ratio = spatial_factors$ratio, 
                               tol = spatial_factors$tol)
cellchat <- createCellChat(object = data_input, 
                           meta = meta, 
                           group.by = "labels",
                           datatype = "spatial", 
                           coordinates = spatial_locs, 
                           spatial.factors = spatial_factors)

CellChatDB <- CellChatDB.human

plot_hd22 <- showDatabaseCategory(CellChatDB)
plot_hd22

glimpse(CellChatDB$interaction)
CellChatDB_sub <- subsetDB(CellChatDB)

# Modeling pipeline (spatial options explained in the docs)
# - distance.use = TRUE adds a distance effect
# - interaction.range/contact.range set spatial windows
# - type = 'truncatedMean' and trim = 0.1 reduce outlier influence
plan("multisession", workers = 4)
cellchat@DB <- CellChatDB_sub
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat, 
                                              variable.both = F)

cellchat <- computeCommunProb(cellchat, 
                              type = "truncatedMean", 
                              trim = 0.1,
                              distance.use = TRUE, 
                              interaction.range = 250, 
                              scale.distance = 0.01,
                              contact.dependent = TRUE, 
                              contact.range = 100)
cellchat <- filterCommunication(cellchat, 
                                min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

groupSize <- as.numeric(table(cellchat@idents))

# Checkpoint 12
# cellchat1 <- readRDS("cellchat1.rds")

plot_hd23 <- netVisual_circle(cellchat@net$count, 
                              vertex.weight = rowSums(cellchat@net$count), 
                              weight.scale = T, 
                              label.edge= F, 
                              title.name = "Number of interactions")

plot_hd23

plot_hd24 <- netVisual_circle(cellchat@net$weight, 
                              vertex.weight = rowSums(cellchat@net$weight), 
                              weight.scale = T, 
                              label.edge= F, 
                              title.name = "Interaction weights/strength")

plot_hd24

plot_hd25 <- netVisual_heatmap(cellchat, 
                               measure = "count", 
                               color.heatmap = "Blues")

plot_hd25

plot_hd26 <- netVisual_heatmap(cellchat, 
                               measure = "weight", 
                               color.heatmap = "Blues")

plot_hd26

# Check pathways
cellchat@netP$pathways

# Example pathway (only if present)
plot_hd27 <- netVisual_aggregate(cellchat, 
                                 signaling = "CXCL", 
                                 layout = "spatial", 
                                 edge.width.max = 2, 
                                 vertex.size.max = 1, 
                                 alpha.image = 0.01, 
                                 vertex.label.cex = 3.5)

plot_hd27

cellchat <- netAnalysis_computeCentrality(cellchat, 
                                          slot.name = "netP")

plot_hd28 <- netAnalysis_signalingRole_network(cellchat, 
                                               signaling = "CXCL", 
                                               width = 8, 
                                               height = 2.5, 
                                               font.size = 10)

plot_hd28

plot_hd29 <- netVisual_aggregate(cellchat, 
                                 signaling = "CXCL", 
                                 layout = "spatial", 
                                 edge.width.max = 2, 
                                 alpha.image = 0.01, 
                                 vertex.weight = "incoming", 
                                 vertex.size.max = 4, 
                                 vertex.label.cex = 3.5)

plot_hd29

# Checkpoint 13
# cellchat2 <- readRDS("cellchat2.rds")

################################################################################
############################## Workshop ends here ##############################
################################################################################

## ============================= FIGURE GUIDE ===================================
# How to read and interpret each figure (slide-ready bullets for students)
#
# QC
# plot_hd1 (VlnPlot counts): Each dot is a bin; violin shows distribution of UMIs per bin.
#   Dashed lines (45, 900) are didactic cutoffs. Look for long low tails (likely noise).
# plot_hd2 (SpatialFeaturePlot counts): Counts painted onto tissue. Bright = high UMIs.
#   Check whether high-count areas align with tissue (not background).
# plot_hd3 (Density counts): Global density of UMIs (log x-axis). Dashed lines = thresholds.
#
# plot_hd4 (VlnPlot genes): Distribution of detected genes per bin; dashed lines (30, 600).
# plot_hd5 (SpatialFeaturePlot genes): Genes/bin across tissue; look for tissue-aligned signal.
# plot_hd6 (Density genes): Global density of genes.
#
# plot_hd7 (VlnPlot mito%): Mitochondrial read percentages; dashed line at 20%.
#   High mito% bins often low-quality or stressed; we filter above 20%.
# plot_hd8 (SpatialFeaturePlot mito%): Spatial pattern of mito%; edge artifacts can appear.
# plot_hd9 (Density mito%): Global mito% distribution; ensure right tail isn’t dominant.
#
# Seurat (expression-only) clustering
# plot_hd10 (Elbow PCA sketch): Choose a reasonable number of PCs (elbow around where
#   the slope flattens). We later used PCs 1:30 as a teaching default.
# plot_hd11 (clustree sketch): How cluster labels change as resolution increases.
#   Clean vertical “trunks” = stable clusters; crossings/splits = sensitivity to resolution.
# plot_hd12 (UMAP sketch): Expression-only clusters in 2D. Good separation in gene space
#   doesn’t guarantee spatial coherence.
# plot_hd13 (SpatialDimPlot sketch): Expression-only clusters mapped to tissue. Mixed colors
#   indicate clusters are not spatially contiguous.
#
# BANKSY (spatial-aware) clustering
# plot_hd14 (Elbow PCA BANKSY): Same idea as plot_hd10 but in spatially augmented space.
# plot_hd15 (clustree BANKSY): Often looks “noisier” because spatial blending (λ)
#   softens boundaries; small resolution changes can reassign nearby bins.
# plot_hd16 (UMAP BANKSY): Clusters in BANKSY space; sometimes tighter or more blended.
# plot_hd17 (SpatialDimPlot BANKSY): Key view. BANKSY yields spatially contiguous,
#   histology-like domains—great for anatomical segmentation.
#
# Marker exploration
# plot_hd18 (DotPlot top3 markers per cluster): For each cluster, top up-regulated genes
#   by expression (color) and detection fraction (dot size). Use to name clusters.
# plot_hd19 (DotPlot curated markers): Quick sanity check of epithelial/immune/stroma markers
#   across clusters. Use patterns (e.g., EPCAM high, COL1A1 high) to annotate.
# plot_hd20 (SpatialFeaturePlot EPCAM, CD8A): Geography of two canonical markers to relate
#   clusters to tissue structures (tumor nests, immune areas).
#
# Deconvolution (RCTD)
# plot_hd21 (SpatialDimPlot first_type): For each bin, the most likely cell type inferred
#   from the scRNA-seq atlas. Compare with BANKSY map (plot_hd17) to assess plausibility.
#
# Cell–cell communication (CellChat)
# plot_hd22 (Circle plot – counts): Number of putative interactions between groups.
#   Edge thickness ~ number of LR pairs; node size ~ total outgoing/incoming counts.
# plot_hd23 (Circle plot – weights): Same idea, but strength (weight) instead of counts.
# plot_hd24 (Heatmap – counts): Sender (rows) to receiver (cols) interaction counts.
# plot_hd25 (Heatmap – weights): Sender→receiver interaction strengths.
# plot_hd26 (Spatial CXCL aggregate – if present): Tissue-context view of a pathway’s edges.
#   Look for edges along plausible interfaces (e.g., immune–tumor borders).
# plot_hd27 (Role network CXCL): Centrality-based roles (sender/receiver/modulator).
# plot_hd28 (Spatial CXCL, weighted): Like plot_hd26, but node sizing by incoming roles.
#
# Comparison panels
# (plot_hd12 | plot_hd16): UMAPs of sketch vs BANKSY. Differences reflect the definition
#   of “similarity”: expression-only vs expression+neighbor context.
# (plot_hd13 | plot_hd17): Spatial maps of sketch vs BANKSY. BANKSY should look smoother,
#   more anatomically coherent; sketch often looks patchy/mixed.
#
# ==============================================================================

sessionInfo()

# R version 4.5.1 (2025-06-13)
# Platform: x86_64-pc-linux-gnu
# Running under: Ubuntu 24.04.2 LTS

# Matrix products: default
# BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.0 
# LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.0  LAPACK version 3.12.0

# locale:
# LC_CTYPE=es_ES.UTF-8       LC_NUMERIC=C               LC_TIME=es_ES.UTF-8        LC_COLLATE=es_ES.UTF-8    
# LC_MONETARY=es_ES.UTF-8    LC_MESSAGES=es_ES.UTF-8    LC_PAPER=es_ES.UTF-8       LC_NAME=C                 
# LC_ADDRESS=C               LC_TELEPHONE=C             LC_MEASUREMENT=es_ES.UTF-8 LC_IDENTIFICATION=C       

# time zone: Etc/UTC
# tzcode source: system (glibc)

# attached base packages:
# stats     graphics  grDevices utils     datasets  methods   base     

# other attached packages:
# patchwork_1.3.2      presto_1.0.0         data.table_1.17.8    Rcpp_1.1.0           jsonlite_2.0.0      
# CellChat_2.2.0       igraph_2.1.4         SpaNorm_1.2.0        spacexr_2.2.1        SeuratWrappers_0.4.0
# Banksy_1.5.8         ggrepel_0.9.6        dittoSeq_1.20.0      future_1.67.0        lubridate_1.9.4     
# forcats_1.0.1        stringr_1.5.2        dplyr_1.1.4          purrr_1.1.0          readr_2.1.5         
# tidyr_1.3.1          tibble_3.3.0         tidyverse_2.0.0      scRepertoire_2.4.0   clustree_0.5.1      
# ggraph_2.2.2         ggplot2_4.0.0        Seurat_5.3.1.9999    SeuratObject_5.2.0   sp_2.2-0            
# Biobase_2.68.0       BiocGenerics_0.54.0  generics_0.1.4      

# loaded via a namespace (and not attached):
# IRanges_2.42.0              SpatialExperiment_1.18.1    R.methodsS3_1.8.2           dichromat_2.0-0.1          
# vroom_1.6.6                 goftest_1.2-3               vctrs_0.6.5                 spatstat.random_3.4-2      
# digest_0.6.37               png_0.1-8                   shape_1.4.6.1               registry_0.5-1             
# deldir_2.0-4                parallelly_1.45.1           magick_2.9.0                MASS_7.3-60.0.1            
# reshape2_1.4.4              httpuv_1.6.16               foreach_1.5.2               withr_3.0.2                
# xfun_0.53                   ggpubr_0.6.2                ellipsis_0.3.2              survival_3.5-8             
# memoise_2.0.1               MatrixModels_0.5-4          systemfonts_1.3.1           zoo_1.8-14                 
# GlobalOptions_0.1.2         pbapply_1.7-4               R.oo_1.27.1                 Formula_1.2-5              
# promises_1.3.3              evmix_2.12                  httr_1.4.7                  rstatix_0.7.3              
# globals_0.18.0              fitdistrplus_1.2-4          ps_1.9.1                    rstudioapi_0.17.1          
# UCSC.utils_1.4.0            miniUI_0.1.2                ggalluvial_0.12.5           processx_3.8.6             
# curl_7.0.0                  S4Vectors_0.46.0            polyclip_1.10-7             quadprog_1.5-8             
# enomeInfoDbData_1.2.14     SparseArray_1.8.1           xtable_1.8-4                desc_1.4.3                 
# doParallel_1.0.17           evaluate_1.0.5              S4Arrays_1.8.1              gitcreds_0.1.2             
# hms_1.1.3                   GenomicRanges_1.60.0        irlba_2.3.5.1               colorspace_2.1-2           
# hdf5r_1.3.12                ggnetwork_0.5.14            ROCR_1.0-11                 reticulate_1.43.0          
# spatstat.data_3.1-8         magrittr_2.0.4              lmtest_0.9-40               later_1.4.4                
# viridis_0.6.5               lattice_0.22-5              spatstat.geom_3.6-0         NMF_0.28                   
# future.apply_1.20.0         SparseM_1.84-2              scattermore_1.2             cowplot_1.2.0              
# matrixStats_1.5.0           RcppAnnoy_0.0.22            pillar_1.11.1               nlme_3.1-164               
# iterators_1.0.14            sna_2.8                     gridBase_0.4-7              compiler_4.5.1             
# RSpectra_0.16-2             stringi_1.8.7               tensor_1.5.1                SummarizedExperiment_1.38.1
# devtools_2.4.6              plyr_1.8.9                  crayon_1.5.3                abind_1.4-8                
# ggdendro_0.2.0              graphlayouts_1.2.2          bit_4.6.0                   codetools_0.2-19           
# textshaping_1.0.4           bslib_0.9.0                 GetoptLong_1.0.5            plotly_4.11.0              
# mime_0.13                   leidenbase_0.1.35           splines_4.5.1               circlize_0.4.16            
# fastDummies_1.7.5           quantreg_6.1                knitr_1.50                  utf8_1.2.6                 
# clue_0.3-66                 fs_1.6.6                    listenv_0.9.1               checkmate_2.3.3            
# evd_2.3-7.1                 pkgbuild_1.4.8              gsl_2.1-8                   ggsignif_0.6.4             
# RcppHungarian_0.3           Matrix_1.7-4                statmod_1.5.1               callr_3.7.6                
# tzdb_0.5.0                  svglite_2.2.1               tweenr_2.0.3                pkgconfig_2.0.3            
# pheatmap_1.0.13             network_1.19.0              tools_4.5.1                 cachem_1.1.0               
# aricode_1.0.3               viridisLite_0.4.2           fastmap_1.2.0               rmarkdown_2.30             
# scales_1.4.0                grid_4.5.1                  usethis_3.2.1               ica_1.0-3                  
# broom_1.0.10                sass_0.4.10                 coda_0.19-4.1               FNN_1.1.4.1                
# BiocManager_1.30.26         dotCall64_1.2               carData_3.0-5               RANN_2.6.2                 
# farver_2.1.2                tidygraph_1.3.1             yaml_2.3.10                 VGAM_1.1-13                
# MatrixGenerics_1.20.0       cli_3.6.5                   stats4_4.5.1                lifecycle_1.0.4            
# dbscan_1.2.3                uwot_0.2.3                  arrow_21.0.0.1              sessioninfo_1.2.3          
# backports_1.5.0             timechange_0.3.0            gtable_0.3.6                rjson_0.2.23               
# ggridges_0.5.7              progressr_0.16.0            limma_3.64.3                cubature_2.1.4             
# parallel_4.5.1              RcppHNSW_0.6.0              bit64_4.6.0-1               assertthat_0.2.1           
# Rtsne_0.17                  spatstat.utils_3.2-0        BiocNeighbors_2.2.0         jquerylib_0.1.4            
# spatstat.univar_3.1-4       R.utils_2.13.0              truncdist_1.0-2             lazyeval_0.2.2             
# shiny_1.11.1                htmltools_0.5.8.1           iNEXT_3.0.2                 sctransform_0.4.2          
# glue_1.8.0                  spam_2.11-1                 XVector_0.48.0              mclust_6.1.1               
# gridExtra_2.3               sccore_1.0.6                R6_2.6.1                    SingleCellExperiment_1.30.1
# labeling_0.4.3              cluster_2.1.6               rngtools_1.5.2              pkgload_1.4.1              
# stringdist_0.9.15           GenomeInfoDb_1.44.3         statnet.common_4.12.0       DelayedArray_0.34.1        
# tidyselect_1.2.1            ggforce_0.5.0               car_3.1-3                   leidenAlg_1.1.5            
# rsvd_1.0.5                  KernSmooth_2.23-22          S7_0.2.0                    htmlwidgets_1.6.4          
# ComplexHeatmap_2.24.1       RColorBrewer_1.1-3          rlang_1.1.6                 spatstat.sparse_3.1-0      
# spatstat.explore_3.5-3      remotes_2.5.0