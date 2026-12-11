########################################
# BIOL 170 Final Project
# Single-Cell RNA Sequencing (scRNA-seq) Data Analysis
# Date: 2026-11-19 to 2026-12-10
# Script by: Evan Hackstadt

# Dataset from paper:

# Ziegler C, Miao V, Owings A ...
# Impaired local intrinsic immunity to SARS-CoV-2 infection in severe COVID-19
# Cell, 2021; 184, 4713-4733.e22
# https://doi.org/10.1016/j.cell.2021.07.023

###############################################################################

# Set working directory
setwd("/Users/evan/Code/BIOL 170/project-final/")

# Install Seurat if yet installed
# install.packages("Seurat", dependencies = TRUE)

# Load the packages you'll need today
library(Seurat)

require(data.table)
require(ggplot2)
require(dplyr)
require(randomForest)
require(e1071)

###############################################################################



###############################################################################

# 0. PREPARE DATA

# THIS IS A ONE-TIME DATA INGESTION STEP
# IT DOES NOT HAVE TO BE RERUN AFTER THE RDS CHECKPOINT IS SAVED

###############################################################################



########################################
# 0.1. Load raw --> sparse matrix

# raw file is large, so use fread()
d_raw = fread("data/expression/20210220_NasalSwab_RawCounts.txt")
dim(d_raw)
d_raw[1:5, 1:5]    # rows are genes, cols are patient cells

genes = d_raw[[1]]
d_raw[, 1 := NULL]
d_raw[1:5, 1:5]

# convert to sparse matrix
m_raw = as.matrix(d_raw)
rownames(m_raw) = make.unique(genes)
m_raw = Matrix::Matrix(m_raw, sparse = TRUE)

# free memory
rm(d_raw)
gc()

# End block
########################################


########################################
# 0.2. Load into Seurat

# load into Seurat; filter empties up front
s = CreateSeuratObject(counts = m_raw,
                       project = "covid_immune",
                       min.cells = 3,
                       min.features = 200)
s
meta = read.delim("data/metadata/20210701_NasalSwab_MetaData.txt", 
                  row.names = 1)

# check metadata alignment and add
colnames(s)
rownames(meta)
s = AddMetaData(s, metadata = meta)

# checkpoint
saveRDS(s, "checkpoints/all_cells_raw.rds")

# subset to immune cells
unique(s$Coarse_Cell_Annotations)
imm_cells = c("T Cells",
              "Dendritic Cells",
              "Macrophages",
              "B Cells",
              "Plasmacytoid DCs",
              "Mast Cells")

s = subset(s, subset = Coarse_Cell_Annotations %in% imm_cells)
unique(s$Coarse_Cell_Annotations)

# save checkpoint so we don't have to load raw data
saveRDS(s, "checkpoints/immune_subset_raw.rds")

# End block
########################################



###############################################################################

# 1. STANDARD scRNA-seq PIPELINE

  # QC, Norm, HVG, Scaling, PCA, Clustering, UMAP, Cell Type Assignment
  # closely followed Seurat tutorial

###############################################################################

s = readRDS("checkpoints/immune_subset_raw.rds")

########################################
# 1.1. QC

dim(s)
colnames(s@meta.data)

# fix types
s[["percent.mt"]] = as.numeric(unlist(s[["Percent_Mitochondrial"]]))

# visualize QC metrics of interest
VlnPlot(object = s, 
        features = c("nFeature_RNA", 
                     "nCount_RNA", 
                     "percent.mt"), 
        ncol = 3)

FeatureScatter(s, feature1 = "nCount_RNA", feature2 = "percent.mt") 
FeatureScatter(s, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") 

# chosen cutoffs from distributions:
  # nFeature_RNA < 2500
  # nCount_RNA < 7500
  # percent.mt < 10
# note that we already set floors for Features & Counts when loading object

s = subset(s, subset = nFeature_RNA < 2500 & nCount_RNA < 7500 & percent.mt < 10)
dim(s)

# down to 30214 genes x 1847 cells

# End block
########################################


########################################
# 1.2. Normalization

# default params:
  # normalization.method = "LogNormalize"
  # scale.factor = 1e4
s = NormalizeData(s)  # norm vals will be stored in "data"

head(s[["RNA"]]$counts)
head(s[["RNA"]]$data)

# End block
########################################


########################################
# 1.3. Highly Variable Features

s = FindVariableFeatures(s, selection.method = 'vst', nfeatures = 2000)

# 10 most variable genes
top10 = head(VariableFeatures(s), 10)
top10

# visualize
p = VariableFeaturePlot(s)
p
LabelPoints(plot = p, points = top10, repel = TRUE)

# biological grounding:
  # GNLY -> antimicrobrial peptide from lymphocytes
  # MTRNR2L1 -> negative regulation of apoptosis
  # CXCL8 -> chemokine produced by macrophages
  # APOE -> fat transport; implicated in Alzheimer's and cardiovascular disease
  # THBS1 -> thrombospondin 1 -> cell-cell/matrix adhesion
  # CXCL10 -> cytokine
  # MTRNR2L6 -> negative regulation of apoptosis
  # MTRNR2L3 -> negative regulation of apoptosis
  # MTRNR2L8 -> negative regulation of apoptosis
  # CCR7 -> chemokine receptor

# End block
########################################


########################################
# 1.4. Scaling

all.genes = rownames(s)
s = ScaleData(s, features = all.genes)

# End block
########################################


########################################
# 1.5. Run PCA

# by default:
  # only uses the variable genes we identified in 1.3
  # computes top 50 PCs
s = RunPCA(s)

# check variance explained
ElbowPlot(s)    # variance plateaus ~10-15

# visualize top genes associated with PCs
VizDimLoadings(s, dims = 1:2, reduction = 'pca')

# plot PC1 vs. PC2
DimPlot(s, reduction = 'pca') + NoLegend()

# heatmaps comparing PCs
DimHeatmap(s, dims = 1:9, cells = 500, balanced = TRUE)
DimHeatmap(s, dims = 1:15, cells = 500, balanced = TRUE)


# End block
########################################


########################################
# 1.6. Sanity Check PCA

# compare PCA to original dataset cell type assignments

# coarse cell types
pca.data = data.frame(PC1 = Embeddings(s)[,1],
                      PC2 = Embeddings(s)[,2],
                      prior_type_coarse = s@meta.data$Coarse_Cell_Annotations,
                      prior_type_detailed = s@meta.data$Detailed_Cell_Annotations)
ggplot(pca.data, aes(x = PC1, y = PC2, color = prior_type_coarse)) + 
  geom_point() + theme_minimal()

ggplot(pca.data, aes(x = PC1, y = PC2, color = prior_type_detailed)) + 
  geom_point() + theme_minimal()

# clustering is good!
# this fact is somewhat of a tautology,
# but it verifies we didn't mess up preprocessing & embedding

# End block
########################################


########################################
# 1.7. Clustering

# Seurat constructs a KNN graph using the PCA Euclidean dist
# use 15 PCs to be safe
s = FindNeighbors(s, dims = 1:15)

# Cluster: iteratively groups via shared nearest neighbor (SNN)
# increase resolution above default since large dataset
s = FindClusters(s, resolution = 1.5)

# identified 12 clusters
# peak at results
head(Idents(s), 5)

# End block
########################################


########################################
# 1.8. Evaluate Clustering

# Check for cell types in clustering (this is the goal)

# check for UMAP visual separation in assigned clusters
s = RunUMAP(s, dims = 1:15)
DimPlot(s, reduction = 'umap')
# decent, but it picked subclusters

# compare to original dataset assigned cell types
umap.data = data.frame(UMAP1 = Embeddings(s, reduction = "umap")[,1],
                       UMAP2 = Embeddings(s, reduction = "umap")[,2],
                       prior_type_coarse = s@meta.data$Coarse_Cell_Annotations,
                       prior_type_detailed = s@meta.data$Detailed_Cell_Annotations)

ggplot(umap.data, aes(x = UMAP1, y = UMAP2, color = prior_type_coarse)) + 
  geom_point() + theme_minimal()

ggplot(umap.data, aes(x = UMAP1, y = UMAP2, color = prior_type_detailed)) + 
  geom_point() + theme_minimal()
# excellent


# Check for clinical vars in clustering

# sex - decently mixed = good
umap.data['sex'] = s@meta.data$sex
ggplot(umap.data, aes(x = UMAP1, y = UMAP2, color = sex)) + 
  geom_point() + theme_minimal()

# age - decently mixed = good
umap.data['age'] = s@meta.data$age
ggplot(umap.data, aes(x = UMAP1, y = UMAP2, color = age)) + 
  geom_point() + theme_minimal()

# donor - yes, clusters - makes sense (COVID --> more of certain immune cells)
umap.data['donor'] = s@meta.data$donor_id
ggplot(umap.data, aes(x = UMAP1, y = UMAP2, color = donor)) + 
  geom_point() + theme_minimal()
# patterns are consistent with original paper's findings

# COVID status - does cluster somewhat, makes sense - subset & compare later
umap.data['covid'] = s@meta.data$SARSCoV2_PCR_Status
umap.data['covid_score'] = s@meta.data$SARSCoV2_PCR_Status_and_WHO_Score
ggplot(umap.data, aes(x = UMAP1, y = UMAP2, color = covid)) + 
  geom_point() + theme_minimal()
ggplot(umap.data, aes(x = UMAP1, y = UMAP2, color = covid_score)) + 
  geom_point() + theme_minimal()


# End block
########################################


########################################
# 1.9. Differential Expression - automatic markers

# we want to find the genes that best separate the clusters
# we can then use biology to determine cell types from these biomarkers

# this is not necessary since the original paper did it more rigorously,
# and we can use those labels. just exploring for comparison.

markers = FindAllMarkers(s, only.pos = TRUE,
                         min.pct = 0.25, logfc.threshold = 0.25)

markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)


head(markers, 15)
marker.names = rownames(markers)

# visualize
VlnPlot(s, features = marker.names[1:12])

FeaturePlot(s, features = marker.names[1:12])

markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 12) %>%
  ungroup() -> top10
DoHeatmap(s, features = top10$gene) + NoLegend()

# End block
########################################


########################################
# 1.10. Differential Expression - canonical markers

# we can also check canonical gene biomarkers for immune cells
# based on:
# seurat tutorial - https://satijalab.org/seurat/articles/pbmc3k_tutorial#assigning-cell-type-identity-to-clusters
# original paper - https://doi.org/10.1016/j.cell.2021.07.023
# web - https://www.cellsignal.com/pathways/immune-cell-markers-human

# T Cells — IL7R, CCR7, CD8A, CD3D
manual.markers.T = c("CCR7", "CD8A", "CD3D")
VlnPlot(s, features = manual.markers.T)
FeaturePlot(s, features = manual.markers.T)

# Dendritic & Plasmacytoid DCs — FCER1A, CST3, CCR7
manual.markers.DC = c("CST3", "CCR7")
VlnPlot(s, features = manual.markers.DC)
FeaturePlot(s, features = manual.markers.DC)

# Macrophages — CD68, HLA-DR
manual.markers.MP = c("CD68")   # HLA-DR not in feature set
VlnPlot(s, features = manual.markers.MP)
FeaturePlot(s, features = manual.markers.MP)

# B Cells — MS4A1 or CD19
manual.markers.B = c("MS4A1", "CD19")
VlnPlot(s, features = manual.markers.B)
FeaturePlot(s, features = manual.markers.B)

# Mast Cells — FCER1A, CD117, Tryptase, CD203c
manual.markers.M = c("FCER1A")    # others not in features
VlnPlot(s, features = manual.markers.M)
FeaturePlot(s, features = manual.markers.M)

# More rigorous and in-depth annotation would be necessary.
# For the scope of this project, 
# we will fallback to the original paper's cell type annotations.

# End block
########################################


########################################
# 1.11. Checkpoint Seurat Object

saveRDS(s, "checkpoints/immune_subset_processed.rds")

# End block
########################################



###############################################################################

# 2. PREPARE FOR ANALYSES

  # create T Cell subset of data --> rerun pipeline
  # instantiate functions for Random Forest classification

###############################################################################



########################################
# 2.1. Subset data to T Cells

# unprocessed immune cell subset
s.raw = readRDS("checkpoints/immune_subset_raw.rds")
s.t = subset(s.raw, subset = Coarse_Cell_Annotations %in% "T Cells")

# End block
########################################


########################################
# 2.2. Rerun Standard Pipeline on T Cell population alone

# --- QC ---
dim(s.t)
s.t[["percent.mt"]] = as.numeric(
  unlist(s.t[["Percent_Mitochondrial"]])
)

VlnPlot(object = s.t, 
        features = c("nFeature_RNA", 
                     "nCount_RNA", 
                     "percent.mt"), 
        ncol = 3)
s.t = subset(s.t, subset = 
               nFeature_RNA < 2500 & 
               nCount_RNA < 7000 & 
               percent.mt < 10)
dim(s.t)    # down to 884 cells

# --- Norm ---
s.t = NormalizeData(s.t)

# --- HVG ---
s.t = FindVariableFeatures(s.t, selection.method = 'vst', nfeatures = 2000)
top10.t = head(VariableFeatures(s.t), 10)
p.t = VariableFeaturePlot(s.t)
p.t
LabelPoints(plot = p.t, points = top10.t, repel = TRUE)

# --- Scaling ---
all.genes.t = rownames(s.t)
s.t = ScaleData(s.t, features = all.genes.t)

# --- PCA ---
s.t = RunPCA(s.t)
ElbowPlot(s.t)    # variance plateaus ~10-15
VizDimLoadings(s.t, dims = 1:2, reduction = 'pca')
DimPlot(s.t, reduction = 'pca') + NoLegend()
DimHeatmap(s.t, dims = 1:9, cells = 500, balanced = TRUE)

# --- Clustering ---
# only use 10 PCs since smaller & more homogeneous subset
s.t = FindNeighbors(s.t, dims = 1:10)
s.t = FindClusters(s.t)
head(Idents(s.t), 5)    # identified 7 clusters

# --- UMAP ---
s.t = RunUMAP(s.t, dims = 1:10)
DimPlot(s.t, reduction = 'umap')

# compare to original dataset detailed cell types
umap.data.t = data.frame(UMAP1 = Embeddings(s.t, reduction = "umap")[,1],
                         UMAP2 = Embeddings(s.t, reduction = "umap")[,2],
                         prior_type_coarse = s.t@meta.data$Coarse_Cell_Annotations,
                         prior_type_detailed = s.t@meta.data$Detailed_Cell_Annotations)
ggplot(umap.data.t, aes(x = UMAP1, y = UMAP2, color = prior_type_detailed)) + 
  geom_point() + theme_minimal()

# End block
########################################


########################################
# 2.3. Visually Explore COVID & Covariates

# sex - evenly mixed - good
umap.data.t['sex'] = s.t@meta.data$sex
ggplot(umap.data.t, aes(x = UMAP1, y = UMAP2, color = sex)) + 
  geom_point() + theme_minimal()

# age - decently mixed - good
umap.data.t['age'] = s.t@meta.data$age
ggplot(umap.data.t, aes(x = UMAP1, y = UMAP2, color = age)) + 
  geom_point() + theme_minimal()

# patient (batch effect?) - perhaps slightly
umap.data.t['donor'] = s.t@meta.data$donor_id
ggplot(umap.data.t, aes(x = UMAP1, y = UMAP2, color = donor)) + 
  geom_point() + theme_minimal() + NoLegend()

# COVID status - does cluster somewhat but not strongly in UMAP space
umap.data.t['covid'] = s.t@meta.data$SARSCoV2_PCR_Status
umap.data.t['covid_score'] = s.t@meta.data$SARSCoV2_PCR_Status_and_WHO_Score
ggplot(umap.data.t, aes(x = UMAP1, y = UMAP2, color = covid)) + 
  geom_point() + theme_minimal()
ggplot(umap.data.t, aes(x = UMAP1, y = UMAP2, color = covid_score)) + 
  geom_point() + theme_minimal()

# End block
########################################

########################################
# 2.4. Checkpoint Seurat Object

saveRDS(s.t, "checkpoints/t_cell_subset_processed.rds")

# End block
########################################


########################################
# 2.5. Data / Random Forest Functions

hvg.features = function(s, n.features = 50) {
  top50 = head(VariableFeatures(s), n.features)
  d.hvg = as.data.frame(t(as.data.frame(s[["RNA"]]$data[top50, ])))
  # rename illegal variable name HLA-DPA1
  d.hvg[,"HLA.DPA1"] = d.hvg$`HLA-DPA1`
  d.hvg = d.hvg[ , !(names(d.hvg) == "HLA-DPA1")]
  return(d.hvg)
}

tt.split = function(d, labels, test.prop = 0.3) {
  set.seed(0)
  tr.prop = 1 - test.prop
  idx = sample(c(TRUE, FALSE), nrow(d), replace=TRUE, 
               prob=c(tr.prop, test.prop))
  train = as.data.frame(d[idx, ])
  test = as.data.frame(d[!idx, ])
  train$COVID = labels[idx]
  test$COVID = labels[!idx]
  return(list(train = train, test = test))
}

rf = function(train, test) {
  # let package explore hyperparameters
  model = randomForest(formula = COVID ~ . ,
                       data = train,
                       importance = TRUE)
  pred = predict(model, test, "class")
  kappa = classAgreement(table(pred, test$COVID))$kappa
  return(list(model = model, pred = pred, kappa = kappa))
}

# End block
########################################



###############################################################################

# 3. PREDICT COVID — ALL IMMUNE CELLS — CELL-LEVEL ANALYSIS

###############################################################################



# load checkpoint
s = readRDS("checkpoints/immune_subset_processed.rds")

########################################
# 3.1. Variable Genes as Features

# top 50 variable genes
d.hvg = hvg.features(s)
labels = as.factor(s@meta.data$SARSCoV2_PCR_Status)

# train/test split (70/30)
tt.hvg = tt.split(d.hvg, labels)

# train random forest
results = rf(tt.hvg$train, tt.hvg$test)
results$model
#     neg pos class.error
# neg  94 158   0.6269841
# pos  50 984   0.0483559
plot(results$model)
varImpPlot(results$model)
kappa.cells.all.hvg = results$kappa

# End block
########################################


########################################
# 2.2. PCA as Features

# select top 50 PCs
d.pca = as.data.frame(Embeddings(s))

# train/test split (70/30)
tt.pca = tt.split(d.pca, labels)

# train random forest
results = rf(tt.pca$train, tt.pca$test)
results$model
#     neg  pos class.error
# neg  64  188  0.74603175
# pos  21 1013  0.02030948
plot(results$model)
varImpPlot(results$model)
plot(1:50, results$model$importance[, "MeanDecreaseAccuracy"],
     xlab = "PC", ylab = "MeanDecreaseAccuracy")
kappa.cells.all.pca = results$kappa

# End block
########################################



###############################################################################

# 4. PREDICT COVID — T CELLS ONLY — CELL-LEVEL ANALYSIS

###############################################################################


# load checkpoint
s.t = readRDS("checkpoints/t_cell_subset_processed.rds")

########################################
# 3.1. Variable Genes as Features

d.hvg = hvg.features(s.t)
labels = as.factor(s.t@meta.data$SARSCoV2_PCR_Status)
tt.hvg = tt.split(d.hvg, labels)

results = rf(tt.hvg$train, tt.hvg$test)
results$model
#      neg pos class.error
# neg  93 116   0.5550239
# pos  58 345   0.1439206
plot(results$model)
varImpPlot(results$model)
kappa.cells.t.hvg = results$kappa

# End block
########################################


########################################
# 2.2. PCA as Features

d.pca = as.data.frame(Embeddings(s.t))
tt.pca = tt.split(d.pca, labels)

results = rf(tt.pca$train, tt.pca$test)
results$model
#     neg pos class.error
# neg  98 111  0.53110048
# pos  37 366  0.09181141
plot(results$model)
varImpPlot(results$model)
plot(1:50, results$model$importance[, "MeanDecreaseAccuracy"],
     xlab = "PC", ylab = "MeanDecreaseAccuracy")
kappa.cells.t.pca = results$kappa

# End block
########################################


###############################################################################

# 5. PREDICT COVID — ALL IMMUNE CELLS — PATIENT-LEVEL ANALYSIS (PSEUDOBULK)

###############################################################################



########################################
# 5.0. Perform Pseudobulking

# aggregate cells --> patients
s.pt = AggregateExpression(s, return.seurat = TRUE,
                           group.by = c("donor_id", "SARSCoV2_PCR_Status"))
dim(s.pt)

# run rest of standard pipeline on aggregated data
s.pt = FindVariableFeatures(s.pt)
top10 = head(VariableFeatures(s.pt), 10)
p = VariableFeaturePlot(s.pt)
p
LabelPoints(plot = p, points = top10, repel = TRUE)

s.pt = RunPCA(s.pt)
DimPlot(s.pt, reduction = "pca") + NoLegend()
ElbowPlot(s.pt)
pt.pca.data = data.frame(PC1 = Embeddings(s.pt)[,1],
                         PC2 = Embeddings(s.pt)[,2],
                         covid = s.pt@meta.data$SARSCoV2_PCR_Status)
ggplot(pt.pca.data, aes(x = PC1, y = PC2, color = covid)) + 
  geom_point() + theme_minimal()

s.pt = RunUMAP(s.pt, dims = 1:15)
DimPlot(s.pt, reduction = "umap") + NoLegend()
pt.umap.data = data.frame(UMAP1 = Embeddings(s.pt, reduction = "umap")[,1],
                          UMAP2 = Embeddings(s.pt, reduction = "umap")[,2],
                          covid = s.pt@meta.data$SARSCoV2_PCR_Status)
ggplot(pt.umap.data, aes(x = UMAP1, y = UMAP2, color = covid)) + 
  geom_point() + theme_minimal()

# End block
########################################


########################################
# 5.1. Variable Genes as Features

d.hvg = hvg.features(s.pt)
labels = as.factor(s.pt@meta.data$SARSCoV2_PCR_Status)
tt.hvg = tt.split(d.hvg, labels)

results = rf(tt.hvg$train, tt.hvg$test)
results$model
#     neg pos class.error
# neg   5   8   0.6153846
# pos   4  17   0.1904762
plot(results$model)
varImpPlot(results$model)
kappa.patients.hvg = results$kappa

# End block
########################################


########################################
# 5.2. PCA as Features

# only use top 10 PCs since much smaller feature space
d.pca = as.data.frame(Embeddings(s.pt))[, 1:10]
tt.pca = tt.split(d.pca, labels)

results = rf(tt.pca$train, tt.pca$test)
results$model
#     neg pos class.error
# neg   3  10   0.7692308
# pos   5  16   0.2380952
plot(results$model)
varImpPlot(results$model)
kappa.patients.pca = results$kappa

# End block
########################################



###############################################################################

# 6. ALL CELL TYPES ANALYSIS

# hypothesis: improved performance since we have more data,
#             and we include cells infected with SARS-CoV-2 --> viral genes

###############################################################################


########################################
# 6.1. Rerun Standard Pipeline on All Cell Types

s.all = readRDS("checkpoints/all_cells_raw.rds")

# --- QC ---
dim(s.all)
s.all[["percent.mt"]] = as.numeric(
  unlist(s.all[["Percent_Mitochondrial"]])
)

VlnPlot(object = s.all, 
        features = c("nFeature_RNA", 
                     "nCount_RNA", 
                     "percent.mt"), 
        ncol = 3)
s.all = subset(s.all, subset = 
                 nFeature_RNA < 3500 & 
                 nCount_RNA < 10000 & 
                 percent.mt < 20)
dim(s.all)    # down to 21383 cells

# --- Norm ---
s.all = NormalizeData(s.all)

# --- HVG ---
s.all = FindVariableFeatures(s.all, selection.method = 'vst', nfeatures = 2000)
top10 = head(VariableFeatures(s.all), 10)
p = VariableFeaturePlot(s.all)
p
LabelPoints(plot = p, points = top10, repel = TRUE)

# --- Scaling ---
all.genes = rownames(s.all)
s.all = ScaleData(s.all, features = all.genes)

# --- PCA ---
s.all = RunPCA(s.all)
ElbowPlot(s.all)    # variance plateaus ~10-15
VizDimLoadings(s.all, dims = 1:2, reduction = 'pca')
DimPlot(s.all, reduction = 'pca') + NoLegend()
DimHeatmap(s.all, dims = 1:9, cells = 500, balanced = TRUE)

# --- Clustering ---
s.all = FindNeighbors(s.all, dims = 1:50)
s.all = FindClusters(s.all)
head(Idents(s.all), 5)    # identified 23 clusters

# --- UMAP ---
s.all = RunUMAP(s.all, dims = 1:10)
DimPlot(s.all, reduction = 'umap')

# compare to original dataset detailed cell types
umap.data = data.frame(UMAP1 = Embeddings(s.all, reduction = "umap")[,1],
                       UMAP2 = Embeddings(s.all, reduction = "umap")[,2],
                       prior_type_coarse = s.all@meta.data$Coarse_Cell_Annotations,
                       prior_type_detailed = s.all@meta.data$Detailed_Cell_Annotations)
ggplot(umap.data, aes(x = UMAP1, y = UMAP2, color = prior_type_coarse)) + 
  geom_point(size = 0.3) + theme_minimal()
ggplot(umap.data, aes(x = UMAP1, y = UMAP2, color = prior_type_detailed)) + 
  geom_point(size = 0.3) + theme_minimal()

# save checkpoint
saveRDS(s.all, "checkpoints/all_cells_processed.rds")

# End block
########################################


########################################
# 6.2. Visually Explore COVID & Covariates

# sex - evenly mixed - good
umap.data['sex'] = s.all@meta.data$sex
ggplot(umap.data, aes(x = UMAP1, y = UMAP2, color = sex)) + 
  geom_point(size = 0.3) + theme_minimal()

# age - somewhat mixed - weird cluster of 70-79 in top left
umap.data['age'] = s.all@meta.data$age
ggplot(umap.data, aes(x = UMAP1, y = UMAP2, color = age)) + 
  geom_point(size = 0.3) + theme_minimal()

# patient (batch effect?) - perhaps slightly
umap.data['donor'] = s.all@meta.data$donor_id
ggplot(umap.data, aes(x = UMAP1, y = UMAP2, color = donor)) + 
  geom_point(size = 0.3) + theme_minimal() + NoLegend()

# COVID status - does cluster somewhat but not strongly in UMAP space
umap.data['covid'] = s.all@meta.data$SARSCoV2_PCR_Status
umap.data['covid_score'] = s.all@meta.data$SARSCoV2_PCR_Status_and_WHO_Score
ggplot(umap.data, aes(x = UMAP1, y = UMAP2, color = covid)) + 
  geom_point(size = 0.3) + theme_minimal()
ggplot(umap.data, aes(x = UMAP1, y = UMAP2, color = covid_score)) + 
  geom_point(size = 0.3) + theme_minimal()

# End block
########################################


########################################
# 6.3. PCA as Features

# select top 50 PCs
d.pca = as.data.frame(Embeddings(s.all))
labels = as.factor(s.all@meta.data$SARSCoV2_PCR_Status)

# train/test split (70/30)
tt.pca = tt.split(d.pca, labels)

# train random forest
results = rf(tt.pca$train, tt.pca$test)
results$model
#      neg  pos class.error
# neg 4964 1262   0.2026984
# pos  685 8031   0.0785911
plot(results$model)
varImpPlot(results$model)
kappa.alltypes = results$kappa
results$kappa    # 0.7214979

# End block
########################################



###############################################################################

# 7. COMPARISON

###############################################################################



########################################
# 7.1. Compare Models

kappa.data = data.frame(strategy = c("All Immune Cells HVG",
                                     "All Immune Cells PCA",
                                     "T Cells HVG",
                                     "T Cells PCA",
                                     "Patient Pseudobulk HVG",
                                     "Patient Pseudobulk PCA",
                                     "All Cell Types"),
                        kappa = c(kappa.cells.all.hvg,
                                  kappa.cells.all.pca,
                                  kappa.cells.t.hvg,
                                  kappa.cells.t.pca,
                                  kappa.patients.hvg,
                                  kappa.patients.pca,
                                  kappa.alltypes))
ggplot(kappa.data, aes(strategy, kappa)) + 
  geom_col() + theme_minimal()

# End block
########################################
