############################
#--- Set up environment ---#
############################
library(Seurat)
library(tidyverse)
library(harmony)

#######################
#--- Download data ---#
#######################

# Deposit downloaded data from Bi 2021 (PMID: 33711272) into a directory named "10X_output"
#   - barcodes.tsv
#   - genes.tsv
#   - matrix.mtx

# Download patient meta information into the working directory
#   - Final_SCP_Metadata.txt

###################
#--- Load data ---#
###################

counts <- Read10X(
  data.dir = "./10X_output/"
)

##############################
#--- Create Seurat Object ---#
##############################
obj <- CreateSeuratObject(
  counts = counts
)

######################################
#--- Add Patient Meta Information ---#
######################################

# Load data
meta <- read_delim(
  file = "Final_SCP_Metadata.txt"
)
meta <- meta[-1, ]

# Save only information of interest
meta <- meta %>%
  select(
    NAME, donor_id, disease__ontology_label, ICB_Response, Lineage, FinalCellType
  ) %>%
  rename(
    disease_ontology_label = disease__ontology_label
  )

# Summarize patient metadata
patient_meta <- meta %>%
  select(-NAME, -Lineage, -FinalCellType) %>%
  distinct() %>%
  mutate(
    ICB_Treatment = case_when(
      startsWith(ICB_Response, "ICB") ~ "Yes", 
      ICB_Response == "NoICB" ~ "No"
    )
  ) %>%
  mutate(
    ICB = case_when(
      ICB_Response == "ICB_PR" ~ "Responder", 
      ICB_Response == "ICB_SD" ~ "Non-Responder", 
      ICB_Response == "ICB_PD" ~ "Non-Responder", 
      ICB_Response == "ICB_NE" ~ "Not Evaluable", 
      ICB_Response == "NoICB" ~ "No ICB"
    )
  )

# Save patient meta information as a text file
write_delim(
  patient_meta, 
  file = "Patient_Meta_Information.txt"
)

# Add metadata to Seurat object
obj$Patient <- sub(
  "^.*\\.",
  "",
  colnames(obj)
)

obj$Patient <- toupper(obj$Patient)

obj <- AddMetaData(
  object = obj,
  metadata = patient_meta[
    match(obj$Patient, patient_meta$donor_id),
    c("disease_ontology_label", "ICB_Response", "ICB_Treatment", "ICB"),
    drop = FALSE
  ] |> setNames(c("disease_ontology_label", "ICB_Response", "ICB_Treatment", "ICB"))
)

#############################
#--- Data Pre-Processing ---#
#############################

# Quality Control - Filter out cells with fewer than 200 and more than 2500 detected genes and more than 15% mitochondrial reads
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
obj <- subset(obj, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 15)

# Visualize QC metrics as a violin plot
VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# Log-Normalize gene counts
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)

# Find the 2000 most variable genes
obj <- FindVariableFeatures(
  obj, 
  selection.method = "vst", 
  nfeatures = 2000
)

# Scale the data
obj <- ScaleData(obj, features = rownames(obj))

######################################
#--- Linear Dimensional Reduction ---#
######################################
seed <- 42
resolution <- c(0.08)

# Perform and visualize Principle Component Analysis
obj <- RunPCA(
  object = obj, 
  features = VariableFeatures(obj),
  seed.use = seed
)

ElbowPlot(obj)

# Compute nearest neighbors based on PCs 1-20
obj <- FindNeighbors(
  object = obj, 
  dims = 1:20
)

# Identify clusters based on nearest neighbors at specified resolution
obj <- FindClusters(
  object = obj, 
  resolution = resolution
)

##########################################
#--- Non-Linear Dimensional Reduction ---#
##########################################

# Run and visualize UMAP Dimensional Reduction with PCs 1-20
obj <- RunUMAP(
  obj,
  dims = 1:20
)

# Plot UMAP at all resolutions

DimPlot(
  object = obj, 
  reduction = "umap",
  group.by = c(
    "RNA_snn_res.0.08"
  ),
  label = TRUE
)

##################################
#--- Patient Batch Correction ---#
##################################

# Integrate with harmony
obj <- RunHarmony(
  object = obj, 
  group.by.vars = "Patient",
  dims.use = 1:30,
  reduction.save = "harmony"
)

######################################
#--- Linear Dimensional Reduction ---#
######################################
seed <- 42
resolution <- c(0.1)

# Compute nearest neighbors based on Harmony dimensions 1-30
obj <- FindNeighbors(
  object = obj, 
  reduction = "harmony",
  dims = 1:30
)

# Identify clusters based on most recent nearest neighbors at specified resolution
obj <- FindClusters(
  object = obj, 
  resolution = resolution
)

##########################################
#--- Non-Linear Dimensional Reduction ---#
##########################################

# Run and visualize UMAP Dimensional Reduction with Harmony dimensions 1-15
obj <- RunUMAP(
  object = obj, 
  reduction = "harmony", 
  dims = 1:15, 
  reduction.name = "harmony_umap"
)

# Visualize patient effects after integrating with Harmony
DimPlot(
  object = obj, 
  reduction = "harmony_umap", 
  group.by = "Patient"
)

# Plot UMAP at all resolutions

DimPlot(
  object = obj, 
  reduction = "harmony_umap",
  group.by = c(
    "RNA_snn_res.0.1"
  ),
  label = TRUE
)

#####################
#--- Join Layers ---#
#####################
obj <- JoinLayers(obj, assay = "RNA")

# #-----------------------------------------#
# # Uncomment to save Seurat for Entire TME #
# 
# #################################
# #--- Save RDS for Entire TME ---#
# #################################
# saveRDS(
#   object = obj, 
#   file = "Bi_Seurat_TME.rds"
# )
# 
# #-----------------------------------------#

###############################################
#--- Subcluster 1, 2, 7, at Resolution 0.1 ---#
###############################################
res <- "RNA_snn_res.0.1"
Idents(obj) <- res

obj_subset <- subset(
  obj,
  idents = c("1", "2", "7")
)

################################
#--- Process subset object ---#
################################

# Log-Normalize gene counts
obj_subset <- NormalizeData(obj_subset, normalization.method = "LogNormalize", scale.factor = 10000)

# Find the 2000 most variable genes
obj_subset <- FindVariableFeatures(
  obj_subset, 
  selection.method = "vst", 
  nfeatures = 2000
)

# Scale the data
obj_subset <- ScaleData(obj_subset, features = rownames(obj_subset))

######################################
#--- Linear Dimensional Reduction ---#
######################################
seed <- 42
resolution <- c(0.1)

# Perform and visualize Principle Component Analysis
obj_subset <- RunPCA(
  object = obj_subset, 
  features = VariableFeatures(obj_subset),
  seed.use = seed
)

ElbowPlot(obj_subset)


# Compute nearest neighbors based on PCs 1-20
obj_subset <- FindNeighbors(
  object = obj_subset, 
  dims = 1:20
)

# Identify clusters based on nearest neighbors at specified resolution
obj_subset <- FindClusters(
  object = obj_subset, 
  resolution = resolution
)

##########################################
#--- Non-Linear Dimensional Reduction ---#
##########################################

# Run and visualize UMAP Dimensional Reduction with PCs 1-20
obj_subset <- RunUMAP(
  obj_subset,
  dims = 1:20
)

DimPlot(
  object = obj_subset, 
  reduction = "umap"
)

# Plot UMAP at all resolutions

DimPlot(
  object = obj_subset, 
  reduction = "umap",
  group.by = c(
    "RNA_snn_res.0.1"
  ),
  label = TRUE
)

##################################
#--- Patient Batch Correction ---#
##################################

# Integrate with harmony
obj_subset <- RunHarmony(
  object = obj_subset, 
  group.by.vars = "Patient",
  dims.use = 1:30,
  reduction.save = "harmony"
)

######################################
#--- Linear Dimensional Reduction ---#
######################################
seed <- 42
resolution <- c(0.05)

# Compute nearest neighbors based on Harmony dimensions 1-30
obj_subset <- FindNeighbors(
  object = obj_subset, 
  reduction = "harmony",
  dims = 1:30
)

# Identify clusters based on most recent nearest neighbors at specified resolution
obj_subset <- FindClusters(
  object = obj_subset, 
  resolution = resolution
)

##########################################
#--- Non-Linear Dimensional Reduction ---#
##########################################

# Run and visualize UMAP Dimensional Reduction with Harmony dimensions 1-15
obj_subset <- RunUMAP(
  object = obj_subset, 
  reduction = "harmony", 
  dims = 1:15, 
  reduction.name = "harmony_umap"
)

# Visualize patient effects after integrating with Harmony
DimPlot(
  object = obj_subset, 
  reduction = "harmony_umap", 
  group.by = "Patient"
)

# Plot UMAP at all resolutions

DimPlot(
  object = obj_subset, 
  reduction = "harmony_umap",
  group.by = c(
    "RNA_snn_res.0.05"
  ),
  label = TRUE
)

############################
#--- Save Seurat object ---#
############################
saveRDS(
  object = obj_subset, 
  file = "Bi_Seurat_Subset.rds"
)
