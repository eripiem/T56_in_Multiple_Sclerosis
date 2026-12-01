# data retrieved for GSE286068 on Gene Expression Omnibus

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#                              GSE286068
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# following upload of datasets, we performed preprocessing and processing
# DoubletFinder: filtering out doublet----
GSE286068_samples <- list(HD1 = CSF_HD1, HD2 = CSF_HD2, HD3 = CSF_HD3, HD4 = CSF_HD4, 
                          RRMS1 = CSF_MS1, RRMS2 = CSF_MS2, RRMS3 = CSF_MS3, RRMS4 = CSF_MS4)

doublet_list <- list()
for (sample in names(GSE286068_samples)) {
  message("Processing: ", sample)
  dou <- GSE286068_samples[[sample]]
  DefaultAssay(dou) <- "RNA"
  dou <- NormalizeData(dou)
  dou <- FindVariableFeatures(dou, selection.method = "vst", nfeatures = 3000)
  dou <- ScaleData(dou)
  dou <- RunPCA(dou, npcs = 30)
  dou <- FindNeighbors(dou, dims = 1:20)
  dou <- FindClusters(dou, resolution = 0.5)
  sweep.res.list <- paramSweep(dou, PCs = 1:20, sct = FALSE)  #optimization of pN and pK
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)                               #find optimal pK and calculating bimodality coefficient metric
  best.pK <- as.numeric(as.character(
    bcmvn$pK[which.max(bcmvn$BCmetric)]))
  nExp <- round(0.075 * ncol(dou))
  homotypic.prop <- modelHomotypic(dou$seurat_clusters)
  nExp.adj <- round(nExp * (1 - homotypic.prop))
  
  dou <- doubletFinder(dou,
                       PCs = 1:20,
                       pN = 0.25,
                       pK = best.pK,
                       nExp = nExp.adj,
                       reuse.pANN = FALSE,
                       sct = FALSE)
  
  df.col <- grep("^DF.classifications", colnames(dou@meta.data), value = TRUE)
  dou.singlets <- subset(dou, cells = colnames(dou)[dou@meta.data[[tail(df.col, 1)]] == "Singlet"])
  doublet_list[[sample]] <- dou.singlets
  message(sample, ": ", ncol(dou.singlets), " singlets retained")}

#check
print(table(dou@meta.data[[tail(df.col, 1)]]))

#standard Pre-processing and processing----
GSE286068 <- merge(x = doublet_list[["HD1"]], 
                   y = doublet_list[c("HD2", "HD3", "HD4", "RRMS1", 
                                      "RRMS2", "RRMS3", "RRMS4")],
                   add.cell.ids = c("HD1", "HD2", "HD3", "HD4","MS1", "MS2", "MS3", "MS4"),
                   project = "GSE286068")

DefaultAssay(GSE286068) <- "ADT"
GSE286068 <- NormalizeData(GSE286068, normalization.method = "CLR", margin = 2)
GSE286068 <- FindVariableFeatures(GSE286068, selection.method = "vst", nfeatures = 2000)
GSE286068 <- ScaleData(GSE286068)
GSE286068 <- RunPCA(GSE286068, npcs = 30, reduction.name = "apca")
ElbowPlot(GSE286068, ndims = 30, reduction = "apca")
DefaultAssay(GSE286068) <- "RNA"
GSE286068 <- NormalizeData(GSE286068, normalization.method = "LogNormalize", scale.factor = 10000)
GSE286068 <- FindVariableFeatures(GSE286068, selection.method = "vst", nfeatures = 2000)
GSE286068 <- ScaleData(GSE286068)
GSE286068 <- RunPCA(GSE286068, npcs = 30, reduction.name = "pca")
ElbowPlot(GSE286068, ndims = 30, reduction = "pca")

GSE286068 <- FindMultiModalNeighbors(GSE286068, reduction.list = list("pca", "apca"), dims.list = list(1:30, 1:18))
GSE286068 <- FindClusters(GSE286068, graph.name = "wsnn", algorithm = 3, resolution = 0.8, verbose = FALSE)
GSE286068 <- RunUMAP(GSE286068, dims = 1:10)
DimPlot(GSE286068, reduction = "umap", label = TRUE)

GSE286068 <- RunAzimuth(GSE286068, reference = "pbmcref")             #cluster labeling with Azimuth

# subclustering of CD3+CD56+, CD8+CD56- and CD3+ cells----
CD3CD56 <- WhichCells(GSE286068, expression = `Hu.CD3-UCHT1` > 2 & Hu.CD56 > 0.3)
#CD3CD56_HC <- WhichCells(GSE286068, expression = `Hu.CD3-UCHT1` > 2 & Hu.CD56 > 0.3 & condition == "HC")
#CD3CD56_MS <- WhichCells(GSE286068, expression = `Hu.CD3-UCHT1` > 2 & Hu.CD56 > 0.3 & condition == "MS")

CD8 <- WhichCells(GSE286068, expression = Hu.CD8 > 2 & Hu.CD56 < 0.3 & `Hu.CD3-UCHT1` > 2)
#CD8_HC <- WhichCells(GSE286068, expression = Hu.CD8 > 2 & Hu.CD56 < 0.3 & `Hu.CD3-UCHT1` > 2 & condition == "HC")
#CD8_MS <- WhichCells(GSE286068, expression = Hu.CD8 > 2 & Hu.CD56 < 0.3 & `Hu.CD3-UCHT1` > 2 & condition == "MS")

CD3 <- WhichCells(GSE286068, expression = `Hu.CD3-UCHT1` > 2)

# creating cell subset objects----
CD3CD56CSF<- subset(GSE286068, cells = CD3CD56)
CD8CSF <- subset(GSE286068, cells = CD8)
CD3CSF <- subset(GSE286068, cells = CD3)

# pseudobulking and differential gene expression analysis----
DefaultAssay(CD3CD56CSF) <- "RNA"
DefaultAssay(CD8CSF) <- "RNA"
DefaultAssay(CD3CSF) <- "RNA"
CD3CD56CSF <- JoinLayers(CD3CD56CSF, assay = "RNA")
CD8CSF <- JoinLayers(CD8CSF, assay = "RNA")
CD3CSF <- JoinLayers(CD3CSF, assay = "RNA")

# DEG for CD3+CD56+ cells healthy vs diseased
pbcd3cd56 <- AggregateExpression(CD3CD56CSF, assays = "RNA", group.by = c("patient_id", "condition"), return.seurat = TRUE)
counts_pbcd3cd56 <- GetAssayData(pbcd3cd56, assay = "RNA", layer = "counts")
meta_pbcd3cd56 <- pbcd3cd56@meta.data[c("patient_id", "condition")]

ddscd3cd56 <- DESeqDataSetFromMatrix(countData = round(counts_pbcd3cd56), 
                                     colData   = meta_pbcd3cd56, 
                                     design = ~ condition)

ddscd3cd56 <- DESeq(ddscd3cd56)
rescd3cd56 <- results(ddscd3cd56, contrast = c("condition", "MS", "HC"))

rescd3cd56_dataframe <- as.data.frame(rescd3cd56)
rescd3cd56_dataframe$gene <- rownames(rescd3cd56_dataframe)

# DEG for CD8+CD56- cells healthy vs diseased
pbcd8 <- AggregateExpression(CD8CSF, assays = "RNA", group.by = c("patient_id", "condition"), return.seurat = TRUE)
counts_pbcd8 <- GetAssayData(pbcd8, assay = "RNA", layer = "counts")
meta_pbcd8 <- pbcd8@meta.data[c("patient_id", "condition")]

ddscd8 <- DESeqDataSetFromMatrix(countData = round(counts_pbcd8), 
                                 colData   = meta_pbcd8, 
                                 design = ~ condition)

ddscd8 <- DESeq(ddscd8)
rescd8 <- results(ddscd8, contrast = c("condition", "MS", "HC"))

rescd8_dataframe <- as.data.frame(rescd8)
rescd8_dataframe$gene <- rownames(rescd8_dataframe)