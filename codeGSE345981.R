# data retrieved for GSE345981 on Gene Expression Omnibus

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#                              GSE345981
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# data were already processed, so head directly at gating and subclustering

# gating strategy ----
# extracting CLR normalized ADT data for CD3, CD56 and CD8
DefaultAssay(GSE345981) <- "ADT"
adt <- FetchData(GSE345981, vars = c("CD3", "CD56", "CD8"))
colnames(adt) <- c("CD3", "CD56", "CD8")
adt$cell <- rownames(adt)

# display thresholds on distribution plots
par(mar = c(6, 6, 2.5, 0.5))

hist(adt$CD3, breaks = 100, col = "#2E6FE0", border = NA,
     main = "CD3", xlab = "CD3 (ADT, normalised)", ylab = "Cells",
     cex.main = 2.0,   
     cex.lab  = 2.5,   
     cex.axis = 2.0)
abline(v = 1, col = "#D7191C", lty = 2, lwd = 2)

hist(adt$CD56, breaks = 300, col = "#26C6B5", border = NA,
     main = "CD56", xlab = "CD56 (ADT, normalised)", ylab = "Cells",
     cex.main = 2.0,   
     cex.lab  = 2.5,   
     cex.axis = 2.0,
     xlim = c(0, 1),
     ylim = c(0, 1000))
abline(v = 1.5, col = "#D7191C", lty = 2, lwd = 2)

hist(adt$CD8, breaks = 200, col = "#F58A1F", border = NA,
     main = "CD8", xlab = "CD8 (ADT, normalised)", ylab = "Cells",
     cex.main = 2.0,   
     cex.lab  = 2.5,   
     cex.axis = 2.0,
     xlim = c(0, 8),
     ylim = c(0, 300))
abline(v = 0.7, col = "#D7191C", lty = 2, lwd = 2)

# subclustering of CD3+CD56+, CD8+CD56- and CD3+ cells----
# storing values of CD3, CD56 and CD8 expression 

DefaultAssay(GSE345981) <- "ADT"
CD3CD56 <- WhichCells(GSE345981, expression = CD3 > 1 & CD56 > 1.5)
CD8 <- WhichCells(GSE345981, expression = CD8 > 0.7 & CD56 < 1.5)
CD3 <- WhichCells(GSE345981, expression = CD3 > 1)

# creating cell subsets by the patient id (orig.ident) and status (condition)
subset356 <- subset(GSE345981, cells = CD3CD56)
subset356$condition <- factor(subset356$condition, levels = c("healthy", "diseased"))

subset8 <- subset(GSE345981, cells = CD8)
subset8$condition <- factor(subset8$condition, levels = c("healthy", "diseased"))

subset3 <- subset(GSE345981, cells = CD3)
subset3$condition <- factor(subset3$condition, levels = c("healthy", "diseased"))

# display the number of cells comprising each subset, among the patients
table(subset356$condition, subset356$orig.ident)
table(subset8$condition, subset8$orig.ident)
table(subset3$condition, subset3$orig.ident)

# processing each subset----

subset356 <- FindVariableFueatures(subset356, selection.method = "vst", nfeatures = 2000)
subset356 <- ScaleData(subset356, vars.to.regress = "percent.mt")
subset356 <- RunPCA(subset356, reduction.name = "pca", npcs = 30)
subset356 <- RunPCA(subset356, reduction.name = "apca", npcs = 15)
subset356 <- FindMultimodalNeighbors(subset356, reduction.list = list("pca", "apca"), 
                                     dims.list = list(1:20, 1:10))
subset356 <- RunUMAP(subset356, nn.name = "weighted.nn", 
                     reduction.name = "wnn.umap", reduction.key = "subUMAP_")
subset356 <- FindClusters(subset356, graph.name = "wsnn", resolution = 0.4)

subset8 <- FindVariableFueatures(subset8, selection.method = "vst", nfeatures = 2000)
subset8 <- ScaleData(subset8, vars.to.regress = "percent.mt")
subset8 <- RunPCA(subset8, reduction.name = "pca", npcs = 30)
subset8 <- RunPCA(subset8, reduction.name = "apca", npcs = 15)
subset8 <- FindMultimodalNeighbors(subset8, reduction.list = list("pca", "apca"), 
                                     dims.list = list(1:20, 1:10))
subset8 <- RunUMAP(subset8, nn.name = "weighted.nn", 
                     reduction.name = "wnn.umap", reduction.key = "subUMAP_")
subset8 <- FindClusters(subset8, graph.name = "wsnn", resolution = 0.4)

subset3 <- FindVariableFueatures(subset3, selection.method = "vst", nfeatures = 2000)
subset3 <- ScaleData(subset3, vars.to.regress = "percent.mt")
subset3 <- RunPCA(subset3, reduction.name = "pca", npcs = 30)
subset3 <- RunPCA(subset3, reduction.name = "apca", npcs = 15)
subset3 <- FindMultimodalNeighbors(subset3, reduction.list = list("pca", "apca"), 
                                     dims.list = list(1:20, 1:10))
subset3 <- RunUMAP(subset3, nn.name = "weighted.nn", 
                     reduction.name = "wnn.umap", reduction.key = "subUMAP_")
subset3 <- FindClusters(subset3, graph.name = "wsnn", resolution = 0.4)


# pseudobulking and differential gene expression analysis----

DefaultAssay(subset356) <- "RNA"
subset356 <- JoinLayers(subset356, assay = "RNA")

pbcd3cd56 <- AggregateExpression(subset356, assays = "RNA", group.by = c("orig.ident", "condition"), return.seurat = TRUE)
counts_pbcd3cd56 <- GetAssayData(subset356, assay = "RNA", layer = "counts")
meta_pbcd3cd56 <- subset356@meta.data[c("orig.ident", "condition")]

ddscd3cd56 <- DESeqDataSetFromMatrix(countData = round(counts_pbcd3cd56), 
                                     colData   = meta_pbcd3cd56, 
                                     design = ~ condition)

ddscd3cd56 <- DESeq(ddscd3cd56)
rescd3cd56 <- results(ddscd3cd56, contrast = c("condition", "healthy", "diseased"))
rescd3cd56_dataframe <- as.data.frame(rescd3cd56)
rescd3cd56_dataframe$gene <- rownames(rescd3cd56_dataframe)

DefaultAssay(subset8) <- "RNA"
subset8 <- JoinLayers(subset8, assay = "RNA")

pbcd8 <- AggregateExpression(subset8, assays = "RNA", group.by = c("orig.ident", "condition"), 
                                 return.seurat = TRUE)
counts_pbcd8 <- GetAssayData(subset8, assay = "RNA", layer = "counts")
meta_pbcd8 <- subset8@meta.data[c("orig.ident", "condition")]

ddscd8 <- DESeqDataSetFromMatrix(countData = round(counts_pbcd8), 
                                     colData   = meta_pbcd8, 
                                     design = ~ condition)

ddscd8 <- DESeq(ddscd8)
rescd8 <- results(ddscd8, contrast = c("condition", "healthy", "diseased"))
rescd8_dataframe <- as.data.frame(rescd8)
rescd8_dataframe$gene <- rownames(rescd8_dataframe)

DefaultAssay(subset3) <- "RNA"
subset3 <- JoinLayers(subset3, assay = "RNA")

pbcd3 <- AggregateExpression(subset3, assays = "RNA", group.by = c("orig.ident", "condition"), 
                                 return.seurat = TRUE)
counts_pbcd3 <- GetAssayData(subset3, assay = "RNA", layer = "counts")
meta_pbcd3 <- subset3@meta.data[c("orig.ident", "condition")]

ddscd3 <- DESeqDataSetFromMatrix(countData = round(counts_pbcd3), 
                                     colData   = meta_pbcd3, 
                                     design = ~ condition)

ddscd3 <- DESeq(ddscd3)
rescd3 <- results(ddscd3, contrast = c("condition", "healthy", "diseased"))
rescd3_dataframe <- as.data.frame(rescd3)
rescd3_dataframe$gene <- rownames(rescd3_dataframe)