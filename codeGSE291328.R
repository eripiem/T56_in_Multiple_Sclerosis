# data retrieved for GSE133028 on Gene Expression Omnibus

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#                              GSE291328
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# SAMPLE UPLOADING ----
GSE291328_CSF <- merge(x = HC2_CSF,
                   y = list(HC3_CSF, HC32_CSF, MS1_CSF, MS6_CSF, MS7_CSF, MS8_CSF, MS9_CSF, 
                            MS10_CSF, MS24_CSF, MS25_CSF, MS27_CSF, MS28_CSF, MS29_CSF),
                   add.cell.ids = c("CSF_CTR1", "CSF_CTR2", "CSF_CTR3", "CSF_MS1", "CSF_MS2", "CSF_MS3", "CSF_MS4", 
                                    "CSF_MS5", "CSF_MS6", "CSF_MS7", "CSF_MS8", "CSF_MS9", "CSF_MS10", 
                                    "CSF_MS11"),
                   project = "GSE291328")


GSE291328_PB <- merge(x = HC2_PB,
                      y = list(HC3_PB, HC32_PB, MS1_PB, MS6_PB, MS7_PB, MS8_PB, MS9_PB, 
                               MS10_PB, MS24_PB, MS25_PB, MS27_PB, MS28_PB, MS29_PB),
                      add.cell.ids = c("PB_CTR1", "PB_CTR2", "PB_CTR3", "PB_MS1", "PB_MS2", "PB_MS3", "PB_MS4", 
                                       "PB_MS5", "PB_MS6", "PB_MS7", "PB_MS8", "PB_MS9", "PB_MS10", 
                                       "PB_MS11"),
                      project = "GSE291328")
#PREPROCESSING-----

GSE291328_CSF[["percent.mt"]] <- PercentageFeatureSet(GSE291328_CSF, pattern = "^MT-")
GSE291328_CSF <- subset(GSE291328_CSF, subset = nFeature_RNA > 200 & nFeature_RNA < 3000 & percent.mt < 15 & nCount_RNA < 5000)

GSE291328_PB[["percent.mt"]] <- PercentageFeatureSet(GSE291328_PB, pattern = "^MT-")
GSE291328_PB <- subset(GSE291328_PB, subset = nFeature_RNA > 200 & nFeature_RNA < 3000 & percent.mt < 15 & nCount_RNA < 5000)

#PROCESSING----

GSE291328_CSF <- SCTransform(GSE291328_CSF, ncells = 2000, vars.to.regress = "percent.mt", verbose = FALSE) 
GSE291328_CSF <- PrepSCTFindMarkers(GSE291328_CSF) 
GSE291328_CSF <- RunPCA(GSE291328_CSF, npcs = 30)
GSE291328_CSF <- IntegrateLayers(GSE291328_CSF, method = HarmonyIntegration, normalization.method = "SCT",
                          orig.reduction = "pca", new.reduction = "harmony")
GSE291328_CSF <- FindNeighbors(GSE291328_CSF, reduction = "harmony", dims = 1:10)
GSE291328_CSF <- FindClusters(GSE291328_CSF, resolution = 0.5)
GSE291328_CSF <- RunUMAP(GSE291328_CSF, dims = 1:10)
DimPlot(GSE291328_CSF, reduction = "umap", label = TRUE)
GSE291328_CSF <- RunAzimuth(GSE291328_CSF, reference = "pbmcref")

GSE291328_PB <- SCTransform(GSE291328_PB, ncells = 2000, vars.to.regress = "percent.mt", verbose = FALSE) 
GSE291328_PB <- PrepSCTFindMarkers(GSE291328_PB) 
GSE291328_PB <- RunPCA(GSE291328_PB, npcs = 30)
GSE291328_PB <- IntegrateLayers(GSE291328_PB, method = HarmonyIntegration, normalization.method = "SCT",
                                 orig.reduction = "pca", new.reduction = "harmony")
GSE291328_PB <- FindNeighbors(GSE291328_PB, reduction = "harmony", dims = 1:10)
GSE291328_PB <- FindClusters(GSE291328_PB, resolution = 0.5)
GSE291328_PB <- RunUMAP(GSE291328_PB, dims = 1:10)
DimPlot(GSE291328_PB, reduction = "umap", label = TRUE)
GSE291328_PB <- RunAzimuth(GSE291328_PB, reference = "pbmcref")

# subclustering of CD3+CD56+, CD8+CD56- and CD3+ cells----
# storing values of CD3, CD56 and CD8 expression 

CD3CD56 <- WhichCells(GSE291328_CSF, expression = CD3E > 0.6 & NCAM1 > 0.6)
CD8 <- WhichCells(GSE291328_CSF, expression = CD8A > 0.5 & NCAM1 < 2)
CD3 <- WhichCells(GSE291328_CSF, expression = CD3E > 0.5)

CD3CD56CSF <- subset(GSE291328_CSF, cells = CD3CD56)
table(CD3CD56CSF$condition, CD3CD56CSF$patient_id)
CD3CD56CSF$condition <- factor(CD3CD56CSF$condition, levels = c("HC", "RRMS"))

CD8CSF <- subset(GSE291328_CSF, cells = CD8)
table(CD8CSF$condition, CD8CSF$patient_id)
CD8CSF$condition <- factor(CD8CSF$condition, levels = c("HC", "RRMS"))

CD3CSF <- subset(GSE291328_CSF, cells = CD3)
table(CD3CSF$condition, CD3CSF$patient_id)
CD3CSF$condition <- factor(CD3CSF$condition, levels = c("HC", "RRMS"))

CD3CD56 <- WhichCells(GSE291328_PB, expression = CD3E > 0.6 & NCAM1 > 0.6)
CD8 <- WhichCells(GSE291328_PB, expression = CD8A > 0.5 & NCAM1 < 2)
CD3 <- WhichCells(GSE291328_PB, expression = CD3E > 0.5)

CD3CD56PB <- subset(GSE291328_PB, cells = CD3CD56)
table(CD3CD56PB$condition, CD3CD56PB$patient_id)
CD3CD56PB$condition <- factor(CD3CD56PB$condition, levels = c("HC", "RRMS"))

CD8PB <- subset(GSE291328_PB, cells = CD8)
table(CD8PB$condition, CD8PB$patient_id)
CD8PB$condition <- factor(CD8PB$condition, levels = c("HC", "RRMS"))

CD3PB <- subset(GSE291328_PB, cells = CD3)
table(CD3PB$condition, CD3PB$patient_id)
CD3PB$condition <- factor(CD3PB$condition, levels = c("HC", "RRMS"))

# pseudobulking and differential gene expression analysis----
DefaultAssay(CD3CD56CSF) <- "RNA"
CD3CD56CSF <- JoinLayers(CD3CD56CSF, assay = "RNA")

pbcd3cd56 <- AggregateExpression(CD3CD56CSF, assays = "RNA", group.by = c("orig.ident", "condition"), return.seurat = TRUE)
counts_pbcd3cd56 <- GetAssayData(CD3CD56CSF, assay = "RNA", layer = "counts")
meta_pbcd3cd56 <- CD3CD56CSF@meta.data[c("orig.ident", "condition")]

ddscd3cd56 <- DESeqDataSetFromMatrix(countData = round(counts_pbcd3cd56), 
                                     colData   = meta_pbcd3cd56, 
                                     design = ~ condition)

ddscd3cd56 <- DESeq(ddscd3cd56)
rescd3cd56 <- results(ddscd3cd56, contrast = c("condition", "HC", "MS"))
rescd3cd56_dataframe <- as.data.frame(rescd3cd56)
rescd3cd56_dataframe$gene <- rownames(rescd3cd56_dataframe)

DefaultAssay(CD8CSF) <- "RNA"
CD8CSF <- JoinLayers(CD8CSF, assay = "RNA")

pbcd8 <- AggregateExpression(CD8CSF, assays = "RNA", group.by = c("orig.ident", "condition"), 
                             return.seurat = TRUE)
counts_pbcd8 <- GetAssayData(CD8CSF, assay = "RNA", layer = "counts")
meta_pbcd8 <- CD8CSF@meta.data[c("orig.ident", "condition")]

ddscd8 <- DESeqDataSetFromMatrix(countData = round(counts_pbcd8), 
                                 colData   = meta_pbcd8, 
                                 design = ~ condition)

ddscd8 <- DESeq(ddscd8)
rescd8 <- results(ddscd8, contrast = c("condition", "healthy", "diseased"))
rescd8_dataframe <- as.data.frame(rescd8)
rescd8_dataframe$gene <- rownames(rescd8_dataframe)

DefaultAssay(CD3CSF) <- "RNA"
CD3CSF <- JoinLayers(CD3CSF, assay = "RNA")

pbcd3 <- AggregateExpression(CD3CSF, assays = "RNA", group.by = c("orig.ident", "condition"), 
                             return.seurat = TRUE)
counts_pbcd3 <- GetAssayData(CD3CSF, assay = "RNA", layer = "counts")
meta_pbcd3 <- CD3CSF@meta.data[c("orig.ident", "condition")]

ddscd3 <- DESeqDataSetFromMatrix(countData = round(counts_pbcd3), 
                                 colData   = meta_pbcd3, 
                                 design = ~ condition)

ddscd3 <- DESeq(ddscd3)
rescd3 <- results(ddscd3, contrast = c("condition", "healthy", "diseased"))
rescd3_dataframe <- as.data.frame(rescd3)
rescd3_dataframe$gene <- rownames(rescd3_dataframe)

DefaultAssay(CD3CD56PB) <- "RNA"
CD3CD56PB <- JoinLayers(CD3CD56PB, assay = "RNA")

pbcd3cd56 <- AggregateExpression(CD3CD56PB, assays = "RNA", group.by = c("orig.ident", "condition"), return.seurat = TRUE)
counts_pbcd3cd56 <- GetAssayData(CD3CD56PB, assay = "RNA", layer = "counts")
meta_pbcd3cd56 <- CD3CD56PB@meta.data[c("orig.ident", "condition")]

ddscd3cd56 <- DESeqDataSetFromMatrix(countData = round(counts_pbcd3cd56), 
                                     colData   = meta_pbcd3cd56, 
                                     design = ~ condition)

ddscd3cd56 <- DESeq(ddscd3cd56)
rescd3cd56 <- results(ddscd3cd56, contrast = c("condition", "HC", "MS"))
rescd3cd56_dataframe <- as.data.frame(rescd3cd56)
rescd3cd56_dataframe$gene <- rownames(rescd3cd56_dataframe)

DefaultAssay(CD8PB) <- "RNA"
CD8PB <- JoinLayers(CD8PB, assay = "RNA")

pbcd8 <- AggregateExpression(CD8PB, assays = "RNA", group.by = c("orig.ident", "condition"), 
                             return.seurat = TRUE)
counts_pbcd8 <- GetAssayData(CD8PB, assay = "RNA", layer = "counts")
meta_pbcd8 <- CD8PB@meta.data[c("orig.ident", "condition")]

ddscd8 <- DESeqDataSetFromMatrix(countData = round(counts_pbcd8), 
                                 colData   = meta_pbcd8, 
                                 design = ~ condition)

ddscd8 <- DESeq(ddscd8)
rescd8 <- results(ddscd8, contrast = c("condition", "healthy", "diseased"))
rescd8_dataframe <- as.data.frame(rescd8)
rescd8_dataframe$gene <- rownames(rescd8_dataframe)

DefaultAssay(CD3PB) <- "RNA"
CD3PB <- JoinLayers(CD3PB, assay = "RNA")

pbcd3 <- AggregateExpression(CD3PB, assays = "RNA", group.by = c("orig.ident", "condition"), 
                             return.seurat = TRUE)
counts_pbcd3 <- GetAssayData(CD3PB, assay = "RNA", layer = "counts")
meta_pbcd3 <- CD3PB@meta.data[c("orig.ident", "condition")]

ddscd3 <- DESeqDataSetFromMatrix(countData = round(counts_pbcd3), 
                                 colData   = meta_pbcd3, 
                                 design = ~ condition)

ddscd3 <- DESeq(ddscd3)
rescd3 <- results(ddscd3, contrast = c("condition", "healthy", "diseased"))
rescd3_dataframe <- as.data.frame(rescd3)
rescd3_dataframe$gene <- rownames(rescd3_dataframe)

#scRepertoire----
scTCR <- readRDS(file = "C:/Users/...")
TCR <- scTCR %>% 
  filter(grepl(list = c("_PB_", "_CSF_")), cell_barcode_fmt, fixed = TRUE)

#Barcodes PB
barcode.pure <- str_extract(colnames(GSE291328_PB), "[ACGTN]{16}")
sample.prefix <- str_extract(colnames(GSE291328_PB), "^[^_]+_[^_]+")
new.names <- paste0(barcode.pure)
sum(duplicated(new.names))  # deve essere 0
GSE291328_PB <- RenameCells(GSE291328_PB, new.names = new.names)
view(GSE291328_PB@meta.data)
dup_mask <- duplicated(new.names) | duplicated(new.names, fromLast = TRUE)
sum(dup_mask)   
GSE291328_PB <- GSE291328_PB[, !dup_mask]
view(GSE291328_PB@meta.data)

#Barcodes CSF
barcode.pure <- str_extract(colnames(GSE291328_CSF), "[ACGTN]{16}")
sample.prefix <- str_extract(colnames(GSE291328_CSF), "^[^_]+_[^_]+")
new.names <- paste0(barcode.pure)
sum(duplicated(new.names))  # deve essere 0
GSE291328_CSF <- RenameCells(GSE291328_CSF, new.names = new.names)
view(GSE291328_CSF@meta.data)
dup_mask <- duplicated(new.names) | duplicated(new.names, fromLast = TRUE)
sum(dup_mask)   
GSE291328_CSF <- GSE291328_CSF[, !dup_mask]
view(GSE291328_CSF@meta.data)

#Contigs
TCR_df <- as.data.frame(TCR)
df_contig <- TCR_df %>%
  mutate(
    barcode           = cell_barcode_fmt,   
    contig_id         = paste(cell_barcode_fmt, chain, vgene_imm, sep = "_"),
    v_gene            = vgene_imm,
    d_gene            = NA_character_,                   
    j_gene            = jgene_imm,
    c_gene            = cgene_imm,
    cdr3              = CDR3_AA,
    cdr3_nt           = CDR3,                            
    reads             = UMIcount,                          
    umis              = UMIcount,
    productive        = TRUE,                             
    raw_clonotype_id  = clonotypeID_imm,
    condition         = Paper_ID_Diagnosis_loc) %>%
  select(barcode, contig_id, chain, v_gene, d_gene, j_gene, c_gene,
         cdr3, cdr3_nt, reads, umis, productive, raw_clonotype_id,
         Patient_ID, condition)   

contig.list <- split(df_contig,interaction(df_contig$Patient_ID, 
                                           df_contig$condition, sep = "_", drop = TRUE))
contig.list <- lapply(contig.list, function(x) select(x, -Patient_ID, -condition))

for (i in seq_along(contig.list)) {contig.list[[i]]$barcode <- str_extract(contig.list[[i]]$barcode, 
                                                                           "[ACGTN]{16}")} 
view(contig.list$barcode)

cTCR <- combineTCR(contig.list, samples = names(contig.list), 
                   removeNA = FALSE, removeMulti = FALSE   )

for (i in seq_along(cTCR)) {cTCR[[i]]$barcode <- str_extract(cTCR[[i]]$barcode, 
                                                             "[ACGTN]{16}")}

#scRNA+scTCR PB----
PBTCR <- combineExpression(
  cTCR,
  GSE291328_PB,             
  cloneCall   = "gene",         
  group.by    = "sample",     
  proportion  = TRUE,         
  cloneSize   = c(Rare = 1e-4, Small = 0.001, Medium = 0.01,
                  Large = 0.1, Hyperexpanded = 1))


#PROCESSING GSE291328_PB
GSE291328_PB[["percent.mt"]] <- PercentageFeatureSet(GSE291328_PB, pattern = "^MT-")
GSE291328_PB <- subset(GSE291328_PB, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 15)
GSE291328_PB <- SCTransform(GSE291328_PB, ncells = 2000, vars.to.regress = "percent.mt", verbose = TRUE) 
GSE291328_PB <- PrepSCTFindMarkers(GSE291328_PB) 
GSE291328_PB <- RunPCA(GSE291328_PB, npcs = 30)
GSE291328_PB <- IntegrateLayers(GSE291328_PB, method = HarmonyIntegration, normalization.method = "SCT",
                               orig.reduction = "pca", new.reduction = "harmony")
GSE291328_PB <- FindNeighbors(GSE291328_PB, reduction = "harmony", dims = 1:10)
GSE291328_PB <- FindClusters(GSE291328_PB, resolution = 0.5)
GSE291328_PB <- RunUMAP(GSE291328_PB, dims = 1:10)

DimPlot(GSE291328_PB, reduction = "umap", label = TRUE)

#CD3CD56 healthy
CD3CD56 <- WhichCells(PBTCR, expression = CD3E > 0.5 & NCAM1 > 0.5)
T56h <- subset(PBTCR, cells = CD3CD56, subset = condition == "HC")
T56r <- subset(PBTCR, cells = CD3CD56, subset = condition == "RRMS")
table(T56$condition, T56$patient_id)
T56$condition <- factor(T56$condition, levels = c("HC", "RRMS"))

clono_df <- T56h@meta.data %>%
  select(any_of(c("CTgene", "CTnt", "CTaa", "CTstrict",
                  "clonalFrequency", "clonalProportion", "cloneSize")))

clono_df <- clono_df %>%
  mutate(
    TCRa_gene = str_split_fixed(CTgene, "_", 2)[,1],
    TCRb_gene = str_split_fixed(CTgene, "_", 2)[,2],
    TCRa_aa   = str_split_fixed(CTaa, "_", 2)[,1],
    TCRb_aa   = str_split_fixed(CTaa, "_", 2)[,2])

clonotype_listh <- clono_df %>%
  filter(!is.na(CTstrict)) %>%
  count(CTstrict, TCRa_gene, TCRb_gene, TCRa_aa, TCRb_aa, sort = TRUE)

clonotype_listr <- clono_df %>%
  filter(!is.na(CTstrict)) %>%
  count(CTstrict, TCRa_gene, TCRb_gene, TCRa_aa, TCRb_aa, sort = TRUE)

tcrex_inputh <- clonotype_listh %>%
  mutate(TRBV_gene = str_remove_all(TCRb_gene, "\\.+.*$") %>% 
      str_extract("^TRBV[0-9A-Za-z\\-]+"),
    TRBJ_gene = str_extract(TCRb_gene, "TRBJ[0-9\\-]+"),
    CDR3_beta = TCRb_aa) %>%
  select(CDR3_beta, TRBV_gene, TRBJ_gene) %>%
  distinct() %>%           
  filter(!is.na(TRBV_gene), !is.na(TRBJ_gene), !is.na(CDR3_beta))

write.table(tcrex_inputh, file = "tcrex_input.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

tcrex_inputr <- clonotype_listr %>%
  mutate(TRBV_gene = str_remove_all(TCRb_gene, "\\.+.*$") %>% 
      str_extract("^TRBV[0-9A-Za-z\\-]+"),
    TRBJ_gene = str_extract(TCRb_gene, "TRBJ[0-9\\-]+"),
    CDR3_beta = TCRb_aa
  ) %>%
  select(CDR3_beta, TRBV_gene, TRBJ_gene) %>%
  distinct() %>%           
  filter(!is.na(TRBV_gene), !is.na(TRBJ_gene), !is.na(CDR3_beta))

#CD3CD56 diseased
clono_df <- T56r@meta.data %>%
  select(any_of(c("CTgene", "CTnt", "CTaa", "CTstrict",
                  "clonalFrequency", "clonalProportion", "cloneSize")))

clono_df <- clono_df %>%
  mutate(
    TCRa_gene = str_split_fixed(CTgene, "_", 2)[,1],
    TCRb_gene = str_split_fixed(CTgene, "_", 2)[,2],
    TCRa_aa   = str_split_fixed(CTaa, "_", 2)[,1],
    TCRb_aa   = str_split_fixed(CTaa, "_", 2)[,2])

clonotype_listh <- clono_df %>%
  filter(!is.na(CTstrict)) %>%
  count(CTstrict, TCRa_gene, TCRb_gene, TCRa_aa, TCRb_aa, sort = TRUE)

clonotype_listr <- clono_df %>%
  filter(!is.na(CTstrict)) %>%
  count(CTstrict, TCRa_gene, TCRb_gene, TCRa_aa, TCRb_aa, sort = TRUE)

tcrex_inputh <- clonotype_listh %>%
  mutate(TRBV_gene = str_remove_all(TCRb_gene, "\\.+.*$") %>% 
           str_extract("^TRBV[0-9A-Za-z\\-]+"),
         TRBJ_gene = str_extract(TCRb_gene, "TRBJ[0-9\\-]+"),
         CDR3_beta = TCRb_aa) %>%
  select(CDR3_beta, TRBV_gene, TRBJ_gene) %>%
  distinct() %>%           
  filter(!is.na(TRBV_gene), !is.na(TRBJ_gene), !is.na(CDR3_beta))

write.table(tcrex_inputh, file = "tcrex_input.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

tcrex_inputr <- clonotype_listr %>%
  mutate(TRBV_gene = str_remove_all(TCRb_gene, "\\.+.*$") %>% 
           str_extract("^TRBV[0-9A-Za-z\\-]+"),
         TRBJ_gene = str_extract(TCRb_gene, "TRBJ[0-9\\-]+"),
         CDR3_beta = TCRb_aa
  ) %>%
  select(CDR3_beta, TRBV_gene, TRBJ_gene) %>%
  distinct() %>%           
  filter(!is.na(TRBV_gene), !is.na(TRBJ_gene), !is.na(CDR3_beta))


#scRNA+scTCR CSF----
CSFTCR <- combineExpression(
  cTCR,
  GSE291328_CSF,             
  cloneCall   = "gene",         
  group.by    = "sample",     
  proportion  = TRUE,         
  cloneSize   = c(Rare = 1e-4, Small = 0.001, Medium = 0.01,
                  Large = 0.1, Hyperexpanded = 1))


#PROCESSING GSE291328_CSF
GSE291328_CSF[["percent.mt"]] <- PercentageFeatureSet(GSE291328_CSF, pattern = "^MT-")
GSE291328_CSF <- subset(GSE291328_CSF, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 15)
GSE291328_CSF <- SCTransform(GSE291328_CSF, ncells = 2000, vars.to.regress = "percent.mt", verbose = TRUE) 
GSE291328_CSF <- PrepSCTFindMarkers(GSE291328_CSF) 
GSE291328_CSF <- RunPCA(GSE291328_CSF, npcs = 30)
GSE291328_CSF <- IntegrateLayers(GSE291328_CSF, method = HarmonyIntegration, normalization.method = "SCT",
                                orig.reduction = "pca", new.reduction = "harmony")
GSE291328_CSF <- FindNeighbors(GSE291328_CSF, reduction = "harmony", dims = 1:10)
GSE291328_CSF <- FindClusters(GSE291328_CSF, resolution = 0.5)
GSE291328_CSF <- RunUMAP(GSE291328_CSF, dims = 1:10)

DimPlot(GSE291328_CSF, reduction = "umap", label = TRUE)

#CD3CD56 healthy
CD3CD56 <- WhichCells(CSFTCR, expression = CD3E > 0.5 & NCAM1 > 0.5)
T56h <- subset(CSFTCR, cells = CD3CD56, subset = condition == "HC")
T56r <- subset(CSFTCR, cells = CD3CD56, subset = condition == "RRMS")
table(T56$condition, T56$patient_id)
T56$condition <- factor(T56$condition, levels = c("HC", "RRMS"))

clono_df <- T56h@meta.data %>%
  select(any_of(c("CTgene", "CTnt", "CTaa", "CTstrict",
                  "clonalFrequency", "clonalProportion", "cloneSize")))

clono_df <- clono_df %>%
  mutate(
    TCRa_gene = str_split_fixed(CTgene, "_", 2)[,1],
    TCRb_gene = str_split_fixed(CTgene, "_", 2)[,2],
    TCRa_aa   = str_split_fixed(CTaa, "_", 2)[,1],
    TCRb_aa   = str_split_fixed(CTaa, "_", 2)[,2])

clonotype_listh <- clono_df %>%
  filter(!is.na(CTstrict)) %>%
  count(CTstrict, TCRa_gene, TCRb_gene, TCRa_aa, TCRb_aa, sort = TRUE)

clonotype_listr <- clono_df %>%
  filter(!is.na(CTstrict)) %>%
  count(CTstrict, TCRa_gene, TCRb_gene, TCRa_aa, TCRb_aa, sort = TRUE)

tcrex_inputh <- clonotype_listh %>%
  mutate(TRBV_gene = str_remove_all(TCRb_gene, "\\.+.*$") %>% 
           str_extract("^TRBV[0-9A-Za-z\\-]+"),
         TRBJ_gene = str_extract(TCRb_gene, "TRBJ[0-9\\-]+"),
         CDR3_beta = TCRb_aa) %>%
  select(CDR3_beta, TRBV_gene, TRBJ_gene) %>%
  distinct() %>%           
  filter(!is.na(TRBV_gene), !is.na(TRBJ_gene), !is.na(CDR3_beta))

write.table(tcrex_inputh, file = "tcrex_input.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

tcrex_inputr <- clonotype_listr %>%
  mutate(TRBV_gene = str_remove_all(TCRb_gene, "\\.+.*$") %>% 
           str_extract("^TRBV[0-9A-Za-z\\-]+"),
         TRBJ_gene = str_extract(TCRb_gene, "TRBJ[0-9\\-]+"),
         CDR3_beta = TCRb_aa
  ) %>%
  select(CDR3_beta, TRBV_gene, TRBJ_gene) %>%
  distinct() %>%           
  filter(!is.na(TRBV_gene), !is.na(TRBJ_gene), !is.na(CDR3_beta))

#CD3CD56 diseased
clono_df <- T56r@meta.data %>%
  select(any_of(c("CTgene", "CTnt", "CTaa", "CTstrict",
                  "clonalFrequency", "clonalProportion", "cloneSize")))

clono_df <- clono_df %>%
  mutate(
    TCRa_gene = str_split_fixed(CTgene, "_", 2)[,1],
    TCRb_gene = str_split_fixed(CTgene, "_", 2)[,2],
    TCRa_aa   = str_split_fixed(CTaa, "_", 2)[,1],
    TCRb_aa   = str_split_fixed(CTaa, "_", 2)[,2])

clonotype_listh <- clono_df %>%
  filter(!is.na(CTstrict)) %>%
  count(CTstrict, TCRa_gene, TCRb_gene, TCRa_aa, TCRb_aa, sort = TRUE)

clonotype_listr <- clono_df %>%
  filter(!is.na(CTstrict)) %>%
  count(CTstrict, TCRa_gene, TCRb_gene, TCRa_aa, TCRb_aa, sort = TRUE)

tcrex_inputh <- clonotype_listh %>%
  mutate(TRBV_gene = str_remove_all(TCRb_gene, "\\.+.*$") %>% 
           str_extract("^TRBV[0-9A-Za-z\\-]+"),
         TRBJ_gene = str_extract(TCRb_gene, "TRBJ[0-9\\-]+"),
         CDR3_beta = TCRb_aa) %>%
  select(CDR3_beta, TRBV_gene, TRBJ_gene) %>%
  distinct() %>%           
  filter(!is.na(TRBV_gene), !is.na(TRBJ_gene), !is.na(CDR3_beta))

write.table(tcrex_inputh, file = "tcrex_input.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

tcrex_inputr <- clonotype_listr %>%
  mutate(TRBV_gene = str_remove_all(TCRb_gene, "\\.+.*$") %>% 
           str_extract("^TRBV[0-9A-Za-z\\-]+"),
         TRBJ_gene = str_extract(TCRb_gene, "TRBJ[0-9\\-]+"),
         CDR3_beta = TCRb_aa
  ) %>%
  select(CDR3_beta, TRBV_gene, TRBJ_gene) %>%
  distinct() %>%           
  filter(!is.na(TRBV_gene), !is.na(TRBJ_gene), !is.na(CDR3_beta))