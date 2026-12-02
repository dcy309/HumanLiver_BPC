setwd("F:\\RFile\\scRNA-seq\\Hep")

scRNA_tissue <- readRDS("GSE202379_hepatocyte_cholangiocyte_subset_with_transition_labels.rds")

DefaultAssay(scRNA_tissue) <- "RNA"

scRNA_tissue <- NormalizeData(
  scRNA_tissue,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

DimPlot(
  scRNA_tissue,
  reduction = "umap_harmony_t.0",
  group.by = "cell.annotation",
  cols = c(
    "Hepatocytes" = "#3C78B5",
    "Cholangiocytes" = "#E07A5F"
  ),
  pt.size = 0.8,
  raster = TRUE
)

FeaturePlot(
  scRNA_tissue,
  reduction = "umap_harmony_t.0",
  features = c(
    "ALB", "HNF4A", "TTR", "CPS1",
    "KRT7", "KRT19", "SOX9", "EPCAM"
  ),
  order = TRUE,
  min.cutoff = "q05",
  max.cutoff = "q95",
  pt.size = 0.8,
  raster = TRUE,
  ncol = 4
)


DimPlot(
  scRNA_tissue,
  reduction = "umap_harmony_t.0",
  group.by = "cell.annotation",
  split.by = "Disease.status",
  cols = c(
    "Hepatocytes" = "#3C78B5",
    "Cholangiocytes" = "#E07A5F"
  ),
  pt.size = 0.8,
  raster = TRUE
)

markers_check <- c(
  "ALB", "HNF4A", "TTR", "APOA1",
  "ASGR1", "CPS1", "SLC10A1", "ABCB11",
  "KRT7", "KRT19", "SOX9", "EPCAM",
  "CFTR", "AQP1", "KLF5", "HNF1B"
)

DotPlot(
  scRNA_tissue,
  features = markers_check,
  group.by = "cell.annotation",
  scale = FALSE
) +
  scale_colour_gradientn(colours = rev(RColorBrewer::brewer.pal(11, "RdBu")))+
  RotatedAxis() +
  theme_classic(base_size = 13) +
  theme(axis.title = element_blank())

scRNA_tissue <- FindNeighbors(
  scRNA_tissue,
  reduction = "harmony_t.0",
  dims = 1:30,
  graph.name = c("hb_nn", "hb_snn")
)

resolutions <- c(0.1, 0.2, 0.3, 0.4, 0.6, 0.8)

for (res in resolutions) {
  scRNA_tissue <- FindClusters(
    scRNA_tissue,
    graph.name = "hb_snn",
    resolution = res,
    cluster.name = paste0("cluster_res_", res)
  )
}

plot_list <- lapply(resolutions, function(res) {
  DimPlot(
    scRNA_tissue,
    reduction = "umap_harmony_t.0",
    group.by = paste0("cluster_res_", res),
    label = TRUE,
    repel = TRUE,
    pt.size = 0.8,
    raster = TRUE
  ) +
    ggtitle(paste0("Resolution = ", res)) +
    NoLegend()
})

wrap_plots(plot_list, ncol = 2)

Idents(scRNA_tissue) <- "cluster_res_0.8"

DimPlot(
  scRNA_tissue,
  reduction = "umap_harmony_t.0",
  group.by = "cluster_res_0.8",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.8,
  raster = TRUE
)

library(dplyr)

DefaultAssay(scRNA_tissue) <- "RNA"

markers_res08 <- FindAllMarkers(
  scRNA_tissue,
  only.pos = TRUE,
  test.use = "wilcox",
  min.pct = 0.1,
  logfc.threshold = 0.25
)

markers_res08 <- markers_res08 %>%
  filter(p_val_adj < 0.05)

write.csv(
  markers_res08,
  "res08_all_markers.csv",
  row.names = FALSE
)

scRNA_tissue[["percent.mt"]] <- PercentageFeatureSet(
  scRNA_tissue,
  pattern = "^MT-"
)

scRNA_tissue[["percent.ribo"]] <- PercentageFeatureSet(
  scRNA_tissue,
  pattern = "^RP[SL]"
)

cluster_qc_res08 <- scRNA_tissue@meta.data %>%
  mutate(cluster = as.character(cluster_res_0.8)) %>%
  group_by(cluster) %>%
  summarise(
    n_cells = n(),
    median_nCount = median(nCount_RNA),
    median_nFeature = median(nFeature_RNA),
    median_percent_mt = median(percent.mt),
    median_percent_ribo = median(percent.ribo),
    .groups = "drop"
  ) %>%
  arrange(as.numeric(cluster))

cluster_qc_res08

VlnPlot(
  scRNA_tissue,
  features = c(
    "nCount_RNA",
    "nFeature_RNA",
    "percent.mt",
    "percent.ribo"
  ),
  group.by = "cluster_res_0.8",
  pt.size = 0,
  ncol = 2
)

grep("^MT-", rownames(scRNA_tissue), value = TRUE)[1:20]

grep("^RP[SL]", rownames(scRNA_tissue), value = TRUE)[1:20]

head(rownames(scRNA_tissue))

top50_res08 <- markers_res08 %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 50,
    with_ties = FALSE
  ) %>%
  ungroup()

write.csv(
  top50_res08,
  "res08_top50_markers.csv",
  row.names = FALSE
)

Idents(scRNA_tissue) <- "cluster_res_0.8"

remove_clusters <- c("11", "12", "14", "15", "16")

removed_cell_number <- table(Idents(scRNA_tissue))[
  remove_clusters
]

scRNA_tissue_clean <- subset(
  scRNA_tissue,
  idents = remove_clusters,
  invert = TRUE
)

scRNA_tissue_clean$cluster_res_0.8 <- droplevels(
  scRNA_tissue_clean$cluster_res_0.8
)

DimPlot(
  scRNA_tissue_clean,
  reduction = "umap_harmony_t.0",
  group.by = "cluster_res_0.8",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.8,
  raster = TRUE
)

umap_coord <- Embeddings(
  scRNA_tissue_clean,
  reduction = "umap_harmony_t.0"
)

cells_remove <- rownames(umap_coord)[
  umap_coord[, 1] < -3
]

scRNA_bea <- subset(
  scRNA_tissue_clean,
  cells = setdiff(
    colnames(scRNA_tissue_clean),
    cells_remove
  )
)

DimPlot(
  scRNA_tissue_clean2,
  reduction = "umap_harmony_t.0",
  group.by = "cluster_res_0.8",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.8,
  raster = TRUE
)

DefaultAssay(scRNA_tissue_clean2) <- "RNA"
Idents(scRNA_tissue_clean2) <- "cluster_res_0.8"

scRNA_tissue_clean2$cluster_res_0.8 <- droplevels(
  scRNA_tissue_clean2$cluster_res_0.8
)

markers_clean_res08 <- FindAllMarkers(
  scRNA_tissue_clean2,
  only.pos = TRUE,
  test.use = "wilcox",
  min.pct = 0.1,
  logfc.threshold = 0.25
)

markers_clean_res08 <- markers_clean_res08 %>%
  filter(p_val_adj < 0.05)

write.csv(
  markers_clean_res08,
  "clean_res08_all_markers.csv",
  row.names = FALSE
)

top50_clean_res08 <- markers_clean_res08 %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 50,
    with_ties = FALSE
  ) %>%
  ungroup()

write.csv(
  top50_clean_res08,
  "clean_res08_top50_markers.csv",
  row.names = FALSE
)


Idents(scRNA_tissue_clean2) <- "cluster_res_0.8"

candidate_obj <- subset(
  scRNA_tissue_clean2,
  idents = c("7", "13", "17")
)

hep_markers <- c(
  "ALB", "HNF4A", "TTR", "ASGR1",
  "FABP1", "CPS1", "SLC10A1", "ABCB11"
)

chol_markers <- c(
  "KRT7", "KRT19", "EPCAM", "SOX9",
  "CFTR", "AQP1", "HNF1B", "CLDN4"
)

plasticity_markers <- c(
  "SOX4", "KLF6", "KRT23", "FGF13",
  "NCAM1", "PROM1", "CD24", "TNFRSF12A"
)

DotPlot(
  scRNA_tissue_clean2,
  features = list(
    Hepatocyte = hep_markers,
    Cholangiocyte = chol_markers,
    Plasticity = plasticity_markers
  ),
  group.by = "cluster_res_0.8",
  scale = FALSE
) +
  RotatedAxis() +
  scale_colour_gradientn(
    colours = rev(RColorBrewer::brewer.pal(11, "RdBu"))
  ) +
  theme_classic(base_size = 12) +
  theme(axis.title = element_blank())

cluster_id <- as.character(
  scRNA_tissue_clean2$cluster_res_0.8
)

scRNA_tissue_clean2$hepatobiliary_identity <- "Hepatocyte"

scRNA_tissue_clean2$hepatobiliary_identity[
  cluster_id %in% c("8", "10")
] <- "Cholangiocyte"

scRNA_tissue_clean2$hepatobiliary_identity[
  cluster_id %in% c("7", "13", "17")
] <- "Biphenotypic"

scRNA_tissue_clean2$hepatobiliary_identity <- factor(
  scRNA_tissue_clean2$hepatobiliary_identity,
  levels = c(
    "Hepatocyte",
    "Cholangiocyte",
    "Biphenotypic"
  )
)

table(scRNA_tissue_clean2$hepatobiliary_identity)

DimPlot(
  scRNA_tissue,
  reduction = "umap_harmony_t.0",
  group.by = "hepatobiliary_identity",
  order = c(
    "Hepatocyte",
    "Cholangiocyte",
    "Biphenotypic"
  ),
  cols = c(
    "Hepatocyte" = "#4DBBD5",
    "Biphenotypic" = "#EFC000",
    "Cholangiocyte" = "#3C5488"
  ),
  pt.size = 0.8,
  raster = TRUE
) +
  ggtitle("Hepatobiliary cell states") +
  theme_void(base_size = 14) +
  theme(
    legend.title = element_blank(),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )

library(dplyr)

DefaultAssay(scRNA_tissue_clean2) <- "RNA"
Idents(scRNA_tissue_clean2) <- "hepatobiliary_identity"

markers_hepatobiliary <- FindAllMarkers(
  scRNA_tissue_clean2,
  only.pos = TRUE,
  test.use = "wilcox",
  min.pct = 0.1,
  logfc.threshold = 0.25
) %>%
  filter(p_val_adj < 0.05)

write.csv(
  markers_hepatobiliary,
  "hepatobiliary_identity_all_markers.csv",
  row.names = FALSE
)

top50_hepatobiliary <- markers_hepatobiliary %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 50,
    with_ties = FALSE
  ) %>%
  ungroup()

write.csv(
  top50_hepatobiliary,
  "hepatobiliary_identity_top50_markers.csv",
  row.names = FALSE
)

bip_vs_hep <- FindMarkers(
  scRNA_tissue_clean2,
  ident.1 = "Biphenotypic",
  ident.2 = "Hepatocyte",
  only.pos = TRUE,
  min.pct = 0.1,
  logfc.threshold = 0.25
) %>%
  tibble::rownames_to_column("gene")

bip_vs_chol <- FindMarkers(
  scRNA_tissue_clean2,
  ident.1 = "Biphenotypic",
  ident.2 = "Cholangiocyte",
  only.pos = TRUE,
  min.pct = 0.1,
  logfc.threshold = 0.25
) %>%
  tibble::rownames_to_column("gene")

biphenotypic_specific_markers <- inner_join(
  bip_vs_hep,
  bip_vs_chol,
  by = "gene",
  suffix = c("_vs_hep", "_vs_chol")
) %>%
  filter(
    p_val_adj_vs_hep < 0.05,
    p_val_adj_vs_chol < 0.05,
    avg_log2FC_vs_hep > 0.25,
    avg_log2FC_vs_chol > 0.25
  ) %>%
  mutate(
    specificity_score = pmin(
      avg_log2FC_vs_hep,
      avg_log2FC_vs_chol
    )
  ) %>%
  arrange(desc(specificity_score))

write.csv(
  biphenotypic_specific_markers,
  "biphenotypic_specific_markers.csv",
  row.names = FALSE
)


scRNA_tissue_clean2$hepatobiliary_identity <- factor(
  scRNA_tissue_clean2$hepatobiliary_identity,
  levels = c("Hepatocyte", "Biphenotypic", "Cholangiocyte")
)

library(Seurat)
library(ComplexHeatmap)
library(circlize)
library(grid)

marker_list <- list(
  "Hepatocyte identity" = c(
    "ALB", "HNF4A", "TTR",
    "CPS1", "CYP2E1", "GSTA1"
  ),
  "Cholangiocyte identity" = c(
    "KRT7", "KRT19", "SOX9",
    "CD24", "BICC1", "TNFRSF12A"
  ),
  "Biphenotypic plasticity" = c(
    "SOX4", "KLF6", "KRT23",
    "AKR1B10", "SERPINE1", "PLOD2"
  )
)

genes_use <- intersect(
  unlist(marker_list),
  rownames(scRNA_bea)
)

scRNA_bea$hepatobiliary_identity <- factor(
  scRNA_bea$hepatobiliary_identity,
  levels = c(
    "Hepatocyte",
    "Biphenotypic",
    "Cholangiocyte"
  )
)

avg_exp <- AverageExpression(
  scRNA_bea,
  assays = "modified",
  features = genes_use,
  group.by = "hepatobiliary_identity",
  layer = "data"
)$modified

group_order <- c(
  "Hepatocyte",
  "Cholangiocyte",
  "Biphenotypic"
)

avg_exp <- avg_exp[
  genes_use,
  group_order,
  drop = FALSE
]

heat_z <- t(scale(t(avg_exp)))

heat_z[heat_z > 2] <- 2
heat_z[heat_z < -2] <- -2

gene_module <- factor(
  rep(names(marker_list), lengths(marker_list)),
  levels = names(marker_list)
)

names(gene_module) <- unlist(marker_list)
gene_module <- gene_module[rownames(heat_z)]

Heatmap(
  heat_z,
  name = "Z-score",
  
  col = colorRamp2(
    c(-2, 0, 2),
    c("#2166AC", "#F7F7F7", "#B2182B")
  ),
  
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  
  row_split = gene_module,
  row_gap = unit(2.5, "mm"),
  
  column_names_gp = gpar(
    fontsize = 12,
    fontface = "bold"
  ),
  
  row_names_gp = gpar(
    fontsize = 11,
    fontface = "italic"
  ),
  
  rect_gp = gpar(
    col = "white",
    lwd = 1
  ),
  
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(
      sprintf("%.2f", heat_z[i, j]),
      x,
      y,
      gp = gpar(
        fontsize = 9,
        fontface = "bold",
        col = ifelse(
          abs(heat_z[i, j]) > 1.1,
          "white",
          "#202124"
        )
      )
    )
  },
  
  heatmap_legend_param = list(
    title = "Relative\nexpression",
    at = c(-2, 0, 2),
    labels = c("Low", "Mean", "High")
  ),
  
  column_title = "Hepatobiliary cell-state signatures",
  column_title_gp = gpar(
    fontsize = 14,
    fontface = "bold"
  )
)



library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

signature_list <- list(
  Hepatocyte = c(
    "HNF4A", "CPS1", "ASGR1", "SLC10A1",
    "ABCB11", "CYP2E1", "GSTA1", "FABP1"
  ),
  Cholangiocyte = c(
    "KRT7", "KRT19", "SOX9", "CFTR",
    "BICC1", "HNF1B", "EPCAM", "TNFRSF12A"
  )
)

signature_list <- lapply(
  signature_list,
  intersect,
  y = rownames(scRNA_bea[["modified"]])
)

scRNA_bea <- AddModuleScore(
  scRNA_bea,
  features = signature_list,
  assay = "modified",
  name = c("Hepatocyte_score", "Cholangiocyte_score"),
  seed = 123
)

score_df <- scRNA_bea@meta.data %>%
  select(
    hepatobiliary_identity,
    Hepatocyte_score1,
    Cholangiocyte_score2
  ) %>%
  pivot_longer(
    cols = ends_with(c("score1", "score2")),
    names_to = "Signature",
    values_to = "Score"
  ) %>%
  mutate(
    hepatobiliary_identity = factor(
      hepatobiliary_identity,
      levels = c(
        "Hepatocyte",
        "Cholangiocyte",
        "Biphenotypic"
      )
    ),
    Signature = recode(
      Signature,
      Hepatocyte_score1 = "Hepatocyte signature",
      Cholangiocyte_score2 = "Cholangiocyte signature"
    )
  )

identity_cols <- c(
  "Hepatocyte" = "#4DBBD5",
  "Biphenotypic" = "#EFC000",
  "Cholangiocyte" = "#3C5488"
)

score_df$hepatobiliary_identity <- factor(
  score_df$hepatobiliary_identity,
  levels = c(
    "Hepatocyte",
    "Biphenotypic",
    "Cholangiocyte"
  )
)


ggplot(
  score_df,
  aes(
    x = hepatobiliary_identity,
    y = Score,
    fill = hepatobiliary_identity
  )
) +
  geom_violin(
    trim = TRUE,
    scale = "width",
    color = NA,
    alpha = 0.85
  ) +
  geom_boxplot(
    width = 0.14,
    outlier.shape = NA,
    fill = "white",
    color = "#303030",
    linewidth = 0.45
  ) +
  stat_summary(
    fun = median,
    geom = "point",
    shape = 21,
    size = 2.4,
    fill = "white",
    color = "black",
    stroke = 0.6
  ) +
  facet_wrap(
    ~Signature,
    nrow = 1,
    scales = "free_y"
  ) +
  scale_fill_manual(values = identity_cols) +
  labs(
    x = NULL,
    y = "Module score"
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 25,
      hjust = 1,
      face = "bold"
    ),
    axis.title.y = element_text(face = "bold"),
    strip.background = element_blank(),
    strip.text = element_text(
      size = 13,
      face = "bold"
    ),
    panel.spacing = unit(1.2, "cm")
  )

saveRDS(scRNA_tissue_clean2,"scRNA_tissue_clean2.rds")

scRNA_tissue <- readRDS("scRNA_tissue_clean2.rds")

table(scRNA_tissue$Disease.status)

table(
  scRNA_tissue$hepatobiliary_identity,
  useNA = "ifany"
)

biphenotypic_label <- "Biphenotypic"
hepatocyte_label <- "Hepatocyte"
cholangiocyte_label <- "Cholangiocyte"

DefaultAssay(scRNA_tissue) <- "RNA"
Idents(scRNA_tissue) <- "hepatobiliary_identity"

deg_bip_vs_hep <- FindMarkers(
  scRNA_tissue,
  assay = "RNA",
  ident.1 = biphenotypic_label,
  ident.2 = hepatocyte_label,
  test.use = "wilcox",
  only.pos = FALSE,
  min.pct = 0.05,
  logfc.threshold = 0
) %>%
  rownames_to_column("gene")

if ("avg_logFC" %in% colnames(deg_bip_vs_hep)) {
  colnames(deg_bip_vs_hep)[
    colnames(deg_bip_vs_hep) == "avg_logFC"
  ] <- "avg_log2FC"
}

deg_bip_vs_hep <- deg_bip_vs_hep %>%
  mutate(
    comparison = "Biphenotypic_vs_Hepatocytes",
    direction = case_when(
      p_val_adj < 0.05 & avg_log2FC >= 0.25 ~
        "Up_in_biphenotypic",
      p_val_adj < 0.05 & avg_log2FC <= -0.25 ~
        "Up_in_hepatocytes",
      TRUE ~ "Not_significant"
    )
  ) %>%
  arrange(
    p_val_adj,
    desc(abs(avg_log2FC))
  )

deg_bip_vs_chol <- FindMarkers(
  scRNA_tissue,
  assay = "RNA",
  ident.1 = biphenotypic_label,
  ident.2 = cholangiocyte_label,
  test.use = "wilcox",
  only.pos = FALSE,
  min.pct = 0.05,
  logfc.threshold = 0
) %>%
  rownames_to_column("gene")

if ("avg_logFC" %in% colnames(deg_bip_vs_chol)) {
  colnames(deg_bip_vs_chol)[
    colnames(deg_bip_vs_chol) == "avg_logFC"
  ] <- "avg_log2FC"
}

deg_bip_vs_chol <- deg_bip_vs_chol %>%
  mutate(
    comparison = "Biphenotypic_vs_Cholangiocytes",
    direction = case_when(
      p_val_adj < 0.05 & avg_log2FC >= 0.25 ~
        "Up_in_biphenotypic",
      p_val_adj < 0.05 & avg_log2FC <= -0.25 ~
        "Up_in_cholangiocytes",
      TRUE ~ "Not_significant"
    )
  ) %>%
  arrange(
    p_val_adj,
    desc(abs(avg_log2FC))
  )

deg_bip_vs_hep_sig <- deg_bip_vs_hep %>%
  filter(
    p_val_adj < 0.05,
    abs(avg_log2FC) >= 0.25
  )

deg_bip_vs_chol_sig <- deg_bip_vs_chol %>%
  filter(
    p_val_adj < 0.05,
    abs(avg_log2FC) >= 0.25
  )

write.csv(
  deg_bip_vs_hep,
  "Biphenotypic_vs_Hepatocytes_DEG.csv",
  row.names = FALSE
)

write.csv(
  deg_bip_vs_chol,
  "Biphenotypic_vs_Cholangiocytes_DEG.csv",
  row.names = FALSE
)

####出图####

scRNA_tissue$fig1_celltype <- "Other cells"

scRNA_tissue$fig1_celltype[
  scRNA_tissue$cell.annotation == "Hepatocytes"
] <- "Hepatocytes"

scRNA_tissue$fig1_celltype[
  scRNA_tissue$cell.annotation == "Cholangiocytes"
] <- "Cholangiocytes"

scRNA_tissue$fig1_celltype <- factor(
  scRNA_tissue$fig1_celltype,
  levels = c(
    "Other cells",
    "Hepatocytes",
    "Cholangiocytes"
  )
)

p_umap <- DimPlot(
  scRNA_tissue,
  reduction = "umap_harmony_t.0",
  group.by = "cell.annotation",
  order = c(
    "Hepatocytes",
    "Cholangiocytes"
  ),
  cols = c(
    "Hepatocytes" = "#1F4E79",
    "Cholangiocytes" = "#F28E2B"
  ),
  pt.size = 0.8
) +
  labs(
    title = "Hepatocytes and cholangiocytes in the liver cell atlas"
  ) +
  theme_void(base_size = 14) +
  theme(
    legend.title = element_blank(),
    legend.text = element_text(size = 11),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    )
  )

p_umap <- LabelClusters(
  plot = p_umap,
  id = "cell.annotation",
  clusters = c(
    "Hepatocytes",
    "Cholangiocytes"
  ),
  labels = c(
    "Hepatocytes",
    "Cholangiocytes"
  ),
  repel = TRUE,
  box = FALSE,
  size = 5,
  fontface = "bold"
)

p_umap + NoLegend()

hep_recluster <- subset(
  scRNA_tissue,
  subset = cell.annotation == "Hepatocytes"
)


library(harmony)

DefaultAssay(hep_recluster) <- "RNA"

hep_recluster <- NormalizeData(
  hep_recluster,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

hep_recluster <- FindVariableFeatures(
  hep_recluster,
  selection.method = "vst",
  nfeatures = 3000
)

hep_recluster <- ScaleData(
  hep_recluster,
  features = VariableFeatures(hep_recluster)
)

hep_recluster <- RunPCA(
  hep_recluster,
  features = VariableFeatures(hep_recluster),
  npcs = 50
)

DefaultAssay(hep_recluster) <- "RNA"

hep_recluster <- RunHarmony(
  hep_recluster,
  group.by.vars = "Patient.ID",
  reduction.use = "pca",
  reduction.save = "harmony_hep"
)

hep_recluster <- RunUMAP(
  hep_recluster,
  reduction = "harmony_hep",
  dims = 1:30,
  reduction.name = "umap_hep_harmony"
)

hep_recluster <- FindNeighbors(
  hep_recluster,
  reduction = "harmony_hep",
  dims = 1:30
)

hep_recluster <- FindClusters(
  hep_recluster,
  resolution = 0.6
)

fig1b_cluster <- DimPlot(
  hep_recluster,
  reduction = "umap_hep_harmony",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.8
) +
  labs(
    title = "Reclustering of hepatocytes"
  ) +
  theme_void(base_size = 14) +
  theme(
    legend.title = element_blank(),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )

fig1b_old_identity <- DimPlot(
  hep_recluster,
  reduction = "umap_hep_harmony",
  group.by = "hepatobiliary_identity",
  pt.size = 0.8
) +
  labs(
    title = "Previous hepatobiliary annotation"
  ) +
  theme_void(base_size = 14) +
  theme(
    legend.title = element_blank(),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )


library(Seurat)
library(dplyr)

DefaultAssay(hep_recluster) <- "RNA"
Idents(hep_recluster) <- "seurat_clusters"

hep_all_markers <- FindAllMarkers(
  hep_recluster,
  assay = "RNA",
  only.pos = TRUE,
  test.use = "wilcox",
  min.pct = 0.20,
  logfc.threshold = 0.25
)

hep_top50_markers <- hep_all_markers %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 50,
    with_ties = FALSE
  ) %>%
  ungroup()

write.csv(
  hep_all_markers,
  "hepatocyte_recluster_all_markers.csv",
  row.names = FALSE
)

write.csv(
  hep_top50_markers,
  "hepatocyte_recluster_top50_markers.csv",
  row.names = FALSE
)

hep_recluster$cluster_original <- as.character(
  hep_recluster$seurat_clusters
)

hep_recluster$cluster_discovery <- as.character(
  hep_recluster$cluster_original
)

hep_recluster$cluster_discovery[
  hep_recluster$cluster_original %in% c("6", "9", "10")
] <- "6"

hep_recluster$cluster_discovery[
  hep_recluster$cluster_original == "7"
] <- "7"

hep_recluster$cluster_discovery[
  hep_recluster$cluster_original == "8"
] <- "8"

hep_recluster$cluster_discovery[
  hep_recluster$cluster_original == "11"
] <- "9"

hep_recluster$cluster_discovery <- factor(
  hep_recluster$cluster_discovery,
  levels = as.character(0:9)
)

cluster_discovery_cols <- c(
  "0" = "#4E79A7",
  "1" = "#A0CBE8",
  "2" = "#59A14F",
  "3" = "#8CD17D",
  "4" = "#B6992D",
  "5" = "#F1CE63",
  "6" = "#7651A1",
  "7" = "#D37295",
  "8" = "#9D7660",
  "9" = "#BAB0AC"
)

fig1b_cluster <- DimPlot(
  hep_recluster,
  reduction = "umap_hep_harmony",
  group.by = "cluster_discovery",
  order = c(
    "0", "1", "2", "3", "4",
    "5", "7", "8", "9", "6"
  ),
  cols = cluster_discovery_cols,
  label = TRUE,
  repel = TRUE,
  label.size = 5,
  pt.size = 0.1
) +
  labs(
    title = "Reclustering of hepatocytes"
  ) +
  theme_void(base_size = 14) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    )
  )

fig1b_cluster

discovery_marker_panel <- list(
  "Hepatic identity" = c(
    "HNF4A",
    "ALB",
    "TTR",
    "APOE",
    "TF"
  ),
  "Biliary identity" = c(
    "SOX9",
    "KRT19",
    "EPCAM",
    "KRT7",
    "CFTR",
    "BICC1",
    "DCDC2",
    "KRT23"
  ),
  "Progenitor identity" = c(
    "CDH6",
    "CD24",
    "PROM1",
    "NCAM1",
    "FGFR2",
    "TACSTD2"
  ),
  "Cluster-specific signature" = c(
    "SOX4",
    
    "LGALS3",
    
    "IGFBP3",
    "PHLDA1"
  )
)

discovery_marker_panel <- lapply(
  discovery_marker_panel,
  function(x) {
    intersect(
      x,
      rownames(hep_recluster)
    )
  }
)

discovery_marker_panel <- discovery_marker_panel[
  lengths(discovery_marker_panel) > 0
]

library(RColorBrewer)

fig1c_identity_dotplot <- DotPlot(
  hep_recluster_1,
  features = discovery_marker_panel,
  group.by = "cluster_discovery",
  assay = "RNA",
  dot.scale = 7,
  scale = TRUE
) +
  scale_colour_gradientn(
    colours = rev(
      RColorBrewer::brewer.pal(
        11,
        "RdBu"
      )
    )
  ) +
  labs(
    x = NULL,
    y = "Hepatocyte cluster",
    color = "Average\nexpression",
    size = "Percent\nexpressed"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.major = element_line(
      color = "#E8E8E8",
      linewidth = 0.3
    ),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      size = 10,
      face = "italic"
    ),
    axis.text.y = element_text(
      size = 11,
      face = "bold"
    ),
    strip.background = element_rect(
      fill = "#F2F2F2",
      color = "#BDBDBD"
    ),
    strip.text = element_text(
      size = 10,
      face = "bold"
    )
  )

fig1c_identity_dotplot

Idents(hep_recluster) <- "cluster_original"

cells_to_keep <- WhichCells(object = hep_recluster) #保留目标细胞/细胞亚群

cells_to_delete <- WhichCells(object = hep_recluster,
                              idents = c("6"),
                              expression = SOX9 == 0)

cells <- setdiff(cells_to_keep,cells_to_delete)

hep_recluster_1 <- subset(hep_recluster, cells = cells)

DefaultAssay(hep_recluster_1) <- "RNA"

cd24_expression <- FetchData(
  hep_recluster_1,
  vars = "CD24",
  slot = "data"
)

hep_recluster_1$CD24_positive <- cd24_expression[
  colnames(hep_recluster_1),
  "CD24"
] > 0

hep_recluster_1$cd24_gsea_group <- NA_character_

hep_recluster_1$cd24_gsea_group[
  hep_recluster_1$cluster_discovery == "6" &
    hep_recluster_1$CD24_positive
] <- "Cluster6_CD24pos"

hep_recluster_1$cd24_gsea_group[
  hep_recluster_1$cluster_discovery != "6"
] <- "Outside_cluster6"

cells_cd24_gsea <- colnames(hep_recluster_1)[
  !is.na(hep_recluster_1$cd24_gsea_group)
]

hep_cd24_gsea <- subset(
  hep_recluster_1,
  cells = cells_cd24_gsea
)

Idents(hep_cd24_gsea) <- "cd24_gsea_group"

deg_cd24pos_vs_outside <- FindMarkers(
  hep_cd24_gsea,
  assay = "RNA",
  ident.1 = "Cluster6_CD24pos",
  ident.2 = "Outside_cluster6",
  test.use = "wilcox",
  only.pos = FALSE,
  min.pct = 0.05,
  logfc.threshold = 0,
  return.thresh = 1
) %>%
  tibble::rownames_to_column("gene")

if ("avg_logFC" %in% colnames(deg_cd24pos_vs_outside)) {
  colnames(deg_cd24pos_vs_outside)[
    colnames(deg_cd24pos_vs_outside) == "avg_logFC"
  ] <- "avg_log2FC"
}

deg_cd24pos_vs_outside <- deg_cd24pos_vs_outside %>%
  dplyr::mutate(
    comparison = "Cluster6_CD24pos_vs_outside_cluster6",
    direction = dplyr::case_when(
      avg_log2FC > 0 ~ "Up_in_cluster6_CD24pos",
      avg_log2FC < 0 ~ "Up_outside_cluster6",
      TRUE ~ "Unchanged"
    )
  ) %>%
  dplyr::arrange(
    dplyr::desc(avg_log2FC)
  )

write.csv(
  deg_cd24pos_vs_outside,
  "Cluster6_CD24pos_vs_outside_cluster6_DEG.csv",
  row.names = FALSE
)

gene_list_cd24 <- deg_cd24pos_vs_outside$avg_log2FC

names(gene_list_cd24) <- deg_cd24pos_vs_outside$gene

gene_list_cd24 <- gene_list_cd24[
  is.finite(gene_list_cd24)
]

gene_list_cd24 <- gene_list_cd24[
  !duplicated(names(gene_list_cd24))
]

gene_list_cd24 <- sort(
  gene_list_cd24,
  decreasing = TRUE
)

library(msigdbr)
library(clusterProfiler)

hallmark_t2g <- msigdbr(
  species = "Homo sapiens",
  collection = "H"
) %>%
  dplyr::select(
    term = gs_name,
    gene = gene_symbol
  ) %>%
  dplyr::distinct()

set.seed(123)

gsea_hallmark_cd24 <- GSEA(
  geneList = gene_list_cd24,
  TERM2GENE = hallmark_t2g,
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  eps = 0,
  seed = TRUE,
  verbose = FALSE
)

gsea_hallmark_cd24_df <- as.data.frame(
  gsea_hallmark_cd24
) %>%
  dplyr::arrange(
    p.adjust,
    dplyr::desc(abs(NES))
  )

gobp_t2g <- msigdbr(
  species = "Homo sapiens",
  collection = "C5",
  subcollection = "GO:BP"
) %>%
  dplyr::select(
    term = gs_name,
    gene = gene_symbol
  ) %>%
  dplyr::distinct()

set.seed(123)

gsea_gobp_cd24 <- GSEA(
  geneList = gene_list_cd24,
  TERM2GENE = gobp_t2g,
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  eps = 0,
  seed = TRUE,
  verbose = FALSE
)

gsea_gobp_cd24_df <- as.data.frame(
  gsea_gobp_cd24
) %>%
  dplyr::arrange(
    p.adjust,
    dplyr::desc(abs(NES))
  )

library(org.Hs.eg.db)

gene_symbol_score_cd24 <- tibble::tibble(
  SYMBOL = names(gene_list_cd24),
  score = as.numeric(gene_list_cd24)
)

symbol_entrez_cd24 <- clusterProfiler::bitr(
  gene_symbol_score_cd24$SYMBOL,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

gene_entrez_score_cd24 <- gene_symbol_score_cd24 %>%
  dplyr::inner_join(
    symbol_entrez_cd24,
    by = "SYMBOL"
  ) %>%
  dplyr::group_by(ENTREZID) %>%
  dplyr::slice_max(
    order_by = abs(score),
    n = 1,
    with_ties = FALSE
  ) %>%
  dplyr::ungroup()

gene_list_kegg_cd24 <- gene_entrez_score_cd24$score

names(gene_list_kegg_cd24) <- gene_entrez_score_cd24$ENTREZID

gene_list_kegg_cd24 <- sort(
  gene_list_kegg_cd24,
  decreasing = TRUE
)

set.seed(123)

gsea_kegg_cd24 <- gseKEGG(
  geneList = gene_list_kegg_cd24,
  organism = "hsa",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  eps = 0,
  seed = TRUE,
  verbose = FALSE
)

gsea_kegg_cd24_readable <- setReadable(
  gsea_kegg_cd24,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID"
)

gsea_kegg_cd24_df <- as.data.frame(
  gsea_kegg_cd24_readable
) %>%
  dplyr::arrange(
    p.adjust,
    dplyr::desc(abs(NES))
  )

extract_cd24_positive <- function(
    gsea_df,
    database_name,
    n_pathway = 20
) {
  
  gsea_df %>%
    dplyr::filter(
      !is.na(NES),
      !is.na(p.adjust),
      NES > 0,
      p.adjust < 0.05
    ) %>%
    dplyr::arrange(
      p.adjust,
      dplyr::desc(NES)
    ) %>%
    dplyr::slice_head(
      n = n_pathway
    ) %>%
    dplyr::mutate(
      Database = database_name,
      .before = 1
    ) %>%
    dplyr::select(
      Database,
      ID,
      Description,
      setSize,
      enrichmentScore,
      NES,
      p.adjust,
      core_enrichment
    )
}

top_hallmark_cd24 <- extract_cd24_positive(
  gsea_hallmark_cd24_df,
  "Hallmark"
)

top_gobp_cd24 <- extract_cd24_positive(
  gsea_gobp_cd24_df,
  "GO_BP"
)

top_kegg_cd24 <- extract_cd24_positive(
  gsea_kegg_cd24_df,
  "KEGG"
)

top_cd24_positive_gsea <- dplyr::bind_rows(
  top_hallmark_cd24,
  top_gobp_cd24,
  top_kegg_cd24
)

write.csv(
  top_cd24_positive_gsea,
  "Cluster6_CD24pos_positive_GSEA_top_results.csv",
  row.names = FALSE
)

gsea_go <- gsea_gobp_cd24

pathway_ids <- c(
  "GOBP_CELL_JUNCTION_ORGANIZATION",
  "GOBP_POSITIVE_REGULATION_OF_CELL_POPULATION_PROLIFERATION"
)

gsea_go@result[
  gsea_go@result$ID %in% pathway_ids,
  c(
    "ID",
    "Description",
    "setSize",
    "NES",
    "p.adjust",
    "core_enrichment"
  )
]
   
library(GseaVis)

fig_cell_junction <- GseaVis::gseaNb(
  object = gsea_go,
  geneSetID =
    "GOBP_CELL_JUNCTION_ORGANIZATION",
  
  subPlot = 2,
  lineSize = 1,
  
  curveCol = rep(
    "#F28E2B",
    3
  ),
  
  rankCol = c(
    "#1F4E79",
    "#F7F7F7",
    "#F28E2B"
  ),
  
  htCol = c(
    "#1F4E79",
    "#F28E2B"
  ),
  
  addPval = TRUE,
  nesDigit = 2,
  pDigit = 2,
  
  markTopgene = TRUE,
  topGeneN = 5,
  geneSize = 3.5,
  geneCol = "#333333",
  
  rmPrefix = TRUE,
  termWidth = 45,
  legend.position = "right"
)

fig_cell_junction

fig_cell_junction <- GseaVis::gseaNb(
  object = gsea_go,
  geneSetID =
    "GOBP_CELL_JUNCTION_ORGANIZATION",
  
  subPlot = 2,
  lineSize = 1,
  
  curveCol = rep("#F28E2B", 3),
  rankCol = c(
    "#1F4E79",
    "#F7F7F7",
    "#F28E2B"
  ),
  htCol = c(
    "#1F4E79",
    "#F28E2B"
  ),
  
  addPval = TRUE,
  
  addGene = TRUE,
  rank.gene = c(
    "CDH6",
    "CLDN4",
    "CLDN7",
    "DSP",
    "ITGA3"
  ),
  
  geneSize = 3.5,
  geneCol = "#333333",
  max.overlaps = 20,
  
  rmPrefix = TRUE,
  termWidth = 45
)

fig_cell_junction



fig_cell_junction <- GseaVis::gseaNb(
  object = gsea_go,
  geneSetID =
    "GOBP_CELL_JUNCTION_ORGANIZATION",
  
  subPlot = 2,
  lineSize = 1,
  
  curveCol = rep(
    "#F28E2B",
    3
  ),
  
  rankCol = c(
    "#1F4E79",
    "#F7F7F7",
    "#F28E2B"
  ),
  
  htCol = c(
    "#1F4E79",
    "#F28E2B"
  ),
  
  addPval = TRUE,
  nesDigit = 2,
  pDigit = 2,
  
  addGene = FALSE,
  rank.gene = NULL,
  
  markTopgene = TRUE,
  topGeneN = 5,
  geneSize = 3.5,
  
  rmPrefix = TRUE,
  termWidth = 45,
  legend.position = "right"
)

fig_cell_junction

junction_result <- gsea_go@result[
  gsea_go@result$ID ==
    "GOBP_CELL_JUNCTION_ORGANIZATION",
  ,
  drop = FALSE
]

junction_core <- strsplit(
  junction_result$core_enrichment,
  "/"
)[[1]]

junction_show_genes <- c(
  "CDH6",
  "CLDN4",
  "CLDN7",
  "CLDN1",
  "OCLN",
  "DSP",
  "DSG2",
  "F11R",
  "PARD6B",
  "ITGA3"
)

junction_show_genes <- intersect(
  junction_show_genes,
  junction_core
)

junction_show_genes

junction_curve_genes <- c(
  "CDH6",
  "CLDN4",
  "CLDN7",
  "OCLN",
  "DSP",
  "DSG2",
  "PARD6B",
  "ITGA3"
)

fig_cell_junction_curve <- GseaVis::gseaNb(
  object = gsea_go,
  geneSetID =
    "GOBP_CELL_JUNCTION_ORGANIZATION",
  
  subPlot = 2,
  lineSize = 1.1,
  
  newGsea = TRUE,
  addPoint = TRUE,
  rmHt = FALSE,
  
  newCurveCol = c(
    "#1F4E79",
    "#F7F7F7",
    "#F28E2B"
  ),
  
  newHtCol = c(
    "#1F4E79",
    "#F7F7F7",
    "#F28E2B"
  ),
  
  rankCol = c(
    "#1F4E79",
    "#F7F7F7",
    "#F28E2B"
  ),
  
  addPval = TRUE,
  nesDigit = 2,
  pDigit = 2,
  
  # 直接传入基因向量
  addGene = junction_curve_genes,
  markTopgene = FALSE,
  rank.gene = NULL,
  
  geneSize = 3.1,
  geneCol = "#333333",
  force = 40,
  max.overlaps = Inf,
  
  rmSegment = TRUE,
  
  rmPrefix = TRUE,
  termWidth = 42,
  legend.position = "none"
)

fig_cell_junction_curve

proliferation_result <- gsea_go@result[
  gsea_go@result$ID ==
    "GOBP_POSITIVE_REGULATION_OF_CELL_POPULATION_PROLIFERATION",
  ,
  drop = FALSE
]

proliferation_core <- strsplit(
  proliferation_result$core_enrichment,
  "/"
)[[1]]

proliferation_core

proliferation_curve_genes <- c(
  "CCND2",
  "MYC",
  "E2F3",
  "FGFR1",
  "FGFR2",
  "ERBB4",
  "IGF1R",
  "HES1"
)

proliferation_curve_genes <- Reduce(
  intersect,
  list(
    proliferation_curve_genes,
    proliferation_core,
    names(gsea_go@geneList)
  )
)

proliferation_curve_genes

fig_proliferation_curve <- GseaVis::gseaNb(
  object = gsea_go,
  geneSetID =
    "GOBP_POSITIVE_REGULATION_OF_CELL_POPULATION_PROLIFERATION",
  
  subPlot = 2,
  lineSize = 1.1,
  
  newGsea = TRUE,
  addPoint = TRUE,
  rmHt = FALSE,
  
  newCurveCol = c(
    "#1F4E79",
    "#F7F7F7",
    "#F28E2B"
  ),
  
  newHtCol = c(
    "#1F4E79",
    "#F7F7F7",
    "#F28E2B"
  ),
  
  rankCol = c(
    "#1F4E79",
    "#F7F7F7",
    "#F28E2B"
  ),
  
  addPval = TRUE,
  nesDigit = 2,
  pDigit = 2,
  
  pvalX = 0.97,
  pvalY = 0.92,
  pvalSize = 4,
  pCol = "#333333",
  pHjust = 1,
  
  addGene = proliferation_curve_genes,
  markTopgene = FALSE,
  rank.gene = NULL,
  
  geneSize = 3.1,
  geneCol = "#333333",
  force = 40,
  max.overlaps = Inf,
  
  rmSegment = TRUE,
  
  rmPrefix = TRUE,
  termWidth = 52,
  legend.position = "none"
)

fig_proliferation_curve




binary_result

disease_global_test

detail_contrast_result


overall_stage_p <- disease_global_test[
  2,
  "Pr(>Chisq)"
]

disease_vs_healthy_p <- binary_result$P_value

overall_stage_p

disease_vs_healthy_p

detail_contrast_result[
  ,
  intersect(
    c(
      "contrast",
      "odds.ratio",
      "SE",
      "df",
      "z.ratio",
      "p.value"
    ),
    colnames(detail_contrast_result)
  ),
  drop = FALSE
]

















































































































































