# Reproduce panels A-E of the original SF4 figure from the supplied Seurat object.
# Run this script with reproducible_code as the working directory.
# Validated versions: Seurat 5.5.1, SeuratObject 5.4.0, Matrix 1.7-3, edgeR 4.8.2,
# UCell 2.14.0, BiocParallel 1.44.0, statmod 1.5.2, and base R grid.
# The input is the existing annotated, integrated object; integration is upstream.

# 1. Load packages
library(Seurat)
library(SeuratObject)
library(Matrix)
library(edgeR)
library(UCell)
library(BiocParallel)
library(grid)

# 2. Input and output paths
input_file <- 'input/scRNA_rpca_es_clean.rds'
output_dir <- 'results'
stopifnot(file.exists(input_file))
dir.create(output_dir, showWarnings = FALSE)

# 3. Read the declared input
obj <- readRDS(input_file)
md <- obj[[]]
stopifnot(all(c('dataset', 'identity_refined', 'Patient.ID') %in% names(md)))
stopifnot(all(c('counts', 'data') %in% Layers(obj[['RNA']])),
          'data' %in% Layers(obj[['SCT']]))
counts <- LayerData(obj[['RNA']], layer = 'counts')
rna_data <- LayerData(obj[['RNA']], layer = 'data')
stopifnot(setequal(colnames(counts), rownames(md)),
          setequal(colnames(rna_data), rownames(md)))
counts <- counts[, rownames(md), drop = FALSE]
rna_data <- rna_data[rownames(counts), rownames(md), drop = FALSE]
stopifnot(identical(colnames(counts), rownames(md)),
          identical(colnames(rna_data), rownames(md)),
          all(counts@x >= 0), all(counts@x == round(counts@x)))

# 4. Groups, gene sets, and parameters
# All input cells are retained, including both original culture annotations.
groups <- c('Hep', 'Chol', 'Vivo', 'Vitro')
group_labels <- c(Hep = 'Hepatocytes', Chol = 'Cholangiocytes',
                  Vivo = 'In-vivo dual-lineage', Vitro = 'In-vitro BPC')
md$group <- ifelse(md$dataset == 'BPCGM', 'Vitro',
  unname(c(Hepatocyte = 'Hep', Cholangiocyte = 'Chol',
           Biphenotypic = 'Vivo')[as.character(md$identity_refined)]))
md$donor <- as.character(md$Patient.ID)
md$cell <- rownames(md)
stopifnot(!anyNA(md$group), setequal(unique(md$group), groups),
          setequal(unique(as.character(md$dataset)), c('Tissue', 'BPCGM')))
umap_reduction <- 'umap.rpca.multisample'
umap_draw_seed <- 20261009L
score_draw_seed <- 20261011L
ucell_max_rank <- 1500L
cp_scale <- 10000
fc_pseudocount <- 0.1
group_colors <- c(Hep = '#1F4E79', Chol = '#F28E2B',
                  Vivo = '#7651A1', Vitro = '#159D91')
plot_font <- 'Helvetica'
# Helvetica is portable; the original layout used Arial at the same 8 pt size.

# Fixed custom display genes from the original analysis, not newly selected.
cd_genes <- c("CFTR", "SCTR", "AQP1", "SLC4A2", "KCNJ16",
              "ALB", "HNF4A", "ASGR1", "CPS1", "CYP3A4",
              "FHL2", "SCD", "RND3", "CITED2", "TGFBI", "GDF15", "SOX4",
              "CD24", "TACSTD2", "CD44", "HMGA2", "BMI1", "MYC")
cd_modules <- rep(c("Mature cholangiocyte", "Hepatocyte",
                    "Shared upregulated", "Stemness-associated"), c(5, 5, 7, 6))
cd_panels <- rep(c("C", "D"), c(10, 13))
pathway_names <- c("IL6-JAK-STAT3", "YAP-TAZ-TEAD", "PI3K-AKT-mTOR")
pathway_genes <- list(
  c("IL6ST", "OSMR", "TYK2", "PTPN11", "SOCS3"),
  c("TEAD4", "CCN1", "CCN2", "ANKRD1", "AMOTL2", "AXL"),
  c("PDPK1", "AKT1", "AKT1S1", "EIF4EBP1", "EIF4E")
)
names(pathway_genes) <- pathway_names

# Panel E candidate sources were MSigDB HALLMARK_IL6_JAK_STAT3_SIGNALING,
# CORDENONSI_YAP_CONSERVED_SIGNATURE, HALLMARK_PI3K_AKT_MTOR_SIGNALING,
# and curated core genes. The original database release was not recorded.
# The final manual gene sets above are complete and require no database download.

# 5. Process RNA and SCT data
genes <- rownames(counts)
donors <- sort(unique(md$donor[md$group != "Vitro"]))
totals <- Matrix::colSums(counts)
sample_meta <- unique(md[, c("group", "donor")])
sample_meta <- sample_meta[order(match(sample_meta$group, groups), sample_meta$donor), ]
rownames(sample_meta) <- NULL
sample_meta$sample <- paste(sample_meta$group, sample_meta$donor, sep = "__")

# Pool cell-level CP10k means and retain the original stored RNA log means.
pooled_linear <- pooled_log <- pooled_pct <- matrix(NA_real_, length(genes), 4,
  dimnames = list(genes, groups))
for (g in groups) {
  ii <- which(md$group == g)
  x <- counts[, ii, drop = FALSE]
  pooled_linear[, g] <- Matrix::rowMeans(x %*% Diagonal(x = cp_scale / totals[ii]))
  pooled_log[, g] <- Matrix::rowMeans(rna_data[, ii, drop = FALSE])
  pooled_pct[, g] <- Matrix::rowMeans(x > 0)
}

sample_linear <- sample_log <- sample_pct <- sample_sum <- matrix(NA_real_,
  length(genes), nrow(sample_meta), dimnames = list(genes, sample_meta$sample))
sample_meta$n_cells <- integer(nrow(sample_meta))
for (i in seq_len(nrow(sample_meta))) {
  ii <- which(md$group == sample_meta$group[i] & md$donor == sample_meta$donor[i])
  x <- counts[, ii, drop = FALSE]
  sample_meta$n_cells[i] <- length(ii)
  sample_linear[, i] <- Matrix::rowMeans(x %*% Diagonal(x = cp_scale / totals[ii]))
  sample_log[, i] <- Matrix::rowMeans(rna_data[, ii, drop = FALSE])
  sample_pct[, i] <- Matrix::rowMeans(x > 0)
  sample_sum[, i] <- Matrix::rowSums(x)
}
equal_linear <- equal_log <- equal_pct <- matrix(NA_real_, length(genes), 4,
  dimnames = list(genes, groups))
for (g in groups) {
  equal_linear[, g] <- rowMeans(sample_linear[, sample_meta$group == g, drop = FALSE])
  equal_log[, g] <- rowMeans(sample_log[, sample_meta$group == g, drop = FALSE])
  equal_pct[, g] <- rowMeans(sample_pct[, sample_meta$group == g, drop = FALSE])
}

cd_meta <- md
cd_keep <- cd_meta$dataset == "Tissue" | cd_meta$dataset == "BPCGM"
cd_meta <- cd_meta[cd_keep, , drop = FALSE]
cd_counts <- counts
cd_counts <- cd_counts[, rownames(cd_meta), drop = FALSE]
stopifnot(identical(colnames(cd_counts), rownames(cd_meta)))

cd_group_map <- c(Hepatocyte = "Hep", Biphenotypic = "Vivo",
                  BPCGM_Bipotent = "Vitro", Cholangiocyte = "Chol")
cd_meta$group <- unname(cd_group_map[as.character(cd_meta$identity_refined)])
cd_meta$group[cd_meta$dataset == "BPCGM"] <- "Vitro"
cd_groups <- c("Hep", "Vivo", "Vitro", "Chol")
stopifnot(!anyNA(cd_meta$group), setequal(unique(cd_meta$group), cd_groups))

stopifnot(all(cd_genes %in% rownames(cd_counts)))
cd_totals <- Matrix::colSums(cd_counts)
cd_features <- rownames(cd_counts)
cd_donors <- sort(unique(as.character(cd_meta$donor[cd_meta$group != "Vitro"])))

# The same summary is used for four groups and fifteen donor-by-group strata.
cd_summarize <- function(index) {
  x <- cd_counts[, index, drop = FALSE] %*%
    Diagonal(x = cp_scale / cd_totals[index])
  list(mean = Matrix::rowMeans(x), pct = 100 * Matrix::rowMeans(x > 0))
}

cd_mean <- cd_pct <- matrix(NA_real_, nrow(cd_counts), 4,
                           dimnames = list(cd_features, cd_groups))
for (group in cd_groups) {
  cd_summary <- cd_summarize(which(cd_meta$group == group))
  cd_mean[, group] <- cd_summary$mean
  cd_pct[, group] <- cd_summary$pct
}
cd_donor_mean <- vector("list", length(cd_donors))
names(cd_donor_mean) <- cd_donors
for (donor in cd_donors) {
  cd_donor_matrix <- matrix(NA_real_, nrow(cd_counts), 3,
                           dimnames = list(cd_features, c("Hep", "Vivo", "Chol")))
  for (group in c("Hep", "Vivo", "Chol")) {
    cd_summary <- cd_summarize(which(cd_meta$donor == donor & cd_meta$group == group))
    cd_donor_matrix[, group] <- cd_summary$mean
  }
  cd_donor_mean[[donor]] <- cd_donor_matrix
}

pathway_groups <- c("Hepatocytes", "Cholangiocytes",
                    "In-vivo dual-lineage", "In-vitro BPC")
pathway_group <- ifelse(md$dataset == "BPCGM", pathway_groups[4],
  unname(c(Hepatocyte = pathway_groups[1], Cholangiocyte = pathway_groups[2],
           Biphenotypic = pathway_groups[3])[as.character(md$identity_refined)]))
stopifnot(!anyNA(pathway_group), setequal(unique(pathway_group), pathway_groups))
pathway_group <- factor(pathway_group, levels = pathway_groups)

# Stored SCT data is log1p(corrected counts); no model refitting or recorrection.
sct_counts <- LayerData(obj, assay = "SCT", layer = "counts")
sct_data <- LayerData(obj, assay = "SCT", layer = "data")
stopifnot(identical(colnames(sct_counts), rownames(md)),
          identical(colnames(sct_data), rownames(md)))
pathway_gene_info <- data.frame(
  pathway = rep(pathway_names, lengths(pathway_genes)),
  gene = unlist(pathway_genes, use.names = FALSE),
  stringsAsFactors = FALSE
)
pathway_gene_info$feature <- pathway_gene_info$gene
# CCN1 and CCN2 are actual matrix features; CYR61/CTGF are display labels only.
stopifnot(all(pathway_gene_info$feature %in% rownames(sct_counts)),
          all(pathway_gene_info$feature %in% rownames(sct_data)))
sct_counts <- sct_counts[pathway_gene_info$feature, , drop = FALSE]
sct_data <- sct_data[pathway_gene_info$feature, , drop = FALSE]


# 6. Statistical analysis and original gene selection
# Paired tissue pseudobulk model. The single culture sample is not tested.
model_meta <- sample_meta[sample_meta$group != "Vitro", ]
model_meta$donor <- factor(model_meta$donor, levels = donors)
model_meta$group <- factor(model_meta$group, levels = c("Chol", "Vivo", "Hep"))
design <- model.matrix(~ donor + group, model_meta)
y <- edgeR::DGEList(sample_sum[, model_meta$sample, drop = FALSE])
keep <- edgeR::filterByExpr(y, design = design)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- edgeR::calcNormFactors(y, method = "TMM")
y <- edgeR::estimateDisp(y, design, robust = TRUE)
fit <- edgeR::glmQLFit(y, design, robust = TRUE)

contrast_vectors <- matrix(0, ncol(design), 3,
  dimnames = list(colnames(design), c("Hep_vs_Chol", "Hep_vs_Vivo", "Vivo_vs_Chol")))
contrast_vectors["groupHep", c("Hep_vs_Chol", "Hep_vs_Vivo")] <- 1
contrast_vectors["groupVivo", "Hep_vs_Vivo"] <- -1
contrast_vectors["groupVivo", "Vivo_vs_Chol"] <- 1
de <- list()
for (contrast_name in colnames(contrast_vectors)) {
  test <- edgeR::glmQLFTest(fit, contrast = contrast_vectors[, contrast_name])
  de[[contrast_name]] <- edgeR::topTags(test, n = Inf, sort.by = "none",
    adjust.method = "BH")$table
}

screen <- data.frame(gene = genes)
for (contrast_name in names(de)) {
  for (statistic in c("logFC", "PValue", "FDR")) {
    screen[[paste0(contrast_name, "_", statistic)]] <-
      de[[contrast_name]][[statistic]][match(genes, rownames(de[[contrast_name]]))]
  }
}

# Reproduce the original candidate ordering before taking 30 genes per set.
# No external pathway database was used for these data-derived signatures.
candidate_sets <- list()
selection_counts <- data.frame()
for (direction in c("Hep_high", "Chol_high")) {
  high <- if (direction == "Hep_high") "Hep" else "Chol"
  low <- if (high == "Hep") "Chol" else "Hep"
  sign <- if (high == "Hep") 1 else -1
  candidate <- screen
  candidate$order_pooled <- pooled_linear[, high] > pooled_linear[, "Vivo"] &
    pooled_linear[, high] > pooled_linear[, "Vitro"] &
    pooled_linear[, "Vivo"] > pooled_linear[, low] &
    pooled_linear[, "Vitro"] > pooled_linear[, low]
  candidate$order_equal_donor <- equal_linear[, high] > equal_linear[, "Vivo"] &
    equal_linear[, high] > equal_linear[, "Vitro"] &
    equal_linear[, "Vivo"] > equal_linear[, low] &
    equal_linear[, "Vitro"] > equal_linear[, low]
  candidate$order_mean_log <- pooled_log[, high] > pooled_log[, "Vivo"] &
    pooled_log[, high] > pooled_log[, "Vitro"] & pooled_log[, "Vivo"] > pooled_log[, low] &
    pooled_log[, "Vitro"] > pooled_log[, low] & equal_log[, high] > equal_log[, "Vivo"] &
    equal_log[, high] > equal_log[, "Vitro"] & equal_log[, "Vivo"] > equal_log[, low] &
    equal_log[, "Vitro"] > equal_log[, low]
  pooled_fc <- cbind(
    log2((pooled_linear[, high] + fc_pseudocount) / (pooled_linear[, "Vivo"] + fc_pseudocount)),
    log2((pooled_linear[, high] + fc_pseudocount) / (pooled_linear[, "Vitro"] + fc_pseudocount)),
    log2((pooled_linear[, "Vivo"] + fc_pseudocount) / (pooled_linear[, low] + fc_pseudocount)),
    log2((pooled_linear[, "Vitro"] + fc_pseudocount) / (pooled_linear[, low] + fc_pseudocount)))
  equal_fc <- cbind(
    log2((equal_linear[, high] + fc_pseudocount) / (equal_linear[, "Vivo"] + fc_pseudocount)),
    log2((equal_linear[, high] + fc_pseudocount) / (equal_linear[, "Vitro"] + fc_pseudocount)),
    log2((equal_linear[, "Vivo"] + fc_pseudocount) / (equal_linear[, low] + fc_pseudocount)),
    log2((equal_linear[, "Vitro"] + fc_pseudocount) / (equal_linear[, low] + fc_pseudocount)))
  candidate$min_four_log2FC <- pmin(apply(pooled_fc, 1, min), apply(equal_fc, 1, min))
  candidate$detection_pass <- pooled_pct[, high] >= .1 & equal_pct[, high] >= .1 &
    pooled_pct[, "Vivo"] >= .05 & equal_pct[, "Vivo"] >= .05 & pooled_pct[, "Vitro"] >= .05
  candidate$endpoint_DE_pass <- !is.na(candidate$Hep_vs_Chol_FDR) &
    candidate$Hep_vs_Chol_FDR < .05 & sign * candidate$Hep_vs_Chol_logFC >= .5
  candidate$tissue_all_three_DE_pass <- candidate$endpoint_DE_pass &
    !is.na(candidate$Hep_vs_Vivo_FDR) & candidate$Hep_vs_Vivo_FDR < .05 &
    sign * candidate$Hep_vs_Vivo_logFC > 0 & !is.na(candidate$Vivo_vs_Chol_FDR) &
    candidate$Vivo_vs_Chol_FDR < .05 & sign * candidate$Vivo_vs_Chol_logFC > 0
  tissue_order <- culture_between <- matrix(FALSE, length(genes), length(donors))
  for (j in seq_along(donors)) {
    donor <- donors[j]
    high_value <- sample_linear[, paste(high, donor, sep = "__")]
    vivo_value <- sample_linear[, paste("Vivo", donor, sep = "__")]
    low_value <- sample_linear[, paste(low, donor, sep = "__")]
    tissue_order[, j] <- high_value > vivo_value & vivo_value > low_value
    culture_between[, j] <- high_value > pooled_linear[, "Vitro"] &
      pooled_linear[, "Vitro"] > low_value
  }
  candidate$tissue_order_donors <- rowSums(tissue_order)
  candidate$BPC_between_donor_endpoints <- rowSums(culture_between)
  candidate$main_candidate <- candidate$order_pooled & candidate$order_equal_donor &
    candidate$detection_pass & candidate$endpoint_DE_pass
  candidate$stricter_subset <- candidate$main_candidate & candidate$min_four_log2FC >= .25 &
    candidate$tissue_all_three_DE_pass & candidate$tissue_order_donors >= 4 &
    candidate$BPC_between_donor_endpoints >= 4 & candidate$order_mean_log
  candidate <- candidate[order(-candidate$stricter_subset, -candidate$main_candidate,
    -candidate$min_four_log2FC, candidate$gene), ]
  candidate_sets[[direction]] <- candidate[candidate$main_candidate, ]
  selection_counts <- rbind(selection_counts, data.frame(direction = direction,
    all_genes = nrow(candidate), main_candidates = sum(candidate$main_candidate),
    stricter_subset = sum(candidate$stricter_subset)))
}
signatures <- list(Hepatic = head(candidate_sets$Hep_high$gene, 30),
  Biliary = head(candidate_sets$Chol_high$gene, 30))
stopifnot(all(lengths(signatures) == 30),
  all(unlist(signatures) %in% rownames(counts)))

# UCell ranks all assayed RNA genes within each cell.
score_batches <- split(seq_len(ncol(counts)), ceiling(seq_len(ncol(counts)) / 2000))
scores <- list()
for (i in seq_along(score_batches)) {
  ii <- score_batches[[i]]
  scores[[i]] <- UCell::ScoreSignatures_UCell(matrix = counts[, ii, drop = FALSE],
    features = signatures, maxRank = ucell_max_rank, chunk.size = 250, ncores = 1,
    BPPARAM = BiocParallel::SerialParam(), ties.method = "average",
    missing_genes = "skip", force.gc = TRUE, name = "")
}
scores <- as.data.frame(do.call(rbind, scores))
scores <- scores[md$cell, c("Hepatic", "Biliary"), drop = FALSE]
# Descriptive screening: no fitted statistical model, P values or multiplicity test.
# A fixed pseudocount of 0.1 applies only to the four expression ratios.
cd_balanced_mean <- cd_mean
cd_balanced_mean[, c("Hep", "Vivo", "Chol")] <-
  Reduce(`+`, cd_donor_mean) / length(cd_donors)
cd_effects <- cd_balanced_effects <- matrix(NA_real_, nrow(cd_counts), 4,
  dimnames = list(cd_features, c("Vivo_vs_Hep", "Vivo_vs_Chol", "Vitro_vs_Hep", "Vitro_vs_Chol")))
cd_effects[, "Vivo_vs_Hep"] <- log2((cd_mean[, "Vivo"] + fc_pseudocount) / (cd_mean[, "Hep"] + fc_pseudocount))
cd_effects[, "Vivo_vs_Chol"] <- log2((cd_mean[, "Vivo"] + fc_pseudocount) / (cd_mean[, "Chol"] + fc_pseudocount))
cd_effects[, "Vitro_vs_Hep"] <- log2((cd_mean[, "Vitro"] + fc_pseudocount) / (cd_mean[, "Hep"] + fc_pseudocount))
cd_effects[, "Vitro_vs_Chol"] <- log2((cd_mean[, "Vitro"] + fc_pseudocount) / (cd_mean[, "Chol"] + fc_pseudocount))
cd_balanced_effects[, "Vivo_vs_Hep"] <- log2((cd_balanced_mean[, "Vivo"] + fc_pseudocount) / (cd_balanced_mean[, "Hep"] + fc_pseudocount))
cd_balanced_effects[, "Vivo_vs_Chol"] <- log2((cd_balanced_mean[, "Vivo"] + fc_pseudocount) / (cd_balanced_mean[, "Chol"] + fc_pseudocount))
cd_balanced_effects[, "Vitro_vs_Hep"] <- log2((cd_balanced_mean[, "Vitro"] + fc_pseudocount) / (cd_balanced_mean[, "Hep"] + fc_pseudocount))
cd_balanced_effects[, "Vitro_vs_Chol"] <- log2((cd_balanced_mean[, "Vitro"] + fc_pseudocount) / (cd_balanced_mean[, "Chol"] + fc_pseudocount))

cd_vivo_consistency <- cd_vitro_consistency <- integer(nrow(cd_counts))
for (donor in cd_donors) {
  cd_donor_matrix <- cd_donor_mean[[donor]]
  cd_vivo_consistency <- cd_vivo_consistency +
    (cd_donor_matrix[, "Vivo"] > cd_donor_matrix[, "Hep"] &
       cd_donor_matrix[, "Vivo"] > cd_donor_matrix[, "Chol"])
  cd_vitro_consistency <- cd_vitro_consistency +
    (cd_mean[, "Vitro"] > cd_donor_matrix[, "Hep"] &
       cd_mean[, "Vitro"] > cd_donor_matrix[, "Chol"])
}
cd_screen <- data.frame(gene = cd_features, cd_mean, cd_pct, cd_effects,
  balanced_min_log2FC = apply(cd_balanced_effects, 1, min),
  min_log2FC = apply(cd_effects, 1, min),
  vivo_consistent_donors = cd_vivo_consistency,
  vitro_consistent_donors = cd_vitro_consistency, check.names = FALSE)
names(cd_screen)[2:9] <- c(paste0(cd_groups, "_mean"), paste0(cd_groups, "_pct"))
cd_screen$shared_direction <- cd_screen$min_log2FC > 0
cd_screen$shared_pass <- cd_screen$min_log2FC >= 0.25 &
  cd_screen$balanced_min_log2FC >= 0.25 &
  cd_pct[, "Vivo"] >= 10 & cd_pct[, "Vitro"] >= 10 &
  cd_vivo_consistency >= 4 & cd_vitro_consistency >= 4
cd_screen <- cd_screen[order(-cd_screen$shared_pass, -cd_screen$min_log2FC), ]

# These custom gene sets were fixed after the original screen; no database was used.
# SOX4 is retained as the original, explicitly flagged exception to the strict screen.
cd_gene_selection <- data.frame(gene = cd_genes, panel = cd_panels, module = cd_modules)
cd_gene_selection <- cbind(cd_gene_selection,
  cd_screen[match(cd_genes, cd_screen$gene), setdiff(names(cd_screen), "gene")])

# Mean includes zero-expression cells, as in the original analysis.
pathway_means <- matrix(NA_real_, nrow(pathway_gene_info), length(pathway_groups),
  dimnames = list(pathway_gene_info$gene, pathway_groups))
pathway_detection <- pathway_means
for (group in pathway_groups) {
  cells <- which(pathway_group == group)
  pathway_means[, group] <- Matrix::rowMeans(sct_counts[, cells, drop = FALSE])
  pathway_detection[, group] <- 100 * Matrix::rowMeans(sct_data[, cells, drop = FALSE] > 0)
}
pathway_log_means <- log1p(pathway_means)
pathway_highest_in_culture <- pathway_log_means[, "In-vitro BPC"] >
  apply(pathway_log_means[, c("Hepatocytes", "Cholangiocytes", "In-vivo dual-lineage"), drop = FALSE], 1, max) + 1e-12
pathway_detection_pass <- pathway_detection[, "In-vitro BPC"] >= 10
# Record the original eligibility conditions without changing the fixed set.
pathway_selection <- data.frame(gene = pathway_gene_info$gene,
  highest_in_culture = pathway_highest_in_culture, detection_pass = pathway_detection_pass)

# 7. Prepare plotting data
score_groups <- c("Hepatocytes", "Cholangiocytes", "In-vivo dual-lineage", "In-vitro BPC")
score_palette <- setNames(c("#1F4E79", "#F28E2B", "#7651A1", "#159D91"), score_groups)
score_data <- data.frame(cell = md$cell,
  group = factor(unname(setNames(score_groups, groups)[md$group]), levels = score_groups),
  Hepatic = scores$Hepatic, Biliary = scores$Biliary)
score_medians <- data.frame(group = score_groups, Hepatic = NA_real_, Biliary = NA_real_)
for (i in seq_along(score_groups)) {
  ii <- score_data$group == score_groups[i]
  score_medians$Hepatic[i] <- median(score_data$Hepatic[ii])
  score_medians$Biliary[i] <- median(score_data$Biliary[ii])
}
set.seed(score_draw_seed)
score_draw <- score_data[sample.int(nrow(score_data)), , drop = FALSE]

# The stored integration and UMAP are the analysis starting point for panel A.
umap <- Embeddings(obj, umap_reduction)[rownames(md), 1:2, drop = FALSE]
umap_identity <- rep("Bipotent cells", nrow(md))
tissue <- md$dataset == "Tissue"
umap_identity[tissue] <- unname(c(Hepatocyte = "Hepatocytes",
  Cholangiocyte = "Cholangiocytes", Biphenotypic = "Dual-lineage cells")
  [as.character(md$identity_refined[tissue])])
umap_data <- data.frame(cell = md$cell, dataset = md$dataset,
  figure_identity = umap_identity, UMAP_1 = umap[, 1], UMAP_2 = umap[, 2])
umap_tissue <- umap_data[tissue, , drop = FALSE]
umap_culture <- umap_data[!tissue, , drop = FALSE]
set.seed(umap_draw_seed)
umap_tissue_draw <- umap_tissue[sample(seq_len(nrow(umap_tissue))), , drop = FALSE]
umap_xlim <- range(umap_data$UMAP_1)
umap_ylim <- range(umap_data$UMAP_2)
umap_padding <- max(diff(umap_xlim), diff(umap_ylim)) * .035
umap_xlim <- umap_xlim + c(-umap_padding, umap_padding)
umap_ylim <- umap_ylim + c(-umap_padding, umap_padding)

# Recompute the plotting values from CP10k/log1p RNA, including zero cells.
cd_normalized <- cd_counts[cd_genes, , drop = FALSE] %*%
  Diagonal(x = cp_scale / cd_totals)
dimnames(cd_normalized) <- list(cd_genes, rownames(cd_meta))
cd_normalized@x <- log1p(cd_normalized@x)
cd_plot <- vector("list", length(cd_groups))
names(cd_plot) <- cd_groups
for (group in cd_groups) {
  cd_x <- cd_normalized[, cd_meta$group == group, drop = FALSE]
  cd_plot[[group]] <- data.frame(gene = cd_genes, group = group,
    mean_cp10k = Matrix::rowMeans(expm1(cd_x)),
    pct = 100 * Matrix::rowMeans(cd_x > 0),
    module = cd_modules, panel = cd_panels)
}
cd_plot <- do.call(rbind, cd_plot)
rownames(cd_plot) <- NULL
cd_plot$log1p_mean <- log1p(cd_plot$mean_cp10k)
cd_plot$row_z <- NA_real_
for (gene in cd_genes) {
  cd_index <- cd_plot$gene == gene
  cd_value <- cd_plot$log1p_mean[cd_index]
  cd_plot$row_z[cd_index] <- if (sd(cd_value) == 0) 0 else as.numeric(scale(cd_value))
}
pathway_z <- t(apply(pathway_log_means, 1, function(x) (x - mean(x)) / sd(x)))
pathway_plot <- data.frame(
  pathway = rep(pathway_gene_info$pathway, each = length(pathway_groups)),
  gene = rep(pathway_gene_info$gene, each = length(pathway_groups)),
  feature = rep(pathway_gene_info$feature, each = length(pathway_groups)),
  group = rep(pathway_groups, nrow(pathway_gene_info)),
  log1p_mean = as.vector(t(pathway_log_means)),
  row_z = as.vector(t(pathway_z)),
  pct_detected = as.vector(t(pathway_detection)),
  stringsAsFactors = FALSE
)

pathway_plot$group <- unname(setNames(groups, pathway_groups)[pathway_plot$group])

# 8. Draw the original panel layout
# Drawing helpers are reused across multiple panels.
draw_text <- function(label, x, y, just = 'left', rotation = 0,
                      bold = FALSE, italic = FALSE) {
  grid.text(label, x = unit(x, 'mm'), y = unit(y, 'mm'), just = just,
    rot = rotation, gp = gpar(fontfamily = plot_font, fontsize = 8,
      fontface = if (bold) 'bold' else if (italic) 'italic' else 'plain',
      col = '#161616', lineheight = 1.05))
}
draw_rect <- function(x, y, width, height, color) {
  grid.rect(x = unit(x, 'mm'), y = unit(y, 'mm'),
    width = unit(width, 'mm'), height = unit(height, 'mm'),
    gp = gpar(fill = color, col = NA))
}
draw_line <- function(x0, y0, x1, y1) {
  grid.segments(unit(x0, 'mm'), unit(y0, 'mm'), unit(x1, 'mm'), unit(y1, 'mm'),
    gp = gpar(col = 'black', lwd = .5, lineend = 'butt'))
}
draw_axes <- function(px, py, width, height, xlim, ylim, xticks, yticks, xlab, ylab) {
  draw_line(px, py, px + width, py)
  draw_line(px, py, px, py + height)
  for (value in xticks) {
    x <- px + (value - xlim[1]) / diff(xlim) * width
    draw_line(x, py, x, py - .8)
    draw_text(format(value, trim = TRUE), x, py - 2.8, just = 'centre')
  }
  for (value in yticks) {
    y <- py + (value - ylim[1]) / diff(ylim) * height
    draw_line(px - .8, y, px, y)
    draw_text(format(value, trim = TRUE), px - 1.5, y, just = 'right')
  }
  draw_text(xlab, px + width / 2, py - 7, just = 'centre')
  draw_text(ylab, px - 7.2, py + height / 2, just = 'centre', rotation = 90)
}
draw_circle <- function(x, y, percent) {
  grid.circle(x = unit(x, 'mm'), y = unit(y, 'mm'),
    r = unit(1.55 * sqrt(percent / 100), 'mm'),
    gp = gpar(col = '#424950', fill = NA, lwd = .35))
}
tile_ramp <- colorRamp(c('#2166AC', '#FFFFFF', '#B2182B'), space = 'Lab')
heat_ramp <- colorRamp(c('#4675A5', '#F5F3EF', '#BC514C'), space = 'Lab')
expression_color <- function(value, ramp) {
  color <- ramp(pmax(0, pmin(1, (value + 1.5) / 3)))
  rgb(color[, 1], color[, 2], color[, 3], maxColorValue = 255)
}
draw_colorbar <- function(x, y, height, ramp) {
  for (i in 1:160) {
    draw_rect(x, y - height / 2 + (i - .5) * height / 160,
      2, height / 160 + .01, expression_color(-1.5 + 3 * (i - .5) / 160, ramp))
  }
  for (value in c(-1.5, 0, 1.5)) {
    draw_text(as.character(value), x + 2.3, y + value / 1.5 * height / 2)
  }
}
panel_view <- function(x, y, width, height) {
  pushViewport(viewport(x = unit(x, 'mm'), y = unit(230 - y, 'mm'),
    width = unit(width, 'mm'), height = unit(height, 'mm'),
    just = c('left', 'top')))
}

pdf(file.path(output_dir, 'sf4.pdf'), width = 174 / 25.4, height = 230 / 25.4,
    family = plot_font, useDingbats = FALSE, title = 'Supplementary Figure 4')
grid.newpage()

# A: saved common UMAP, with gray tissue reference in the culture panel.
panel_view(0, 12, 102, 70)
umap_colors <- c('Hepatocytes' = '#1F4E79', 'Cholangiocytes' = '#F28E2B',
  'Dual-lineage cells' = '#7651A1', 'Bipotent cells' = '#159D91', 'Tissue cells' = '#C7CCD1')
plot_width <- 39
plot_height <- plot_width * diff(umap_ylim) / diff(umap_xlim)
for (i in 1:2) {
  px <- c(9, 60)[i]
  py <- 30.5
  pushViewport(viewport(x = unit(px, 'mm'), y = unit(py, 'mm'),
    width = unit(plot_width, 'mm'), height = unit(plot_height, 'mm'),
    just = c('left', 'bottom'), xscale = umap_xlim, yscale = umap_ylim, clip = 'on'))
  if (i == 1) {
    grid.points(unit(umap_tissue_draw$UMAP_1, 'native'),
      unit(umap_tissue_draw$UMAP_2, 'native'), pch = 16, size = unit(.32, 'mm'),
      gp = gpar(col = unname(umap_colors[umap_tissue_draw$figure_identity])))
  } else {
    grid.points(unit(umap_tissue$UMAP_1, 'native'), unit(umap_tissue$UMAP_2, 'native'),
      pch = 16, size = unit(.32, 'mm'), gp = gpar(col = umap_colors[['Tissue cells']]))
    grid.points(unit(umap_culture$UMAP_1, 'native'), unit(umap_culture$UMAP_2, 'native'),
      pch = 16, size = unit(.32, 'mm'), gp = gpar(col = umap_colors[['Bipotent cells']]))
  }
  popViewport()
  draw_axes(px, py, plot_width, plot_height, umap_xlim, umap_ylim,
    c(-10, -5, 0, 5), c(-5, 0, 5), 'UMAP 1', 'UMAP 2')
  draw_text(c('In vivo', 'In vitro')[i], px + plot_width / 2, 66, just = 'centre', bold = TRUE)
}
legend_x <- c(10, 10, 10, 61, 61)
legend_y <- c(17, 12.4, 7.8, 17, 12.4)
for (i in seq_along(umap_colors)) {
  grid.points(unit(legend_x[i], 'mm'), unit(legend_y[i], 'mm'), pch = 16,
    size = unit(1.8, 'mm'), gp = gpar(col = umap_colors[i]))
  draw_text(names(umap_colors)[i], legend_x[i] + 2.6, legend_y[i])
}
popViewport()

# B: unscaled UCell scores and coordinate-wise group medians.
panel_view(106, 12, 68, 70)
score_limits <- c(0, .7) + c(-.012, .012) * .7
pushViewport(viewport(x = unit(13, 'mm'), y = unit(11.5, 'mm'),
  width = unit(50, 'mm'), height = unit(50, 'mm'), just = c('left', 'bottom'),
  xscale = score_limits, yscale = score_limits, clip = 'on'))
grid.points(unit(score_draw$Hepatic, 'native'), unit(score_draw$Biliary, 'native'),
  pch = 16, size = unit(.32, 'mm'),
  gp = gpar(col = adjustcolor(unname(score_palette[as.character(score_draw$group)]), alpha.f = .35)))
grid.points(unit(score_medians$Hepatic, 'native'), unit(score_medians$Biliary, 'native'),
  pch = 23, size = unit(2, 'mm'), gp = gpar(fill = unname(score_palette[score_medians$group]),
  col = 'white', lwd = .7))
popViewport()
draw_axes(13, 11.5, 50, 50, score_limits, score_limits, seq(0, .7, .1), seq(0, .7, .1),
  'Hepatic score (UCell)', 'Biliary score (UCell)')
draw_text('Hepatic-biliary scores', 38, 66, just = 'centre', bold = TRUE)
popViewport()

# C and D: RNA means and observed detection percentages.
cd_group_labels <- c('Hepatocytes', 'In-vivo dual-lineage', 'In-vitro BPC', 'Cholangiocytes')
for (k in 1:2) {
  panel_view(4, c(86, 130)[k], 170, 40)
  draw_text(c('Mature epithelial programs', 'Shared features and stemness-associated state')[k],
    31, 38, bold = TRUE)
  panel_data <- cd_plot[cd_plot$panel == c('C', 'D')[k], ]
  panel_genes <- unique(panel_data$gene)
  cell_width <- 112 / length(panel_genes)
  for (module_name in unique(panel_data$module)) {
    positions <- which(panel_genes %in% panel_data$gene[panel_data$module == module_name])
    left <- 31 + (min(positions) - 1) * cell_width
    right <- 31 + max(positions) * cell_width
    draw_rect((left + right) / 2, 32.3, right - left - .5, 3.5, '#F0F3F6')
    draw_text(module_name, (left + right) / 2, 32.3, just = 'centre', bold = TRUE)
  }
  for (i in seq_along(panel_genes)) {
    gene <- panel_genes[i]
    x <- 31 + (i - .5) * cell_width
    for (j in 1:4) {
      value <- panel_data[panel_data$gene == gene & panel_data$group == c('Hep', 'Vivo', 'Vitro', 'Chol')[j], ]
      y <- 30 - (j - .5) * 4.5
      draw_rect(x, y, cell_width - .15, 4.35, expression_color(value$row_z, tile_ramp))
      if (value$pct > 0) draw_circle(x, y, value$pct)
    }
    draw_text(if (gene == 'SOX4') 'SOX4*' else gene, x, 10.5,
      italic = TRUE, just = c('right', 'centre'), rotation = 50)
  }
  for (j in 1:4) draw_text(cd_group_labels[j], 29, 30 - (j - .5) * 4.5, just = 'right')
  draw_text('Expression\n(z-score)', 149, 34, just = c('left', 'centre'))
  draw_colorbar(151, 23, 11, tile_ramp)
  draw_text('Detected (%)', 148, 13)
  for (i in 1:3) {
    x <- 150 + (i - 1) * 7
    draw_circle(x, 7.7, c(25, 50, 100)[i])
    draw_text(as.character(c(25, 50, 100)[i]), x, 3.8, just = 'centre')
  }
  popViewport()
}

# E: original selected SCT genes, fixed order, without clustering.
heat_group_labels <- c('Hep', 'Chol', 'In-vivo dual', 'In-vitro BPC')
for (k in 1:3) {
  panel_view(c(4, 58, 112)[k], 174, c(54, 54, 62)[k], 51)
  pathway <- pathway_names[k]
  draw_text(pathway, 20, 48, just = 'centre', bold = TRUE)
  panel_data <- pathway_plot[pathway_plot$pathway == pathway, ]
  panel_genes <- unique(panel_data$gene)
  row_height <- 23 / length(panel_genes)
  for (j in 1:4) {
    x <- 18.5 + (j - .5) * 6
    draw_rect(x, 43, 5.9, 1.1, group_colors[j])
    draw_text(heat_group_labels[j], x, 16.2, just = c('right', 'centre'), rotation = 50)
    for (i in seq_along(panel_genes)) {
      value <- panel_data[panel_data$gene == panel_genes[i] & panel_data$group == groups[j], ]
      draw_rect(x, 41 - (i - .5) * row_height, 6, row_height,
        expression_color(value$row_z, heat_ramp))
    }
  }
  for (i in seq_along(panel_genes)) {
    label <- panel_genes[i]
    if (label == 'CCN1') label <- 'CYR61'
    if (label == 'CCN2') label <- 'CTGF'
    draw_text(label, 16.9, 41 - (i - .5) * row_height, italic = TRUE, just = 'right')
  }
  if (k == 3) {
    draw_text('Row\nz-score', 47, 40, just = c('left', 'centre'))
    draw_colorbar(48, 28, 15, heat_ramp)
  }
  popViewport()
}

draw_text('Supplementary Figure 4. Progenitor-associated programmes and hepatobiliary',
  87, 227.6, just = 'centre', bold = TRUE)
draw_text('lineage relationships of cultured BPC.', 87, 223.9, just = 'centre', bold = TRUE)
panel_letters <- data.frame(label = c('A', 'B', 'C', 'D', 'E'),
  x = c(0, 106, 0, 0, 0), y = c(217.6, 217.6, 142.6, 98.6, 54.6))
for (i in seq_len(nrow(panel_letters))) {
  draw_text(panel_letters$label[i], panel_letters$x[i], panel_letters$y[i], bold = TRUE)
}
draw_text('* SOX4: positive pooled contrasts; strict shared-upregulation criteria not met.', 4, 2.6)
dev.off()

# 9. Report the recomputed counts; only the final figure is saved.
print(table(md$group))
print(data.frame(input_RNA_features = nrow(counts), edgeR_retained_features = sum(keep)))
print(selection_counts)
print(signatures)
print(score_medians)

print(c(shared_screened = nrow(cd_screen), shared_pass = sum(cd_screen$shared_pass)))
print(pathway_selection)
