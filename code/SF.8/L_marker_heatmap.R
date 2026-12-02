# Run this script from the extracted project root in a new R session.
# Install required packages separately; no font or Cairo dependency is required.
# Tested: R 4.5.1, DESeq2 1.50.2, edgeR 4.8.2, fgsea 1.36.2,
# ggplot2 4.0.3, ggrepel 0.9.8, BiocParallel 1.44.0.
library(DESeq2)
library(edgeR)
library(fgsea)
library(BiocParallel)
library(grid)

# Input and output paths
count_file <- "data/raw_counts.csv"
sample_file <- "data/samples.csv"
pathway_file <- "data/msigdb_pathways.rds"
registry_file <- "data/pathway_candidates.csv"
marker_file <- "data/marker_candidates.csv"
output_dir <- "results/L"

# Read the original raw-count subset and explicit sample metadata.
stopifnot(file.exists(count_file), file.exists(sample_file), file.exists(pathway_file),
          file.exists(registry_file), file.exists(marker_file))
raw <- read.csv(count_file, check.names = FALSE)
metadata <- read.csv(sample_file, check.names = FALSE)
pathways <- readRDS(pathway_file)
registry <- read.csv(registry_file, check.names = FALSE)
markers <- read.csv(marker_file, check.names = FALSE)

# Groups, sample order and analysis parameters
# Bulk RNA-seq gene-level raw counts; no Seurat assay, slot or layer.
# Display IDs are aliases, not verified donor pairs. No batch adjustment.
expected_samples <- c(
  "T063_BPCGM:read count", "T064_BPCGM:read count", "T065_BPCGM:read count",
  "hP_ALI_BCDIF", "hP_ALI_BPCGM", "PHH_GM",
  "hP_2D_BCDIF", "hP_2D_BPCGM"
)
stopifnot(all(c("sample", "group", "display") %in% names(metadata)),
          identical(metadata$sample, expected_samples),
          identical(metadata$group, c(rep("BPC", 3), rep("ALI", 3), rep("ORG", 2))),
          "gene_name" %in% names(raw))
metadata$group <- factor(metadata$group, levels = c("BPC", "ALI", "ORG"))
rownames(metadata) <- metadata$sample
group_colors <- c(BPC = "#D6A700", ALI = "#6F9DC6", ORG = "#6F9DC6")
set.seed(20261026)
options(mc.cores = 1)

# Frozen human MSigDB Hallmark, Reactome and KEGG definitions.
# The source file was labelled 2026.1; its internal release was not recorded.
# This RDS preserves the original 2,075 sets and their exact order/membership.
# Candidate priorities are the original display registry, not a new selection.
stopifnot(all(c("ID", "domain", "priority") %in% names(registry)),
          all(registry$ID %in% names(pathways)))
BiocParallel::register(BiocParallel::SerialParam())

# Original post-review candidate list and five-function display.
# Genes must pass both contrasts and belong to the selected ORG pathway.
stopifnot(all(c("gene", "domain", "priority") %in% names(markers)))
heatmap_domains <- c("Drug metabolism", "Bile acid synthesis", "Fatty acid oxidation",
                     "Lipoprotein assembly", "Retinol metabolism")

# Process counts: normalize gene symbols, sum duplicates, then filter.
matches <- vapply(metadata$sample, function(s) sum(names(raw) == s), integer(1))
stopifnot(all(matches == 1L))
numeric_columns <- vapply(raw[metadata$sample], is.numeric, logical(1))
print(data.frame(sample = metadata$sample, exact_matches = matches,
                 numeric = numeric_columns), row.names = FALSE)
stopifnot(all(numeric_columns))
gene <- toupper(trimws(raw$gene_name))
count_matrix <- as.matrix(raw[, metadata$sample, drop = FALSE])
storage.mode(count_matrix) <- "double"
stopifnot(all(is.finite(count_matrix)), all(count_matrix >= 0),
          all(abs(count_matrix - round(count_matrix)) < 1e-8),
          identical(colnames(count_matrix), metadata$sample))
valid <- !is.na(gene) & nzchar(gene)
duplicate_rows <- sum(duplicated(gene[valid]))
count_matrix <- rowsum(count_matrix[valid, , drop = FALSE],
                       gene[valid], reorder = FALSE)
count_matrix <- round(count_matrix)
storage.mode(count_matrix) <- "integer"
nonzero_counts <- count_matrix[rowSums(count_matrix) > 0, , drop = FALSE]
keep <- edgeR::filterByExpr(
  edgeR::DGEList(nonzero_counts, group = metadata$group),
  group = metadata$group
)
filtered_counts <- nonzero_counts[keep, , drop = FALSE]
filter_counts <- data.frame(
  stage = c("input", "valid_gene_rows", "duplicate_rows_aggregated",
            "nonzero_genes", "filterByExpr_genes"),
  n = c(nrow(raw), sum(valid), duplicate_rows, nrow(nonzero_counts),
        nrow(filtered_counts))
)
print(table(metadata$group))
print(filter_counts, row.names = FALSE)

# All eight samples enter the same DESeq2 model: design = ~ group.
# Defaults retain median-ratio size factors, dispersion fitting and Wald tests.
dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = filtered_counts, colData = metadata, design = ~ group
)
dds <- DESeq2::DESeq(dds, quiet = TRUE)

# VST is for expression display; DE uses raw counts with the same fitted model.
vst_expression <- SummarizedExperiment::assay(DESeq2::vst(dds, blind = TRUE))
normalized_counts <- DESeq2::counts(dds, normalized = TRUE)
ali_result <- DESeq2::results(
  dds, contrast = c("group", "ALI", "BPC"), alpha = 0.05
)
ali_de <- data.frame(gene = rownames(ali_result), as.data.frame(ali_result))

# Rank all genes with finite ORG-versus-BPC Wald statistics.
# Positive statistics and NES indicate higher expression in ORG.
org_result <- DESeq2::results(
  dds, contrast = c("group", "ORG", "BPC"), alpha = 0.05
)
org_de <- data.frame(gene = rownames(org_result), as.data.frame(org_result))
gene_ranks <- setNames(org_de$stat, org_de$gene)
gene_ranks <- sort(gene_ranks[is.finite(gene_ranks)], decreasing = TRUE)

# The full fixed Hallmark/Reactome/KEGG family determines BH FDR.
set.seed(20261026)
gsea_results <- as.data.frame(fgsea::fgseaMultilevel(
  pathways = pathways, stats = gene_ranks, minSize = 5, maxSize = 1000,
  eps = 0, nPermSimple = 10000, nproc = 1, gseaParam = 1
))
gsea_results$leadingEdge <- vapply(
  gsea_results$leadingEdge, paste, collapse = ";", FUN.VALUE = character(1)
)
gsea_results$FDR_full_family <- p.adjust(gsea_results$pval, method = "BH")

# Retain the original positive-only display rule, without changing the test family.
pathway_candidates <- merge(
  registry, gsea_results, by.x = "ID", by.y = "pathway",
  all.x = TRUE, sort = FALSE
)
pathway_candidates <- pathway_candidates[
  match(registry$ID, pathway_candidates$ID), , drop = FALSE
]
pathway_candidates$eligible <- with(
  pathway_candidates, !is.na(NES) & NES > 0 &
    !is.na(FDR_full_family) & FDR_full_family < 0.05
)
pathway_candidates$selected <- FALSE
for (domain in unique(registry$domain)) {
  index <- which(pathway_candidates$domain == domain & pathway_candidates$eligible)
  if (length(index) > 0) {
    first_priority <- index[which.min(pathway_candidates$priority[index])]
    pathway_candidates$selected[first_priority] <- TRUE
  }
}
selected_pathways <- pathway_candidates[
  pathway_candidates$selected, , drop = FALSE
]
print(selected_pathways[, c("ID", "NES", "FDR_full_family", "size")],
      row.names = FALSE)

# Apply the original presence, membership, BH and mean-direction rules.
marker_candidates <- markers
marker_candidates$present <- marker_candidates$gene %in% rownames(vst_expression)
marker_candidates$selected_pathway <- selected_pathways$ID[
  match(marker_candidates$domain, selected_pathways$domain)
]
marker_candidates$member_of_selected_pathway <- FALSE
for (i in seq_len(nrow(marker_candidates))) {
  id <- marker_candidates$selected_pathway[i]
  if (!is.na(id)) {
    marker_candidates$member_of_selected_pathway[i] <-
      marker_candidates$gene[i] %in% pathways[[id]]
  }
}
de_results <- list(ALI = ali_de, ORG = org_de)
for (group in c("ALI", "ORG")) {
  result <- de_results[[group]]
  index <- match(marker_candidates$gene, result$gene)
  marker_candidates[[paste0(group, "_log2FC")]] <- result$log2FoldChange[index]
  marker_candidates[[paste0(group, "_padj")]] <- result$padj[index]
  count_difference <- rowMeans(normalized_counts[, metadata$group == group, drop = FALSE]) -
    rowMeans(normalized_counts[, metadata$group == "BPC", drop = FALSE])
  vst_difference <- rowMeans(vst_expression[, metadata$group == group, drop = FALSE]) -
    rowMeans(vst_expression[, metadata$group == "BPC", drop = FALSE])
  marker_candidates[[paste0(group, "_mean_normalized_count_difference")]] <-
    count_difference[marker_candidates$gene]
  marker_candidates[[paste0(group, "_mean_VST_difference")]] <-
    vst_difference[marker_candidates$gene]
}
marker_candidates$eligible <- with(
  marker_candidates,
  present & member_of_selected_pathway &
    !is.na(ALI_padj) & ALI_padj < 0.05 & ALI_log2FC > 0 &
    !is.na(ORG_padj) & ORG_padj < 0.05 & ORG_log2FC > 0 &
    ALI_mean_normalized_count_difference > 0 & ORG_mean_normalized_count_difference > 0 &
    ALI_mean_VST_difference > 0 & ORG_mean_VST_difference > 0
)
marker_candidates$eligible[is.na(marker_candidates$eligible)] <- FALSE
marker_candidates$displayed <- FALSE
displayed_genes <- character()
for (domain in heatmap_domains) {
  index <- which(marker_candidates$domain == domain & marker_candidates$eligible &
                   !marker_candidates$gene %in% displayed_genes)
  index <- head(index, min(4, 20 - length(displayed_genes)))
  marker_candidates$displayed[index] <- TRUE
  displayed_genes <- c(displayed_genes, marker_candidates$gene[index])
}

# Plotting data: per-gene Z-scores of VST expression across all eight samples.
selected_markers <- marker_candidates[marker_candidates$displayed, , drop = FALSE]
stopifnot(all(selected_markers$gene %in% rownames(vst_expression)))
heatmap_vst <- vst_expression[selected_markers$gene, metadata$sample, drop = FALSE]
heatmap_z <- t(scale(t(heatmap_vst)))
stopifnot(identical(colnames(heatmap_z), metadata$sample))
print(selected_markers[, c("domain", "gene", "ALI_log2FC", "ALI_padj",
                           "ORG_log2FC", "ORG_padj")], row.names = FALSE)

# Original vector heatmap geometry; only colors are clipped to [-2, 2].
page_width <- 79.19
page_height <- 106.5
heatmap_x <- 24
heatmap_y <- 10
column_width <- 4.4
heatmap_height <- 62
row_height <- heatmap_height / nrow(heatmap_z)
module_colors <- c(
  "Drug metabolism" = "#3F5F91", "Bile acid synthesis" = "#4F8F76",
  "Fatty acid oxidation" = "#C58A3A", "Lipoprotein assembly" = "#7F8FB3",
  "Retinol metabolism" = "#8C6A94"
)
module_labels <- c(
  "Drug metabolism" = "Drug\nmetabolism",
  "Bile acid synthesis" = "Bile acid\nsynthesis",
  "Fatty acid oxidation" = "Fatty acid\nmetabolism",
  "Lipoprotein assembly" = "Lipoprotein\nassembly",
  "Retinol metabolism" = "Retinol\nmetabolism"
)
# These drawing operations are repeated for cells, labels and legend bins.
draw_rect <- function(x, y, width, height, fill, color = NA, line_width = 0.3) {
  grid.rect(
    x = unit(x + width / 2, "mm"), y = unit(page_height - y - height / 2, "mm"),
    width = unit(width, "mm"), height = unit(height, "mm"),
    gp = gpar(fill = fill, col = color, lwd = line_width)
  )
}
draw_text <- function(label, x, y, just = "left", rotation = 0, color = "black") {
  grid.text(
    label, x = unit(x, "mm"), y = unit(page_height - y, "mm"),
    just = just, rot = rotation,
    gp = gpar(fontfamily = "Helvetica", fontsize = 8, col = color)
  )
}
color_ramp <- grDevices::colorRamp(c("#668BB3", "#FFFFFF", "#C95F5F"))
expression_color <- function(z) {
  channels <- color_ramp((pmax(-2, pmin(2, z)) + 2) / 4)
  grDevices::rgb(channels[, 1], channels[, 2], channels[, 3], maxColorValue = 255)
}

# Portable 8-pt Helvetica; no system font registration or Cairo is needed.
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
grDevices::pdf(
  file.path(output_dir, "L_shared_hepatocyte_markers.pdf"),
  width = page_width / 25.4, height = page_height / 25.4,
  family = "Helvetica", useDingbats = FALSE
)
grid.newpage()
for (j in seq_len(nrow(metadata))) {
  draw_rect(heatmap_x + (j - 1) * column_width, 6, column_width, 2.5,
            group_colors[as.character(metadata$group[j])])
  for (i in seq_len(nrow(heatmap_z))) {
    draw_rect(heatmap_x + (j - 1) * column_width,
              heatmap_y + (i - 1) * row_height, column_width, row_height,
              expression_color(heatmap_z[i, j]), color = "white", line_width = 0.15)
  }
  draw_text(metadata$display[j], heatmap_x + (j - 0.5) * column_width,
            heatmap_y + heatmap_height + 2, just = "right", rotation = 65)
}
for (i in seq_along(levels(metadata$group))) {
  draw_text(levels(metadata$group)[i],
            heatmap_x + column_width * c(1.5, 4.5, 7)[i], 2.6, just = "centre")
}
draw_rect(heatmap_x + column_width * 3 - 0.3, 5.8, 0.6, 66.2, "white")
draw_rect(heatmap_x + column_width * 6 - 0.3, 5.8, 0.6, 66.2, "white")
for (domain in unique(selected_markers$domain)) {
  rows <- which(selected_markers$domain == domain)
  y <- heatmap_y + (min(rows) - 1) * row_height
  draw_rect(0.6, y, 21.5, length(rows) * row_height, module_colors[domain])
  draw_text(module_labels[domain], 11.35, y + length(rows) * row_height / 2,
            just = "centre", color = "white")
  if (min(rows) > 1) draw_rect(0.6, y - 0.23, 58.6, 0.46, "white")
}
for (i in seq_len(nrow(heatmap_z))) {
  draw_text(selected_markers$gene[i], 60.7,
            heatmap_y + (i - 0.5) * row_height)
}
draw_text("Row Z", 63, 99.5)
for (k in 0:39) {
  draw_rect(24 + 32 * k / 40, 98, 32 / 40 + 0.01, 2.2,
            expression_color(-2 + 4 * (k + 0.5) / 40))
}
draw_text("-2", 24, 103.4, just = "centre")
draw_text("0", 40, 103.4, just = "centre")
draw_text("2", 56, 103.4, just = "centre")
grDevices::dev.off()

# Save the displayed genes and the exact numerical heatmap matrix.
write.csv(selected_markers, file.path(output_dir, "displayed_markers.csv"),
          row.names = FALSE)
write.csv(data.frame(gene = selected_markers$gene, domain = selected_markers$domain,
                     heatmap_z, check.names = FALSE),
          file.path(output_dir, "heatmap_row_z.csv"), row.names = FALSE)

