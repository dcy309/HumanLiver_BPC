#!/usr/bin/env Rscript

# Required packages: edgeR, limma, ComplexHeatmap, circlize, grid.
suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

options(stringsAsFactors = FALSE, scipen = 999)

# Paths are relative to the delivery directory.
input_file <- file.path("input", "figure_input.rds")
output_dir <- "results"
output_pdf <- file.path(output_dir, "Three_group_five_heatmaps.pdf")

if (!file.exists(input_file)) stop("Missing input file: ", input_file)
dir.create(output_dir, showWarnings = FALSE)

# The original analysis is deterministic and did not use a random seed.
# This is bulk RNA-seq; assay, slot and layer are not applicable.
# The displayed modules are custom curated panels; no pathway database is used.

input <- readRDS(input_file)
required_objects <- c("expected_count", "gene_length", "sample_metadata")
if (!all(required_objects %in% names(input))) {
  stop("Input RDS is missing: ", paste(setdiff(required_objects, names(input)), collapse = ", "))
}

expected_count <- as.matrix(input$expected_count)
gene_length <- input$gene_length
sample_metadata <- as.data.frame(input$sample_metadata, check.names = FALSE)

required_metadata <- c("sample", "group", "sample_id", "group_label")
if (!all(required_metadata %in% names(sample_metadata))) {
  stop("Sample metadata is missing: ",
       paste(setdiff(required_metadata, names(sample_metadata)), collapse = ", "))
}
if (!identical(colnames(expected_count), sample_metadata$sample)) {
  stop("Count-matrix columns do not match the sample metadata order")
}
if (any(!is.finite(expected_count)) || any(expected_count < 0)) {
  stop("Expected counts must be finite and non-negative")
}
integer_count_input <- all(abs(expected_count - round(expected_count)) < 1e-8)
if (!integer_count_input) {
  warning(paste(
    "The original matrix contains fractional expected counts rather than strict integer raw counts.",
    "Values are preserved without rounding to reproduce the original analysis."
  ))
}
if (is.null(names(gene_length)) || !identical(rownames(expected_count), names(gene_length))) {
  stop("Gene lengths must be named and ordered like the count-matrix rows")
}
if (any(!is.finite(gene_length)) || any(gene_length <= 0)) {
  stop("Gene lengths must be finite and positive")
}

group_order <- c(
  "CholOrg", "HepOrg_EM2", "Primary_hepatocytes",
  "Hepatobiliary_bipotent_cells"
)
sample_metadata$group <- factor(sample_metadata$group, levels = group_order)
group_sizes <- table(sample_metadata$group)
if (anyNA(sample_metadata$group) ||
    !identical(names(group_sizes), group_order) ||
    any(as.integer(group_sizes) != 3L)) {
  stop("The four analysis groups must each contain three samples")
}

figure_samples <- c(
  "CholOrg_13", "CholOrg_14", "CholOrg_16",
  "Primary_hepatocyte_13", "Primary_hepatocyte_14", "Primary_hepatocyte_16",
  "Hepatobiliary_bipotent_T063", "Hepatobiliary_bipotent_T064",
  "Hepatobiliary_bipotent_T065"
)
if (!all(figure_samples %in% sample_metadata$sample)) {
  stop("One or more figure samples are absent")
}

figure_groups <- c(
  rep("Cholangiocyte organoids", 3),
  rep("Primary hepatocytes", 3),
  rep("Hepatobiliary bipotent cells", 3)
)
names(figure_groups) <- figure_samples
group_colors <- c(
  "Cholangiocyte organoids" = "#F28E2B",
  "Primary hepatocytes" = "#1F4E79",
  "Hepatobiliary bipotent cells" = "#D6A700"
)

# The H1 genes follow the final PDF: CD24 is displayed and ANKRD1 is not.
module_genes <- list(
  H1 = c("CD24", "KLF6", "YAP1", "CCN1", "SOX4", "AXL",
         "SUSD2", "ITGA5", "CAV1", "VIM", "SNAI2"),
  H2 = c("SOX9", "KRT7", "KRT19", "MUC1", "KLF5", "TJP3",
         "HNF4A", "FOXA2", "FOXA1", "ONECUT1"),
  H3 = c("HNF1B", "TJP1", "OCLN", "CLDN7", "CLDN4", "EPCAM", "SPP1", "UPK1B"),
  H4 = c("CYP3A4", "CYP2C9", "CYP2E1", "CYP1A2", "CPS1", "ARG1",
         "BAAT", "ABCB11", "SLC10A1", "ALDOB", "PCK1", "GNMT"),
  H5 = c("MCM2", "MCM4", "MCM6", "RRM2", "MKI67", "TOP2A",
         "CDK1", "CCNB1", "UBE2C", "CDC20", "BIRC5", "CENPF")
)
module_labels <- c(
  H1 = "Bipotent\nplasticity",
  H2 = "Bilineage\nidentity",
  H3 = "CholOrg-enriched\nbiliary program",
  H4 = "Mature hepatocyte\nfunction",
  H5 = "Proliferation"
)
module_colors <- c(
  H1 = "#E7298A", H2 = "#7A5195", H3 = "#E6AB02",
  H4 = "#1B9E77", H5 = "#66A61E"
)

display_genes <- unlist(module_genes, use.names = FALSE)
missing_genes <- setdiff(display_genes, rownames(expected_count))
if (length(missing_genes)) {
  stop("Displayed genes are absent: ", paste(missing_genes, collapse = ", "))
}

# TPM normalization used for the heatmaps.
rpk <- sweep(expected_count, 1, gene_length / 1000, "/")
tpm <- sweep(rpk, 2, colSums(rpk), "/") * 1e6
log2_tpm <- log2(tpm + 1)

# Four-group edgeR model used by the original plotting-data table.
design_group <- factor(sample_metadata$group, levels = group_order)
design <- model.matrix(~ 0 + design_group)
colnames(design) <- group_order

dge <- DGEList(counts = expected_count)
keep <- filterByExpr(dge, design = design)
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge, method = "TMM")
dge <- estimateDisp(dge, design, robust = TRUE)
fit <- glmQLFit(dge, design, robust = TRUE)

contrast_bipotent_chol <- makeContrasts(
  Hepatobiliary_bipotent_cells - CholOrg,
  levels = design
)
contrast_bipotent_phh <- makeContrasts(
  Hepatobiliary_bipotent_cells - Primary_hepatocytes,
  levels = design
)

de_bipotent_chol <- topTags(
  glmQLFTest(fit, contrast = contrast_bipotent_chol),
  n = Inf, sort.by = "none", adjust.method = "BH"
)$table
de_bipotent_phh <- topTags(
  glmQLFTest(fit, contrast = contrast_bipotent_phh),
  n = Inf, sort.by = "none", adjust.method = "BH"
)$table

# Plotting data use the fixed sample order and fixed curated genes.
figure_log2_tpm <- log2_tpm[display_genes, figure_samples, drop = FALSE]

plot_gene_table <- data.frame(
  module = rep(names(module_genes), lengths(module_genes)),
  gene = display_genes,
  Bipotent_vs_Chol_logFC = de_bipotent_chol[display_genes, "logFC"],
  Bipotent_vs_Chol_FDR = de_bipotent_chol[display_genes, "FDR"],
  Bipotent_vs_PHH_logFC = de_bipotent_phh[display_genes, "logFC"],
  Bipotent_vs_PHH_FDR = de_bipotent_phh[display_genes, "FDR"],
  stringsAsFactors = FALSE
)

row_zscore <- lapply(module_genes, function(genes) {
  mat <- log2_tpm[genes, figure_samples, drop = FALSE]
  row_sd <- apply(mat, 1, sd)
  if (any(!is.finite(row_sd) | row_sd == 0)) {
    stop("Zero-variance displayed gene: ",
         paste(rownames(mat)[!is.finite(row_sd) | row_sd == 0], collapse = ", "))
  }
  z <- t(scale(t(mat)))
  z[z < -2] <- -2
  z[z > 2] <- 2
  z
})

chol_mean <- rowMeans(log2_tpm[module_genes$H3, figure_samples[1:3], drop = FALSE])
bipotent_mean <- rowMeans(log2_tpm[module_genes$H3, figure_samples[7:9], drop = FALSE])
if (any(chol_mean <= bipotent_mean)) {
  stop("H3 contains a gene whose CholOrg mean is not higher than the bipotent mean")
}

make_heatmap <- function(module_id) {
  column_split <- factor(
    figure_groups[figure_samples],
    levels = names(group_colors)
  )
  if (length(column_split) != ncol(row_zscore[[module_id]])) {
    stop("Column split and heatmap matrix have different sample counts")
  }
  color_function <- colorRamp2(
    c(-2, 0, 2), c("#3B6FB6", "#F7F7F7", "#C83E4D")
  )
  top_annotation <- HeatmapAnnotation(
    Group = factor(figure_groups[figure_samples], levels = names(group_colors)),
    col = list(Group = group_colors),
    show_annotation_name = FALSE,
    show_legend = FALSE,
    simple_anno_size = unit(4, "mm")
  )
  left_annotation <- rowAnnotation(
    Module = anno_block(
      width = unit(32, "mm"),
      panel_fun = function(index, name) {
        grid.rect(gp = gpar(fill = module_colors[[module_id]], col = NA))
        grid.text(
          module_labels[[module_id]],
          gp = gpar(col = "white", fontsize = 9.5, fontface = "bold", lineheight = 1.05)
        )
      }
    ),
    show_annotation_name = FALSE
  )
  Heatmap(
    row_zscore[[module_id]],
    name = "Row Z-score",
    col = color_function,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    column_split = column_split,
    cluster_column_slices = FALSE,
    column_gap = unit(3, "mm"),
    border = TRUE,
    show_row_dend = FALSE,
    show_column_dend = FALSE,
    show_row_names = TRUE,
    row_names_side = "right",
    row_names_gp = gpar(fontsize = 9, fontface = "italic"),
    column_title = c(
      "Cholangiocyte\norganoids", "Primary\nhepatocytes",
      "Hepatobiliary\nbipotent cells"
    ),
    column_title_gp = gpar(fontsize = 10, fontface = "bold"),
    column_names_rot = 45,
    column_names_gp = gpar(fontsize = 8),
    top_annotation = top_annotation,
    left_annotation = left_annotation,
    width = unit(78, "mm"),
    heatmap_legend_param = list(title = "Row Z-score", at = c(-2, 0, 2)),
    use_raster = FALSE
  )
}

pdf(output_pdf, width = 8.6, height = 5.0, onefile = TRUE, useDingbats = FALSE)
for (module_id in names(module_genes)) {
  draw(
    make_heatmap(module_id),
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    merge_legends = FALSE,
    padding = unit(c(4, 4, 4, 4), "mm")
  )
}
dev.off()

message("Input samples: ", ncol(expected_count))
message("Figure samples: ", length(figure_samples), " (3 per displayed group)")
message("Features before edgeR filtering: ", nrow(expected_count))
message("Features after edgeR filtering: ", sum(keep))
message("Displayed genes by module: ",
        paste(names(module_genes), lengths(module_genes), sep = "=", collapse = ", "))
message("Output PDF: ", output_pdf)
