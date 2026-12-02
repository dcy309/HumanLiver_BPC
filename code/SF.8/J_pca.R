# Run this script from the extracted project root in a new R session.
# Install required packages separately; no font or Cairo dependency is required.
# Tested: R 4.5.1, DESeq2 1.50.2, edgeR 4.8.2, fgsea 1.36.2,
# ggplot2 4.0.3, ggrepel 0.9.8, BiocParallel 1.44.0.
library(DESeq2)
library(edgeR)
library(ggplot2)
library(ggrepel)

# Input and output paths
count_file <- "data/raw_counts.csv"
sample_file <- "data/samples.csv"
output_dir <- "results/J"

# Read the original raw-count subset and explicit sample metadata.
stopifnot(file.exists(count_file), file.exists(sample_file))
raw <- read.csv(count_file, check.names = FALSE)
metadata <- read.csv(sample_file, check.names = FALSE)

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

# Variance stabilization and PCA; no gene scaling or axis reversal.
vst_expression <- SummarizedExperiment::assay(DESeq2::vst(dds, blind = TRUE))
gene_variance <- apply(vst_expression, 1, var)
variable_order <- order(gene_variance, decreasing = TRUE)
pca_sizes <- c(top500 = 500, top1000 = 1000, all = nrow(vst_expression))
pca_fits <- list()
pca_scores <- list()
pca_variance <- list()
centroid_distances <- list()
centroids <- list()
sample_distances <- list()
for (tag in names(pca_sizes)) {
  pca_genes <- head(variable_order, pca_sizes[[tag]])
  fit <- prcomp(t(vst_expression[pca_genes, , drop = FALSE]),
                center = TRUE, scale. = FALSE)
  pca_fits[[tag]] <- fit
  pca_scores[[tag]] <- cbind(
    metadata[rownames(fit$x), , drop = FALSE], as.data.frame(fit$x)
  )
  fraction <- fit$sdev^2 / sum(fit$sdev^2)
  pca_variance[[tag]] <- data.frame(
    PCA = tag, PC = paste0("PC", seq_along(fraction)),
    fraction = fraction, cumulative = cumsum(fraction)
  )
  k80 <- which(cumsum(fraction) >= 0.8)[1]
  pc_spaces <- list(PC1_PC2 = 1:2, PC80 = seq_len(k80))
  for (space in names(pc_spaces)) {
    coordinates <- fit$x[, pc_spaces[[space]], drop = FALSE]
    centers <- do.call(rbind, lapply(levels(metadata$group), function(g) {
      colMeans(coordinates[metadata$group == g, , drop = FALSE])
    }))
    rownames(centers) <- levels(metadata$group)
    distances <- as.matrix(dist(centers))
    key <- paste(tag, space, sep = "_")
    centroids[[key]] <- centers
    centroid_distances[[key]] <- data.frame(
      PCA = tag, space = space, nPC = length(pc_spaces[[space]]),
      variance = sum(fraction[pc_spaces[[space]]]),
      distance_BPC_ALI = distances["BPC", "ALI"],
      distance_BPC_ORG = distances["BPC", "ORG"],
      distance_ALI_ORG = distances["ALI", "ORG"],
      ratio_ALI_ORG_to_mean_BPC_distance =
        distances["ALI", "ORG"] / mean(distances["BPC", c("ALI", "ORG")])
    )
    sample_distances[[key]] <- data.frame(
      PCA = tag, space = space, sample = rownames(coordinates),
      group = as.character(metadata$group),
      distance_to_BPC_centroid =
        sqrt(rowSums(sweep(coordinates, 2, centers["BPC", ], "-")^2))
    )
  }
}

# Plotting data: top 500 variable genes in the same eight samples.
scores <- pca_scores$top500
variance_table <- do.call(rbind, pca_variance)
distance_table <- do.call(rbind, centroid_distances)
stopifnot(identical(scores$sample, metadata$sample))

# Portable 8-pt Helvetica replaces Arial only for PDF font portability.
plot_theme <- theme_classic(base_size = 8, base_family = "Helvetica") +
  theme(
    text = element_text(family = "Helvetica", size = 8),
    axis.text = element_text(size = 8, color = "black"),
    axis.title = element_text(size = 8),
    legend.text = element_text(size = 8), legend.title = element_text(size = 8),
    axis.line = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.3),
    plot.margin = margin(1, 1, 1, 1, "mm")
  )

pca_plot <- ggplot(scores, aes(PC1, PC2, color = group, shape = group, fill = group)) +
  geom_hline(yintercept = 0, color = "grey92", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey92", linewidth = 0.3) +
  geom_point(size = 2.2, stroke = 0.6) +
  ggrepel::geom_text_repel(
    aes(label = display), family = "Helvetica", size = 8 / ggplot2::.pt,
    color = "black", seed = 20261026, box.padding = 0.25, point.padding = 0.15,
    min.segment.length = 0, segment.size = 0.2, max.overlaps = Inf,
    max.iter = 50000, max.time = 5, force = 2, show.legend = FALSE
  ) +
  scale_color_manual(values = group_colors) +
  scale_fill_manual(values = c(BPC = "#F5E9B7", ALI = "#DCE9F3", ORG = "#DCE9F3")) +
  scale_shape_manual(values = c(BPC = 21, ALI = 24, ORG = 22)) +
  scale_x_continuous(breaks = c(-60, 0, 60), expand = expansion(mult = c(0.22, 0.43))) +
  scale_y_continuous(breaks = c(-30, 0, 30), expand = expansion(mult = c(0.3, 0.32))) +
  labs(
    x = sprintf("PC1 (%.2f%%)", 100 * pca_variance$top500$fraction[1]),
    y = sprintf("PC2 (%.2f%%)", 100 * pca_variance$top500$fraction[2]),
    color = NULL, fill = NULL, shape = NULL
  ) +
  plot_theme +
  theme(legend.position = "none",
        axis.title.x = element_text(margin = margin(t = 1)),
        axis.title.y = element_text(margin = margin(r = 1)))

# Save figures and essential numerical results.
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(output_dir, "J_PCA_BPC_ALI_ORG.pdf"), pca_plot,
       width = 70.09, height = 59, units = "mm",
       device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
write.csv(scores, file.path(output_dir, "pca_scores.csv"), row.names = FALSE)
write.csv(variance_table, file.path(output_dir, "pca_variance.csv"), row.names = FALSE)
write.csv(distance_table, file.path(output_dir, "pca_centroid_distances.csv"),
          row.names = FALSE)
print(pca_variance$top500, row.names = FALSE)
print(distance_table, row.names = FALSE)

