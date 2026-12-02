# Run this script from the extracted project root in a new R session.
# Install required packages separately; no font or Cairo dependency is required.
# Tested: R 4.5.1, DESeq2 1.50.2, edgeR 4.8.2, fgsea 1.36.2,
# ggplot2 4.0.3, ggrepel 0.9.8, BiocParallel 1.44.0.
library(DESeq2)
library(edgeR)
library(fgsea)
library(BiocParallel)
library(ggplot2)

# Input and output paths
count_file <- "data/raw_counts.csv"
sample_file <- "data/samples.csv"
pathway_file <- "data/msigdb_pathways.rds"
registry_file <- "data/pathway_candidates.csv"
output_dir <- "results/K"

# Read the original raw-count subset and explicit sample metadata.
stopifnot(file.exists(count_file), file.exists(sample_file), file.exists(pathway_file),
          file.exists(registry_file))
raw <- read.csv(count_file, check.names = FALSE)
metadata <- read.csv(sample_file, check.names = FALSE)
pathways <- readRDS(pathway_file)
registry <- read.csv(registry_file, check.names = FALSE)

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

# Plotting data and original shortened display labels
pathway_labels <- c(
  "Drug metabolism" = "Drug ADME",
  "Bile acid synthesis" = "Bile acid synthesis",
  "Fatty acid oxidation" = "Fatty acid metabolism",
  "Lipoprotein assembly" = "Lipoprotein assembly",
  "Glycogen metabolism" = "Glycogen synthesis",
  "Peroxisomal metabolism" = "Peroxisome",
  "Cholesterol homeostasis" = "Cholesterol synthesis",
  "Retinol metabolism" = "Retinol metabolism"
)
plot_data <- selected_pathways
plot_data$plot_label <- unname(pathway_labels[plot_data$domain])
plot_data$plot_label <- factor(plot_data$plot_label,
                              levels = rev(unique(plot_data$plot_label)))
plot_data$logFDR <- -log10(plot_data$FDR_full_family)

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

gsea_plot <- ggplot(plot_data, aes(NES, plot_label)) +
  geom_segment(aes(x = 0, xend = NES, yend = plot_label),
               linewidth = 0.45, color = "#8EAAC1") +
  geom_point(aes(color = logFDR), size = 2.3) +
  scale_color_gradient(low = "#6F9DC6", high = "#1F4E79", name = "-log10(FDR)") +
  scale_x_continuous(
    limits = c(0, max(3, max(plot_data$NES) * 1.12)),
    breaks = c(0, 1, 2, 3), expand = expansion(mult = c(0, 0.02))
  ) +
  labs(x = "NES", y = NULL) + plot_theme +
  theme(
    axis.line.y = element_blank(), axis.ticks.y = element_blank(),
    legend.position = "bottom",
    legend.key.height = grid::unit(2, "mm"),
    legend.key.width = grid::unit(10, "mm"),
    axis.text.y = element_text(lineheight = 0.98),
    plot.margin = margin(0.8, 0.8, 0.8, 0.8, "mm")
  ) +
  guides(color = guide_colorbar(
    title.position = "top", title.hjust = 0.5,
    barwidth = grid::unit(22, "mm"), barheight = grid::unit(1.6, "mm"),
    display = "rectangles", nbin = 24
  ))

# Save the figure and complete statistical family, including undisplayed results.
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(output_dir, "K_ORG_mature_function_GSEA.pdf"), gsea_plot,
       width = 67, height = 59, units = "mm",
       device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
write.csv(gsea_results, file.path(output_dir, "org_gsea.csv"), row.names = FALSE)
write.csv(selected_pathways, file.path(output_dir, "displayed_pathways.csv"),
          row.names = FALSE)

