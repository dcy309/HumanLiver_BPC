# SF5 I: biliary functional representative genes.
# Run with the working directory set to the folder containing this script.
# Original analysis: R 4.5.1, DESeq2 1.50.2, circlize 0.4.18.
# Fixed, post hoc display genes are checked again; this is not pathway testing.
# Bulk RNA-seq counts are used directly: no Seurat object or assay/layer selection.
# The requested base PDF device uses sans instead of the original Arial/Cairo.

# 1. Load packages.
library(DESeq2)
library(SummarizedExperiment)
library(circlize)
library(grid)

# 2. Set relative input and output paths.
count_file <- "input/count_all.csv"
sample_file <- "input/sample_info.csv"
module_file <- "input/module_registry.csv"
output_dir <- "output"
output_pdf <- file.path(output_dir, "I_biliary_function_heatmap.pdf")
stopifnot(all(file.exists(c(count_file, sample_file, module_file))))

# 3. Read all inputs.
raw <- read.csv(count_file, check.names = FALSE, stringsAsFactors = FALSE)
sample_info <- read.csv(sample_file, colClasses = "character", check.names = FALSE)
modules <- read.csv(module_file, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot("gene_name" %in% names(raw), !anyDuplicated(names(raw)),
          all(c("original_sample", "sample", "donor", "condition", "study", "sample_order") %in% names(sample_info)),
          all(c("panel", "module_id", "label", "color", "higher", "genes") %in% names(modules)))

# 4. Define groups, paired donors, fixed modules and the original parameters.
sample_info <- sample_info[sample_info$study == "Own", ]
sample_info$sample_order <- as.integer(sample_info$sample_order)
stopifnot(all(is.finite(sample_info$sample_order)),
          !anyDuplicated(sample_info$original_sample),
          all(sample_info$original_sample %in% names(raw)))
sample_info <- sample_info[order(sample_info$sample_order), ]
metadata <- unique(sample_info[, c("sample", "donor", "condition", "sample_order")])
metadata <- metadata[order(metadata$sample_order), ]
rownames(metadata) <- metadata$sample
metadata$donor <- factor(metadata$donor, levels = c("07", "10", "27"))
metadata$condition <- factor(metadata$condition, levels = c("BPC", "dChol"))
sample_names <- metadata$sample
stopifnot(identical(sample_names,
                   c("BPC-07", "BPC-10", "BPC-27", "dChol-07", "dChol-10", "dChol-27")),
          !anyNA(metadata$donor), !anyNA(metadata$condition),
          !anyDuplicated(metadata$sample_order),
          all(table(metadata$donor, metadata$condition) == 1L))
bpc_samples <- metadata$sample[metadata$condition == "BPC"]
bpc_donors <- as.character(metadata$donor[metadata$condition == "BPC"])
dchol_metadata <- metadata[metadata$condition == "dChol", ]
dchol_samples <- dchol_metadata$sample[match(bpc_donors, as.character(dchol_metadata$donor))]
stopifnot(!anyNA(dchol_samples))
modules <- modules[modules$panel == "I", ]
module_genes <- strsplit(modules$genes, ";", fixed = TRUE)
display_genes <- unlist(module_genes, use.names = FALSE)
stopifnot(nrow(modules) == 4L, length(display_genes) == 12L,
          !anyDuplicated(display_genes), all(modules$higher %in% c("BPC", "dChol")))
seed <- 20261022
min_count <- 10
min_samples <- 3
fdr_cutoff <- 0.05
min_abs_log2fc <- log2(1.5)
min_higher_group_count <- 20
set.seed(seed)

# 5. Process counts: sum symbols and technical replicates, then round once.
gene_symbols <- toupper(trimws(raw$gene_name))
raw_counts <- as.matrix(raw[, sample_info$original_sample, drop = FALSE])
storage.mode(raw_counts) <- "double"
stopifnot(!anyNA(gene_symbols), all(nzchar(gene_symbols)),
          all(is.finite(raw_counts)), all(raw_counts >= 0))
raw_counts <- rowsum(raw_counts, group = gene_symbols, reorder = FALSE)
merged_counts <- matrix(0, nrow(raw_counts), length(sample_names),
                        dimnames = list(rownames(raw_counts), sample_names))
for (i in seq_along(sample_names)) {
  raw_columns <- sample_info$original_sample[sample_info$sample == sample_names[i]]
  merged_counts[, i] <- rowSums(raw_counts[, raw_columns, drop = FALSE])
}
stopifnot(all(colSums(merged_counts) > 0), max(merged_counts) <= .Machine$integer.max)
count_matrix <- round(merged_counts)
storage.mode(count_matrix) <- "integer"
stopifnot(!anyNA(count_matrix), all(count_matrix >= 0), is.integer(count_matrix))
keep <- rowSums(count_matrix >= min_count) >= min_samples
count_matrix <- count_matrix[keep, , drop = FALSE]
stopifnot(all(display_genes %in% rownames(count_matrix)))

# 6. Statistics: paired DESeq2, dChol relative to BPC.
# Defaults: median-of-ratios normalization, parametric dispersion, Wald test,
# and gene-level Benjamini-Hochberg adjusted P values with independent filtering.
dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = metadata,
                              design = ~ donor + condition)
dds <- DESeq(dds, quiet = TRUE)
de <- as.data.frame(results(dds, contrast = c("condition", "dChol", "BPC"),
                            alpha = fdr_cutoff))
normalized_counts <- counts(dds, normalized = TRUE)
paired_log2_ratios <- log2((normalized_counts[, dchol_samples, drop = FALSE] + 1) /
                           (normalized_counts[, bpc_samples, drop = FALSE] + 1))
colnames(paired_log2_ratios) <- bpc_donors

# Recompute the original criteria for the fixed representative genes.
evidence <- data.frame(
  module_id = rep(modules$module_id, lengths(module_genes)),
  higher = rep(modules$higher, lengths(module_genes)),
  gene = display_genes,
  de[match(display_genes, rownames(de)), , drop = FALSE],
  row.names = NULL, check.names = FALSE
)
evidence$consistent_pairs <- 0L
evidence$min_count_in_higher_group <- NA_real_
for (i in seq_along(display_genes)) {
  g <- display_genes[i]
  if (evidence$higher[i] == "BPC") {
    evidence$consistent_pairs[i] <- sum(paired_log2_ratios[g, ] < 0)
    evidence$min_count_in_higher_group[i] <- min(normalized_counts[g, bpc_samples])
  } else {
    evidence$consistent_pairs[i] <- sum(paired_log2_ratios[g, ] > 0)
    evidence$min_count_in_higher_group[i] <- min(normalized_counts[g, dchol_samples])
  }
}
evidence$passes_display_criteria <-
  !is.na(evidence$padj) & evidence$padj < fdr_cutoff &
  abs(evidence$log2FoldChange) >= min_abs_log2fc &
  evidence$consistent_pairs == length(bpc_donors) &
  evidence$min_count_in_higher_group >= min_higher_group_count
stopifnot(all(evidence$passes_display_criteria))

# 7. Prepare plot data: VST blind=TRUE, then scale each gene across six samples.
# VST and row Z-scores are visualization values, not the differential-test input.
vst_expression <- assay(vst(dds, blind = TRUE))
heatmap_expression <- vst_expression[display_genes, sample_names, drop = FALSE]
row_z <- t(scale(t(heatmap_expression)))
stopifnot(all(is.finite(row_z)))
heatmap_color <- circlize::colorRamp2(c(-2, 0, 2),
                                     c("#668BB3", "#FFFFFF", "#C95F5F"))

# 8. Plot at the original 144 x 240 pt size; group bar only, no donor bar.
dir.create(output_dir, showWarnings = FALSE)
pdf(output_pdf, width = 144 / 72, height = 240 / 72,
    family = "sans", pointsize = 8, useDingbats = FALSE)
grid.newpage()
pushViewport(viewport(xscale = c(0, 144), yscale = c(240, 0)))
grid.text("Biliary functional readouts", x = unit(72, "native"),
          y = unit(5, "native"),
          gp = gpar(fontfamily = "sans", fontsize = 8, col = "#111111"))
left <- 9
cell_width <- 11
group_gap <- 3
cell_x <- left + (seq_along(sample_names) - 1) * cell_width +
  ifelse(metadata$condition == "dChol", group_gap, 0)
group_names <- levels(metadata$condition)
group_sizes <- as.integer(table(metadata$condition))
group_left <- left + c(0, head(cumsum(group_sizes), -1)) * cell_width +
  (seq_along(group_names) - 1) * group_gap
group_centres <- group_left + group_sizes * cell_width / 2
grid.text(group_names,
          x = unit(group_centres, "native"),
          y = unit(16.5, "native"),
          gp = gpar(fontfamily = "sans", fontsize = 8, col = "#111111"))
grid.rect(x = unit(group_centres, "native"),
          y = unit(24.6, "native"), width = unit(group_sizes * cell_width, "native"),
          height = unit(3.2, "native"),
          gp = gpar(fill = c("#D6A700", "#00A087"), col = NA))
row_y <- 30
for (i in seq_len(nrow(modules))) {
  genes_in_module <- module_genes[[i]]
  grid.text(modules$label[i], x = unit(left, "native"),
            y = unit(row_y + 4.5, "native"), just = c("left", "centre"),
            gp = gpar(fontfamily = "sans", fontsize = 8, col = "#111111"))
  row_y <- row_y + 10
  grid.rect(x = unit(5, "native"),
            y = unit(row_y + length(genes_in_module) * 8.5 / 2, "native"),
            width = unit(2, "native"), height = unit(length(genes_in_module) * 8.5, "native"),
            gp = gpar(fill = modules$color[i], col = NA))
  for (g in genes_in_module) {
    grid.rect(x = unit(cell_x + cell_width / 2, "native"),
              y = unit(row_y + 8.5 / 2, "native"),
              width = unit(cell_width, "native"), height = unit(8.5, "native"),
              gp = gpar(fill = heatmap_color(row_z[g, ]), col = NA))
    grid.text(g, x = unit(left + length(sample_names) * cell_width + group_gap + 4, "native"),
              y = unit(row_y + 8.5 / 2, "native"), just = c("left", "centre"),
              gp = gpar(fontfamily = "sans", fontsize = 8,
                        fontface = "italic", col = "#111111"))
    row_y <- row_y + 8.5
  }
  row_y <- row_y + 3
}
grid.text(sample_names, x = unit(cell_x + cell_width / 2, "native"),
          y = unit(row_y + 18.5, "native"), rot = -305,
          gp = gpar(fontfamily = "sans", fontsize = 8, col = "#111111"))
grid.text("Row Z", x = unit(0, "native"), y = unit(229.5, "native"),
          just = c("left", "centre"),
          gp = gpar(fontfamily = "sans", fontsize = 8, col = "#111111"))
grid.rect(x = unit(34 + (0:59) * 0.8 + 0.82 / 2, "native"),
          y = unit(229, "native"), width = unit(0.82, "native"),
          height = unit(4, "native"),
          gp = gpar(fill = heatmap_color(-2 + 4 * (0:59) / 59), col = NA))
grid.text(c("-2", "0", "2"), x = unit(34 + (0:2) * 24, "native"),
          y = unit(236, "native"),
          gp = gpar(fontfamily = "sans", fontsize = 8, col = "#111111"))
# 9. Save the PDF by closing the graphics device.
popViewport()
dev.off()
