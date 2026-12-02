# Run from this project directory: Rscript --vanilla reproduce_J_GSEA.R
# Required packages must already be installed.
# Original versions: R 4.5.1, DESeq2 1.50.2, fgsea 1.36.2, BiocParallel 1.44.0.

# 1. Load packages
library(DESeq2)
library(fgsea)
library(BiocParallel)
library(grid)

# 2. Input and output paths
count_file <- "input/count_all.csv"
sample_file <- "input/sample_info.csv"
gene_set_file <- "input/msigdb_human_collections_2026.1.rds"
module_file <- "input/module_registry.csv"
output_dir <- "output"
figure_file <- file.path(output_dir, "J_GSEA_summary_6pathways.pdf")
stopifnot(all(file.exists(c(count_file, sample_file, gene_set_file, module_file))))
dir.create(output_dir, showWarnings = FALSE)

# 3. Read data
raw_counts <- read.csv(count_file, check.names = FALSE)
sample_info <- read.csv(sample_file, colClasses = "character")
gene_database <- readRDS(gene_set_file)
module_registry <- read.csv(module_file, stringsAsFactors = FALSE)
stopifnot(all(c("original_sample", "sample", "donor", "condition", "study", "sample_order") %in%
              names(sample_info)))
stopifnot(all(c("gs_name", "gene_symbol", "db") %in% names(gene_database)))
stopifnot(all(c("panel", "module_id", "ID") %in% names(module_registry)))

# 4. Groups, gene sets and parameters
# Bulk estimated gene counts; no single-cell assay, slot or layer is used.
# DESeq2 uses the counts assay. Only own-study samples enter DESeq2 and GSEA.
sample_info <- sample_info[sample_info$study == "Own", ]
stopifnot(all(c("gene_name", sample_info$original_sample) %in% names(raw_counts)))
sample_info$sample_order <- as.integer(sample_info$sample_order)
sample_metadata <- unique(sample_info[, c("sample", "donor", "condition", "sample_order")])
sample_metadata <- sample_metadata[order(sample_metadata$sample_order), ]
sample_ids <- sample_metadata$sample
rownames(sample_metadata) <- sample_ids
sample_metadata$donor <- factor(sample_metadata$donor, levels = c("07", "10", "27"))
sample_metadata$condition <- factor(sample_metadata$condition, levels = c("BPC", "dChol"))
stopifnot(identical(sample_ids, c("BPC-07", "BPC-10", "BPC-27", "dChol-07", "dChol-10", "dChol-27")))
stopifnot(identical(as.character(sample_metadata$condition), rep(c("BPC", "dChol"), each = 3)),
          identical(as.character(sample_metadata$donor), rep(c("07", "10", "27"), 2)),
          nrow(sample_info) == 9L, all(table(sample_metadata$donor, sample_metadata$condition) == 1L))

# Frozen MSigDB GO BP, Reactome and Hallmark membership.
# "2026.1" is the original filename label; independent release metadata is absent.
gene_database <- gene_database[gene_database$db %in% c("GO_BP", "Reactome", "Hallmark"), ]
gene_database <- unique(gene_database[, c("gs_name", "gene_symbol", "db")])
Sys.setlocale("LC_COLLATE", "C")
pathways <- lapply(split(gene_database$gene_symbol, gene_database$gs_name), unique)
display_modules <- c("YAP", "PI3K", "MTOR", "BARRIER", "ION", "SECRETION")
display_registry <- module_registry[match(display_modules, module_registry$module_id), ]
stopifnot(identical(display_registry$module_id, display_modules), all(display_registry$ID %in% names(pathways)))
seed <- 20261022L
options(mc.cores = 1)
BiocParallel::register(BiocParallel::SerialParam())
# Explicit R 4.5.1 defaults; the historical script used the default RNG.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(seed)

# 5. Process counts
gene_names <- toupper(trimws(raw_counts$gene_name))
count_matrix <- as.matrix(raw_counts[, sample_info$original_sample, drop = FALSE])
storage.mode(count_matrix) <- "double"
stopifnot(all(is.finite(count_matrix)), all(count_matrix >= 0), !anyNA(gene_names), all(nzchar(gene_names)))
count_matrix <- rowsum(count_matrix, gene_names, reorder = FALSE)
merged_counts <- matrix(0, nrow(count_matrix), length(sample_ids),
                        dimnames = list(rownames(count_matrix), sample_ids))
for (sample_id in sample_ids) {
  columns <- sample_info$original_sample[sample_info$sample == sample_id]
  merged_counts[, sample_id] <- rowSums(count_matrix[, columns, drop = FALSE])
}
# Preserve the original estimated-count procedure: sum first, round once.
integer_counts <- round(merged_counts)
stopifnot(all(is.finite(integer_counts)), all(integer_counts >= 0),
          all(integer_counts == floor(integer_counts)))
storage.mode(integer_counts) <- "integer"
keep <- rowSums(integer_counts >= 10) >= 3
filtered_counts <- integer_counts[keep, , drop = FALSE]
stopifnot(identical(colnames(filtered_counts), rownames(sample_metadata)))

# 6. Statistical analysis
# Default median-ratio size factors, parametric dispersion fit and Wald tests.
dds <- DESeqDataSetFromMatrix(filtered_counts, sample_metadata, design = ~ donor + condition)
dds <- DESeq(dds, quiet = TRUE)
de_result <- results(dds, contrast = c("condition", "dChol", "BPC"), alpha = 0.05)
de_table <- data.frame(gene = rownames(de_result), as.data.frame(de_result), row.names = NULL)
rank_table <- de_table[is.finite(de_table$stat), ]
rank_table <- rank_table[order(-rank_table$stat, rank_table$gene), ]
ranks <- setNames(rank_table$stat, rank_table$gene)
# All finite Wald statistics enter GSEA without a differential-expression filter.
set.seed(seed)
gsea <- as.data.frame(fgseaMultilevel(
  pathways = pathways, stats = ranks, minSize = 15, maxSize = 1000,
  eps = 0, nPermSimple = 50000, sampleSize = 1001,
  scoreType = "std", gseaParam = 1, BPPARAM = BiocParallel::SerialParam()
))
gsea$padj <- p.adjust(gsea$pval, method = "BH")
gsea <- gsea[order(gsea$padj, gsea$pval, gsea$pathway), ]

# Add every 10-14-member set, retaining the main-analysis P values and NES.
overlap_size <- vapply(pathways, function(genes) sum(genes %in% names(ranks)), integer(1))
small_pathways <- pathways[overlap_size >= 10 & overlap_size <= 14]
set.seed(seed)
small_gsea <- as.data.frame(fgseaMultilevel(
  pathways = small_pathways, stats = ranks, minSize = 10, maxSize = 14,
  eps = 0, nPermSimple = 50000, sampleSize = 1001,
  scoreType = "std", gseaParam = 1, BPPARAM = BiocParallel::SerialParam()
))
expanded_gsea <- rbind(gsea, small_gsea)
# J uses BH across the entire expanded collection, never just the displayed rows.
expanded_gsea$padj <- p.adjust(expanded_gsea$pval, method = "BH")

# 7. Prepare plotting data
plot_data <- expanded_gsea[match(display_registry$ID, expanded_gsea$pathway), ]
plot_data$module_id <- display_registry$module_id
plot_data$label <- c("YAP/TAZ", "PI3K/AKT/mTOR", "mTORC1", "Tight junction", "Ion transport", "Protein secretion")
plot_data$section <- ifelse(display_registry$panel == "H", "Signaling", "Biliary functions")
plot_data$significant <- plot_data$padj < 0.05
plot_data$color <- ifelse(plot_data$NES < 0, "#B39300", "#008F7A")
plot_data$fill <- ifelse(plot_data$significant, plot_data$color, "white")
stopifnot(identical(plot_data$pathway, display_registry$ID))

# 8. Plot
# Layout positions are derived from row order; NES positions use computed values.
plot_font <- "sans"
plot_width <- 185
plot_height <- 240
row_y <- 43 + 26 * (seq_len(nrow(plot_data)) - 1) + ifelse(plot_data$section == "Biliary functions", 16, 0)
nes_x <- 100 + (plot_data$NES + 2) / 4.2 * 49
zero_x <- 100 + 2 / 4.2 * 49
axis_values <- c(-2, 0, 2)
axis_x <- 100 + (axis_values + 2) / 4.2 * 49

# 9. Save the figure
grDevices::pdf(figure_file, width = plot_width / 72, height = plot_height / 72,
               family = plot_font, useDingbats = FALSE)
grid.newpage()
pushViewport(viewport(xscale = c(0, plot_width), yscale = c(plot_height, 0),
                      gp = gpar(fontfamily = plot_font, fontsize = 8, col = "#111111")))
grid.text("GSEA pathway summary", x = unit(plot_width / 2, "native"), y = unit(5, "native"))
grid.text("NES", x = unit(124.5, "native"), y = unit(18.5, "native"))
grid.text("FDR", x = unit(169.5, "native"), y = unit(18.5, "native"))
for (section in unique(plot_data$section)) {
  first_row <- match(section, plot_data$section)
  grid.text(section, x = unit(0, "native"), y = unit(row_y[first_row] - 11.5, "native"),
            just = "left", gp = gpar(fontface = "bold"))
}
for (i in seq_along(axis_values)) {
  grid.lines(x = unit(rep(axis_x[i], 2), "native"), y = unit(c(37, 202), "native"),
             gp = gpar(col = if (axis_values[i] == 0) "#777777" else "#E5E5E5",
                       lwd = if (axis_values[i] == 0) 0.5 / 0.75 else 0.3 / 0.75,
                       lty = if (axis_values[i] == 0) 2 else 1))
}
for (i in seq_len(nrow(plot_data))) {
  grid.text(plot_data$label[i], x = unit(0, "native"), y = unit(row_y[i], "native"), just = "left")
  grid.lines(x = unit(c(zero_x, nes_x[i]), "native"), y = unit(rep(row_y[i], 2), "native"),
             gp = gpar(col = if (plot_data$significant[i]) plot_data$color[i] else "#B6B6B6", lwd = 0.7 / 0.75))
  grid.circle(x = unit(nes_x[i], "native"), y = unit(row_y[i], "native"), r = unit(2.3, "native"),
              gp = gpar(fill = plot_data$fill[i], col = plot_data$color[i], lwd = 0.8 / 0.75))
  grid.text(sprintf("%.3f", plot_data$padj[i]), x = unit(169.5, "native"), y = unit(row_y[i], "native"))
}
grid.lines(x = unit(c(100, 149), "native"), y = unit(c(205, 205), "native"), gp = gpar(lwd = 0.5 / 0.75))
for (i in seq_along(axis_values)) {
  grid.lines(x = unit(rep(axis_x[i], 2), "native"), y = unit(c(205, 208), "native"), gp = gpar(lwd = 0.5 / 0.75))
  grid.text(as.character(axis_values[i]), x = unit(axis_x[i], "native"), y = unit(212.5, "native"))
}
grid.text(c("BPC", "dChol"), x = unit(c(108, 142.5), "native"), y = unit(223.5, "native"))
grid.circle(x = unit(c(3, 85), "native"), y = unit(235, "native"), r = unit(2.15, "native"),
            gp = gpar(fill = c("#555555", "white"), col = "#555555", lwd = 0.7 / 0.75))
grid.text(c("FDR < 0.05", "FDR >= 0.05"), x = unit(c(9, 91), "native"), y = unit(235, "native"), just = "left")
popViewport()
dev.off()

print(table(sample_metadata$condition))
print(data.frame(input_features = nrow(raw_counts), unique_symbols = nrow(count_matrix),
                 filtered_features = nrow(filtered_counts), ranked_genes = length(ranks),
                 tested_gene_sets = nrow(gsea), expanded_gene_sets = nrow(expanded_gsea)))
print(plot_data[, c("module_id", "pathway", "NES", "pval", "padj")], row.names = FALSE)
