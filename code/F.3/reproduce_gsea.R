# Run from this project directory: Rscript --vanilla reproduce_gsea.R
# Required packages must already be installed.
# Original versions: R 4.5.1, DESeq2 1.50.2, fgsea 1.36.2,
# BiocParallel 1.44.0, GseaVis 0.1.1, DOSE 4.4.0,
# SummarizedExperiment 1.40.0, ggplot2 4.0.3, cowplot 1.2.0, scales 1.4.0.

# 1. Load packages
library(DESeq2)
library(fgsea)
library(BiocParallel)
library(GseaVis)
library(DOSE)
library(SummarizedExperiment)
library(ggplot2)
library(cowplot)
library(scales)
library(grid)

# 2. Input and output paths
count_file <- "input/count_all.csv"
sample_file <- "input/sample_info.csv"
gene_set_file <- "input/msigdb_human_collections_2026.1.rds"
output_dir <- "output"
figure_file <- file.path(output_dir, "GSEA_exploratory_four_pathways_GseaVis.pdf")
stopifnot(all(file.exists(c(count_file, sample_file, gene_set_file))))
dir.create(output_dir, showWarnings = FALSE)

# 3. Read data
raw_counts <- read.csv(count_file, check.names = FALSE)
sample_info <- read.csv(sample_file, colClasses = "character")
gene_database <- readRDS(gene_set_file)
stopifnot(all(c("gene_name", sample_info$original_sample) %in% names(raw_counts)))
stopifnot(all(c("original_sample", "sample", "donor", "condition", "sample_order") %in%
              names(sample_info)))
stopifnot(all(c("gs_name", "gene_symbol", "db") %in% names(gene_database)))

# 4. Groups, gene sets and parameters
# Bulk estimated gene counts; no single-cell assay, slot or layer is used.
# DESeq2 uses the counts assay. Heatmaps use assay(vst(dds, blind = TRUE)).
# Only the nine named input columns are selected; external samples are excluded.
sample_info$sample_order <- as.integer(sample_info$sample_order)
sample_metadata <- unique(sample_info[, c("sample", "donor", "condition", "sample_order")])
sample_metadata <- sample_metadata[order(sample_metadata$sample_order), ]
sample_ids <- sample_metadata$sample
rownames(sample_metadata) <- sample_ids
sample_metadata$donor <- factor(sample_metadata$donor, levels = c("07", "10", "27"))
sample_metadata$condition <- factor(sample_metadata$condition, levels = c("BPC", "CholDiff"))
stopifnot(identical(sample_ids, c("BPC-07", "BPC-10", "BPC-27",
                                "CholDiff-07", "CholDiff-10", "CholDiff-27")))
stopifnot(identical(as.character(sample_metadata$condition), rep(c("BPC", "CholDiff"), each = 3)))
stopifnot(identical(as.character(sample_metadata$donor), rep(c("07", "10", "27"), 2)))
stopifnot(nrow(sample_info) == 9L, all(table(sample_metadata$donor, sample_metadata$condition) == 1L))

# Frozen MSigDB GO BP, Reactome and Hallmark membership.
# "2026.1" is the original filename label; independent release metadata is absent.
gene_database <- gene_database[gene_database$db %in% c("GO_BP", "Reactome", "Hallmark"), ]
gene_database <- unique(gene_database[, c("gs_name", "gene_symbol", "db")])
Sys.setlocale("LC_COLLATE", "C")
pathways <- lapply(split(gene_database$gene_symbol, gene_database$gs_name), unique)
panel_info <- data.frame(
  panel = c("A", "B", "C", "D"),
  pathway = c("REACTOME_REGULATION_OF_HOMOTYPIC_CELL_CELL_ADHESION",
              "HALLMARK_PROTEIN_SECRETION", "GOBP_PROTON_TRANSMEMBRANE_TRANSPORT",
              "HALLMARK_G2M_CHECKPOINT"),
  title = c("Regulation of homotypic cell-cell adhesion", "Protein secretion",
            "Proton transmembrane transport", "G2M checkpoint"),
  plot_title = c("Regulation of homotypic\ncell-cell adhesion", "Protein secretion\n",
                 "Proton transmembrane\ntransport", "G2M checkpoint\n"),
  color = c("#F58B18", "#F58B18", "#F58B18", "#245986")
)
stopifnot(all(panel_info$pathway %in% names(pathways)))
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
stopifnot(all(is.finite(count_matrix)), all(count_matrix >= 0),
          !anyNA(gene_names), all(nzchar(gene_names)))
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
# Default DESeq2 median-ratio size factors and parametric dispersion fit.
dds <- DESeqDataSetFromMatrix(filtered_counts, sample_metadata, design = ~ donor + condition)
dds <- DESeq(dds, quiet = TRUE)
de_result <- results(dds, contrast = c("condition", "CholDiff", "BPC"), alpha = 0.05)
de_table <- data.frame(gene = rownames(de_result), as.data.frame(de_result), row.names = NULL)
# Rank all finite signed Wald statistics, without a DE-significance filter.
rank_table <- de_table[is.finite(de_table$stat), ]
rank_table <- rank_table[order(-rank_table$stat, rank_table$gene), ]
ranks <- setNames(rank_table$stat, rank_table$gene)
set.seed(seed)
gsea <- as.data.frame(fgseaMultilevel(
  pathways = pathways, stats = ranks, minSize = 15, maxSize = 1000,
  eps = 0, nPermSimple = 50000, sampleSize = 1001,
  scoreType = "std", gseaParam = 1, BPPARAM = BiocParallel::SerialParam()
))
# Joint BH across all eligible sets, never just the four displayed pathways.
gsea$padj <- p.adjust(gsea$pval, method = "BH")
gsea <- gsea[order(gsea$padj, gsea$pval, gsea$pathway), ]

# Reproduce the original expanded-library sensitivity analysis in the PDF footer.
overlap_size <- vapply(pathways, function(genes) sum(genes %in% names(ranks)), integer(1))
small_pathways <- pathways[overlap_size >= 10 & overlap_size <= 14]
set.seed(seed)
small_gsea <- as.data.frame(fgseaMultilevel(
  pathways = small_pathways, stats = ranks, minSize = 10, maxSize = 14,
  eps = 0, nPermSimple = 50000, sampleSize = 1001,
  scoreType = "std", gseaParam = 1, BPPARAM = BiocParallel::SerialParam()
))
expanded_gsea <- rbind(gsea[, c("pathway", "pval")], small_gsea[, c("pathway", "pval")])
expanded_gsea$padj <- p.adjust(expanded_gsea$pval, method = "BH")
selected_statistics <- gsea[match(panel_info$pathway, gsea$pathway), ]
selected_statistics$expanded_fdr <- expanded_gsea$padj[
  match(selected_statistics$pathway, expanded_gsea$pathway)]
stopifnot(identical(selected_statistics$pathway, panel_info$pathway))

# 7. Prepare plotting data
vsd <- vst(dds, blind = TRUE)
vst_matrix <- SummarizedExperiment::assay(vsd)
stopifnot(identical(colnames(vst_matrix), sample_ids))
internal_labels <- gsub("-", "_", sample_ids, fixed = TRUE)

# Adapt computed fgsea results to the object expected by GseaVis.
plot_results <- data.frame(
  ID = gsea$pathway, Description = gsea$pathway, setSize = as.integer(gsea$size),
  enrichmentScore = gsea$ES, NES = gsea$NES, pvalue = gsea$pval, p.adjust = gsea$padj,
  qvalue = NA_real_, rank = NA_integer_, leading_edge = NA_character_,
  core_enrichment = vapply(gsea$leadingEdge, paste, character(1), collapse = "/")
)
rownames(plot_results) <- plot_results$ID
plot_results[panel_info$pathway, "Description"] <- panel_info$title
gsea_object <- methods::new(
  "gseaResult", result = plot_results, geneSets = pathways, geneList = ranks,
  organism = "Homo sapiens", setType = "GO_BP/Reactome/Hallmark",
  keytype = "SYMBOL", readable = FALSE,
  params = list(exponent = 1, minGSSize = 15, maxGSSize = 1000, pAdjustMethod = "BH")
)
heatmap_genes <- vector("list", nrow(panel_info))
heatmap_vst <- vector("list", nrow(panel_info))
heatmap_z <- vector("list", nrow(panel_info))
for (i in seq_len(nrow(panel_info))) {
  core_genes <- gsea$leadingEdge[[match(panel_info$pathway[i], gsea$pathway)]]
  stopifnot(all(core_genes %in% rownames(vst_matrix)), all(core_genes %in% names(ranks)))
  strongest <- core_genes[order(ranks[core_genes], decreasing = selected_statistics$NES[i] > 0)]
  selected_genes <- head(strongest, 12)
  heatmap_genes[[i]] <- selected_genes[order(match(selected_genes, names(ranks)))]
  heatmap_vst[[i]] <- vst_matrix[heatmap_genes[[i]], sample_ids, drop = FALSE]
  heatmap_z[[i]] <- t(scale(t(heatmap_vst[[i]])))
}

# 8. Plot
# Base PDF and sans avoid any dependence on Arial, Cairo or an operating system.
plot_font <- "sans"
font_size <- 8
format_probability <- function(x) {
  ifelse(x < 0.01, formatC(x, format = "e", digits = 1), formatC(x, format = "f", digits = 3))
}
panels <- vector("list", nrow(panel_info))
curve_data <- vector("list", nrow(panel_info))
native_heatmap_data <- vector("list", nrow(panel_info))
for (i in seq_len(nrow(panel_info))) {
  expression_data <- data.frame(gene_name = heatmap_genes[[i]], heatmap_vst[[i]], check.names = FALSE)
  names(expression_data)[-1] <- internal_labels
  native <- GseaVis::gseaNb(
    object = gsea_object, geneSetID = panel_info$pathway[i], subPlot = 2,
    lineSize = 0.45, base_size = font_size, rmSegment = TRUE, curveCol = panel_info$color[i],
    htCol = c("#668BB3", "#C95F5F"), rankCol = c("#668BB3", "white", "#C95F5F"),
    newGsea = TRUE, addPoint = TRUE,
    newCurveCol = c(panel_info$color[i], "grey82", panel_info$color[i]),
    newHtCol = c("#668BB3", "white", "#C95F5F"), addPval = FALSE,
    add.geneExpHt = TRUE, exp = expression_data, scale.exp = TRUE,
    sample.order = rev(internal_labels), exp.col = c("#668BB3", "white", "#C95F5F"),
    ht.legend = TRUE, ght.relHight = 0.43, ght.geneText.size = font_size,
    ght.sampleText.size = font_size, legend.position = "right",
    rmPrefix = TRUE, rm.newGsea.ticks = TRUE
  )
  curve_data[[i]] <- native[[1]][[1]]$data
  native_heatmap_data[[i]] <- native[[2]]$data
  curve <- native[[1]][[1]] +
    labs(title = panel_info$plot_title[i],
         subtitle = sprintf("NES = %.2f   P = %s   FDR = %s", selected_statistics$NES[i],
                            format_probability(selected_statistics$pval[i]),
                            format_probability(selected_statistics$padj[i])), y = "Running ES") +
    theme(text = element_text(size = font_size, family = plot_font),
          plot.title = element_text(size = font_size, hjust = 0.5),
          plot.subtitle = element_text(size = font_size, hjust = 0.5),
          axis.title.y = element_text(size = font_size), axis.text.y = element_text(size = font_size),
          legend.position = "none", plot.margin = margin(4, 3, 3, 3))
  band <- native[[1]][[2]] + theme(plot.margin = margin(0, 3, 1, 3))
  heat <- native[[2]] +
    scale_fill_gradient2(low = "#668BB3", mid = "white", high = "#C95F5F",
                         midpoint = 0, limits = c(-2, 2), breaks = c(-2, 0, 2),
                         oob = scales::squish, name = "Z-score") +
    scale_y_discrete(position = "right", limits = rev(internal_labels),
                     labels = setNames(sample_ids, internal_labels)) +
    theme(text = element_text(size = font_size, family = plot_font),
          legend.position = "none", axis.text.y = element_text(size = font_size),
          axis.text.x = element_text(size = font_size), axis.ticks.y = element_blank(),
          plot.margin = margin(0, 3, 2, 3))
  panels[[i]] <- cowplot::plot_grid(curve, band, heat, ncol = 1,
                                  rel_heights = c(0.46, 0.045, 0.495), align = "v", axis = "lr")
}

# 9. Save the figure
grDevices::pdf(figure_file, width = 190 / 25.4, height = 180 / 25.4,
               family = plot_font, useDingbats = FALSE)
grid.newpage()
grid.text("CholDiff versus BPC | paired donors (n = 3)", x = 0.5, y = 0.985,
          gp = gpar(fontfamily = plot_font, fontsize = 9, fontface = "bold"))
for (i in seq_len(nrow(panel_info))) {
  panel_row <- (i - 1) %/% 2
  panel_column <- (i - 1) %% 2
  pushViewport(viewport(x = 0.25 + 0.5 * panel_column, y = 0.74 - 0.42 * panel_row,
                        width = 0.5, height = 0.40))
  grid.draw(cowplot::as_grob(panels[[i]]))
  grid.text(panel_info$panel[i], x = 0.015, y = 0.99, just = c("left", "top"),
            gp = gpar(fontfamily = plot_font, fontsize = 9, fontface = "bold"))
  popViewport()
}
grid.text("Z-score", x = 0.68, y = 0.09, just = "right",
          gp = gpar(fontfamily = plot_font, fontsize = 7))
legend_colors <- colorRampPalette(c("#668BB3", "white", "#C95F5F"))(80)
for (k in seq_along(legend_colors)) {
  grid.rect(x = 0.70 + (k - 0.5) * 0.18 / 80, y = 0.09,
            width = 0.18 / 80 + 0.0001, height = 0.012, gp = gpar(fill = legend_colors[k], col = NA))
}
grid.text(c("-2", "0", "2"), x = c(0.70, 0.79, 0.88), y = 0.071,
          gp = gpar(fontfamily = plot_font, fontsize = 6.5))
grid.text("Rank: CholDiff-high (left) to BPC-high (right). Heatmap: 12 leading-edge genes, VST row Z-score.",
          x = 0.02, y = 0.046, just = "left", gp = gpar(fontfamily = plot_font, fontsize = 6.5))
grid.text(sprintf("Exploratory selection; BH FDR across %s sets. Proton transport: expanded-library FDR = %.3f.",
                  format(nrow(gsea), big.mark = ","),
                  selected_statistics$expanded_fdr[selected_statistics$pathway == "GOBP_PROTON_TRANSMEMBRANE_TRANSPORT"]),
          x = 0.02, y = 0.024, just = "left", gp = gpar(fontfamily = plot_font, fontsize = 6.5))
dev.off()

print(table(sample_metadata$condition))
print(data.frame(input_features = nrow(raw_counts), unique_symbols = nrow(count_matrix),
                 filtered_features = nrow(filtered_counts), ranked_genes = length(ranks),
                 tested_gene_sets = nrow(gsea), expanded_gene_sets = nrow(expanded_gsea)))
print(selected_statistics[, c("pathway", "NES", "pval", "padj", "expanded_fdr")], row.names = FALSE)
