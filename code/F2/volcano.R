# Run from the directory containing this script in a fresh R session.
# Required packages: Seurat, Matrix, presto, ggplot2, ggrepel, and scales.
# Verified with Seurat 5.5.1, SeuratObject 5.4.0, Matrix 1.7-3,
# presto 1.0.0, ggplot2 4.0.3, ggrepel 0.9.8, and scales 1.4.0.
# Optional: Cairo 1.7.0 preserves the exact PDF page dimensions and Arial fonts.
# The annotated, integrated object and frozen cell states are upstream inputs.

# 1. Load packages
library(Seurat)
library(Matrix)
library(presto)
library(ggplot2)
library(ggrepel)
library(scales)

# 2. Set paths
object_file <- 'input/scRNA_rpca_es_clean.rds'
state_file <- 'input/culture_cell_states.csv'
pathway_file <- 'input/pathway_gene_sets.csv'
output_dir <- 'results'
stopifnot(all(file.exists(c(object_file, state_file, pathway_file))))
dir.create(output_dir, showWarnings = FALSE)

# 3. Read inputs
obj <- readRDS(object_file)
states <- read.csv(state_file, stringsAsFactors = FALSE)
pathway_table <- read.csv(pathway_file, stringsAsFactors = FALSE)
md <- obj[[]]
stopifnot(all(c('dataset', 'identity_refined', 'Patient.ID') %in% names(md)),
          all(c('cell', 'final_state') %in% names(states)),
          all(c('pathway', 'gene', 'used_for_score') %in% names(pathway_table)),
          all(c('counts', 'data') %in% Layers(obj[['RNA']])),
          identical(rownames(md), colnames(obj)))

# 4. Define groups, gene sets, and parameters
# Frozen culture-state annotation defines the 6,546-cell progenitor-like subset.
vitro_cells <- states$cell[states$final_state == 'Progenitor-like bipotent cells']
hep_cells <- rownames(md)[md$dataset == 'Tissue' & md$identity_refined == 'Hepatocyte']
stopifnot(all(vitro_cells %in% colnames(obj)), !anyDuplicated(vitro_cells),
          all(md[vitro_cells, 'dataset'] == 'BPCGM'),
          length(vitro_cells) == 6546L, length(hep_cells) == 13232L,
          !length(intersect(vitro_cells, hep_cells)))
group_order <- c('Hepatocytes in vivo', 'Biphenotypic cells in vitro')
pathway_order <- c('IL6-JAK-STAT3', 'YAP-TAZ-TEAD', 'PI3K-AKT-mTOR')

# Frozen MSigDB memberships used in the original analysis; release not recorded.
# M5897: HALLMARK_IL6_JAK_STAT3_SIGNALING.
# M2871: CORDENONSI_YAP_CONSERVED_SIGNATURE, with the original exclusions below.
# M5923: HALLMARK_PI3K_AKT_MTOR_SIGNALING.
# YAP exclusions: STMN1, TOP2A, BIRC5, TK1, CDC20, HMMR, DUT, CENPF, SHCBP1, ECT2.
# used_for_score preserves the original RNA/SCT feature intersection.
pathway_table <- pathway_table[pathway_table$used_for_score, c('pathway', 'gene')]
stopifnot(setequal(unique(pathway_table$pathway), pathway_order),
          all(pathway_table$gene %in% rownames(obj[['RNA']])) )

analysis_seed <- 20260930L
label_seed <- 20261001L
min_detected <- 0.01
lfc_cut <- 1
detect_cut <- 0.15
donor_cut <- 4L
labels_per_pathway <- 5L

# Preserve the original label priority; these are not all specific activity markers.
label_priority <- list(
  'IL6-JAK-STAT3' = c('SOCS3', 'CXCL3', 'IRF1', 'IRF9', 'CD44', 'CD9',
                    'IFNGR1', 'TNFRSF12A', 'TNFRSF1A', 'HAX1'),
  'YAP-TAZ-TEAD' = c('CCN1', 'CCN2', 'ANKRD1', 'FSCN1', 'AMOTL2', 'FSTL1',
                   'AXL', 'THBS1', 'FGF2', 'TGFB2'),
  'PI3K-AKT-mTOR' = c('RAC1', 'CFL1', 'PFN1', 'CDK4', 'CDKN1B', 'YWHAB',
                    'CALR', 'CSNK2B', 'PPP1CA', 'ARPC3')
)
set.seed(analysis_seed)

# 5. Process data
cells_use <- c(hep_cells, vitro_cells)
obj_de <- subset(obj, cells = cells_use)
obj_de$comparison_group <- factor(
  ifelse(colnames(obj_de) %in% vitro_cells, group_order[2], group_order[1]),
  levels = group_order
)
DefaultAssay(obj_de) <- 'RNA'
Idents(obj_de) <- 'comparison_group'
counts <- LayerData(obj_de, assay = 'RNA', layer = 'counts')
rna_data <- LayerData(obj_de, assay = 'RNA', layer = 'data')
stopifnot(identical(colnames(counts), colnames(obj_de)),
          identical(colnames(rna_data), colnames(obj_de)),
          identical(rownames(counts), rownames(rna_data)),
          all(counts@x >= 0), all(counts@x == round(counts@x)),
          setequal(levels(Idents(obj_de)), group_order))

# Use stored log1p-normalized RNA data unchanged (library size scaled to 10,000).
# Do not re-normalize or use corrected integrated/SCT expression for this contrast.
print(table(obj_de$comparison_group))
print(table(obj_de$Patient.ID, obj_de$comparison_group))

# 6. Differential expression
# Cell-wise Wilcoxon test: no regression formula or covariate adjustment.
# Positive log2FC means higher in cultured progenitor-like biphenotypic cells.
# Specify the RNA normalization method independently of integration history.
# Presto is the Wilcoxon backend used by the original Seurat analysis.
# log2FC = log2((sum(expm1(data_vitro)) + 1)/n_vitro) -
#          log2((sum(expm1(data_hep)) + 1)/n_hep).
de <- FindMarkers(
  obj_de[['RNA']],
  cells.1 = vitro_cells, cells.2 = hep_cells,
  slot = 'data', norm.method = 'LogNormalize', test.use = 'wilcox',
  logfc.threshold = 0, min.pct = min_detected,
  min.diff.pct = -Inf, only.pos = FALSE,
  min.cells.feature = 3, min.cells.group = 3,
  max.cells.per.ident = Inf, random.seed = 1,
  pseudocount.use = 1, base = 2, verbose = TRUE
)
de$gene <- rownames(de)
rownames(de) <- NULL
de$FDR <- p.adjust(de$p_val, method = 'BH')
de <- de[order(de$avg_log2FC, decreasing = TRUE), ]
# Seurat p_val_adj is Bonferroni-adjusted; FDR is BH over the tested genes.
cat('RNA features before filtering:', nrow(rna_data), '\n')
cat('Genes tested:', nrow(de), '\n')

# Donor agreement compares means of stored log-expression, as in the original.
tissue_donors <- sort(unique(as.character(md[hep_cells, 'Patient.ID'])))
stopifnot(length(tissue_donors) == 5L, !anyNA(tissue_donors))
mean_vitro <- Matrix::rowMeans(rna_data[, vitro_cells, drop = FALSE])
donor_means <- matrix(NA_real_, nrow = nrow(rna_data), ncol = length(tissue_donors),
                      dimnames = list(rownames(rna_data), tissue_donors))
for (donor in tissue_donors) {
  donor_cells <- hep_cells[md[hep_cells, 'Patient.ID'] == donor]
  donor_means[, donor] <- Matrix::rowMeans(rna_data[, donor_cells, drop = FALSE])
}
de$in_vitro_mean_logexpr <- mean_vitro[de$gene]
de$hepatocyte_mean_logexpr <- Matrix::rowMeans(rna_data[, hep_cells, drop = FALSE])[de$gene]
donor_delta <- de$in_vitro_mean_logexpr - donor_means[de$gene, , drop = FALSE]
de$tissue_donors_lower_than_in_vitro <- rowSums(donor_delta > 0)
de$total_tissue_donors <- length(tissue_donors)
for (donor in tissue_donors) {
  de[[paste0('hepatocyte_mean_logexpr_', donor)]] <- donor_means[de$gene, donor]
}

# 7. Prepare plotting data
de$pathways <- ''
for (pathway in pathway_order) {
  members <- pathway_table$gene[pathway_table$pathway == pathway]
  idx <- de$gene %in% members
  de$pathways[idx] <- ifelse(nzchar(de$pathways[idx]),
                           paste(de$pathways[idx], pathway, sep = '; '), pathway)
}
# pct.1 and pct.2 retain Seurat's original three-decimal rounding.
de$delta_detected <- de$pct.1 - de$pct.2
de$abs_delta_detected <- abs(de$delta_detected)
large_up <- de$avg_log2FC >= lfc_cut & de$delta_detected >= detect_cut &
  de$tissue_donors_lower_than_in_vitro >= donor_cut
large_down <- de$avg_log2FC <= -lfc_cut & de$delta_detected <= -detect_cut &
  de$tissue_donors_lower_than_in_vitro <= length(tissue_donors) - donor_cut
de$large_higher_in_vitro <- large_up
de$large_higher_in_hepatocytes <- large_down
# Preserve the original effect-size gates; P values do not determine plot colours.
effect_levels <- c('Below effect/agreement thresholds', 'Higher in hepatocytes', 'Higher in vitro')
de$effect_class <- effect_levels[1]
de$effect_class[large_down] <- effect_levels[2]
de$effect_class[large_up] <- effect_levels[3]
de$effect_class <- factor(de$effect_class, levels = effect_levels)
de$pathway_highlight <- NA_character_
pathway_up <- large_up & nzchar(de$pathways)
de$pathway_highlight[pathway_up] <- ifelse(
  grepl(';', de$pathways[pathway_up], fixed = TRUE),
  'Shared pathway gene', de$pathways[pathway_up]
)

# Keep the original priority, then fill by detection difference and fold change.
label_rows <- integer(0)
for (pathway in pathway_order) {
  candidates <- which(large_up & grepl(pathway, de$pathways, fixed = TRUE))
  preferred <- candidates[match(label_priority[[pathway]], de$gene[candidates], nomatch = 0L)]
  preferred <- head(preferred, labels_per_pathway)
  remaining <- setdiff(candidates, preferred)
  remaining <- remaining[order(de$abs_delta_detected[remaining],
                               abs(de$avg_log2FC[remaining]), decreasing = TRUE)]
  label_rows <- c(preferred, head(remaining, labels_per_pathway - length(preferred)), label_rows)
}
de$label <- ''
de$label[unique(label_rows)] <- de$gene[unique(label_rows)]
de <- de[order(de$avg_log2FC, decreasing = TRUE), ]
plot_df <- de
plot_df$pathway_highlight <- factor(plot_df$pathway_highlight,
                                   levels = c(pathway_order, 'Shared pathway gene'))
pathway_summary <- data.frame(pathway = pathway_order, tested = 0L, higher_in_vitro = 0L)
for (i in seq_along(pathway_order)) {
  idx <- grepl(pathway_order[i], de$pathways, fixed = TRUE)
  pathway_summary$tested[i] <- sum(idx)
  pathway_summary$higher_in_vitro[i] <- sum(idx & de$large_higher_in_vitro)
}
print(pathway_summary)
print(de[nzchar(de$label), c('gene', 'avg_log2FC', 'pct.1', 'pct.2', 'FDR', 'pathways')])

# 8. Plot
base_colors <- setNames(c('#C9CED4', '#4C78A8', '#D65F5F'), effect_levels)
effect_labels <- c('Below thresholds', 'Higher in\nhepatocytes', 'Higher in BPC')
path_colors <- c('IL6-JAK-STAT3' = '#7B2CBF', 'YAP-TAZ-TEAD' = '#009E73',
                 'PI3K-AKT-mTOR' = '#E69F00', 'Shared pathway gene' = '#C23B53')
legend_labels <- c(setNames(paste0(pathway_order, ' (', pathway_summary$higher_in_vitro, ')'),
                            pathway_order), 'Shared pathway gene' = 'Shared by >1 set')
# Arial is used where Cairo is available; the portable PDF fallback is Helvetica.
plot_font <- if (capabilities('cairo')) 'Arial' else 'Helvetica'
use_cairo_pdf <- requireNamespace('Cairo', quietly = TRUE)
# Cairo 1.7.0 adds 0.5 pt to PDF text; compensate to emit actual 8 pt glyphs.
plot_size <- if (use_cairo_pdf) 8 - 0.5 else 8
set.seed(label_seed)
p <- ggplot(plot_df, aes(avg_log2FC, abs_delta_detected)) +
  geom_point(aes(color = effect_class), size = 0.2, alpha = 0.52, stroke = 0) +
  geom_point(data = plot_df[!is.na(plot_df$pathway_highlight), ],
             aes(fill = pathway_highlight), shape = 21, color = 'white',
             stroke = 0.15, size = 0.9, alpha = 0.98) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), color = '#666666',
             linetype = 'dashed', linewidth = 0.3) +
  geom_hline(yintercept = detect_cut, color = '#666666',
             linetype = 'dashed', linewidth = 0.3) +
  geom_label_repel(data = plot_df[nzchar(plot_df$label), ],
                   aes(label = label, color = pathway_highlight),
                   size = plot_size / .pt, family = plot_font, fontface = 'italic',
                   fill = alpha('white', 0.94), linewidth = 0.12,
                   label.padding = grid::unit(0.03, 'lines'),
                   box.padding = 0.08, point.padding = 0.06,
                   min.segment.length = 0, segment.color = '#777777',
                   segment.size = 0.2, max.overlaps = Inf,
                   force = 1.5, force_pull = 0.1,
                   seed = label_seed, max.time = Inf, max.iter = 100000,
                   show.legend = FALSE) +
  scale_color_manual(values = c(base_colors, path_colors), breaks = effect_levels,
                     labels = effect_labels, name = NULL) +
  scale_fill_manual(values = path_colors, labels = legend_labels, name = NULL, drop = TRUE) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.2),
                     labels = label_percent(accuracy = 1),
                     expand = expansion(mult = c(0.01, 0.02))) +
  scale_x_continuous(expand = expansion(mult = c(0.04, 0.09))) +
  labs(x = 'Average log2 fold change\n(in BPC / hepatocytes)',
       y = 'Absolute difference in\nexpressing-cell fraction') +
  guides(color = guide_legend(override.aes = list(size = 0.9, alpha = 1), ncol = 1, order = 1),
         fill = guide_legend(override.aes = list(size = 1, shape = 21), ncol = 1, order = 2)) +
  theme_classic(base_size = plot_size, base_family = plot_font) +
  theme(text = element_text(size = plot_size, color = 'black'),
        axis.title = element_text(size = plot_size, lineheight = 0.95),
        axis.title.x = element_text(margin = margin(t = 2)),
        axis.title.y = element_text(margin = margin(r = 2)),
        axis.text = element_text(size = plot_size, color = 'black', margin = margin(1, 1, 1, 1)),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        axis.ticks.length = grid::unit(1, 'mm'),
        legend.position = 'bottom', legend.box = 'horizontal', legend.location = 'plot',
        legend.text = element_text(size = plot_size, lineheight = 0.95, margin = margin(0, 0, 0, 0)),
        legend.key.height = grid::unit(2.8, 'mm'),
        legend.key.width = grid::unit(1.5, 'mm'),
        legend.key.spacing.y = grid::unit(0, 'mm'),
        legend.spacing.x = grid::unit(1, 'pt'),
        legend.spacing.y = grid::unit(0, 'mm'),
        legend.box.spacing = grid::unit(1, 'mm'),
        legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(2, 2, 1, 1))

pdf_file <- file.path(output_dir, 'effect_size.pdf')
if (use_cairo_pdf) {
  ggsave(pdf_file, p, width = 80, height = 55, units = 'mm',
         device = Cairo::CairoPDF, family = plot_font, bg = 'white')
} else if (capabilities('cairo')) {
  ggsave(pdf_file, p, width = 80, height = 55, units = 'mm',
         device = grDevices::cairo_pdf, family = plot_font, bg = 'white')
} else {
  ggsave(pdf_file, p, width = 80, height = 55, units = 'mm',
         device = grDevices::pdf, family = plot_font, useDingbats = FALSE, bg = 'white')
}

# 9. Save the complete statistics and plotting fields
write.csv(de, file.path(output_dir, 'differential_expression.csv'), row.names = FALSE)
