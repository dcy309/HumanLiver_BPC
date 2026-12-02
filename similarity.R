# Run from the project root in a fresh R session.
# Required: Seurat, SeuratObject, Matrix, ggplot2, and grid.
# Verified with Seurat 5.5.1, SeuratObject 5.4.0, Matrix 1.7-3, and ggplot2 4.0.3.
# Optional: Cairo 1.7.0 for exact page dimensions and Arial rendering.

# 1. Load packages
library(Seurat)
library(Matrix)
library(ggplot2)
library(grid)

# 2. Set paths
object_file <- 'input/scRNA_rpca_es_clean.rds'
panel_file <- 'input/tissue_marker_panel.csv'
output_dir <- 'results'
stopifnot(all(file.exists(c(object_file, panel_file))))
dir.create(output_dir, showWarnings = FALSE)

# 3. Read inputs
obj <- readRDS(object_file)
panel <- read.csv(panel_file, stringsAsFactors = FALSE)
md <- obj[[]]
stopifnot(all(c('dataset', 'identity_refined', 'Patient.ID') %in% names(md)),
          all(c('gene', 'display_group', 'panel_order') %in% names(panel)),
          'integrated' %in% Assays(obj),
          'data' %in% Layers(obj[['integrated']]),
          identical(rownames(md), colnames(obj)))
integrated <- LayerData(obj[['integrated']], layer = 'data')
stopifnot(identical(colnames(integrated), rownames(md)))

# 4. Define groups, the fixed gene set, and parameters
group_order <- c('Hepatocytes', 'BPC in vivo', 'BPC in vitro', 'Cholangiocytes')
tissue_groups <- group_order[c(1, 2, 4)]
minimum_donor_cells <- 20L
panel <- panel[order(panel$panel_order), ]
panel_genes <- panel$gene
stopifnot(!anyDuplicated(panel_genes),
          all(panel_genes %in% rownames(integrated)),
          identical(panel$panel_order, seq_len(nrow(panel))),
          setequal(panel$display_group,
                   c('Hepatocytes', 'Tissue dual-lineage cells', 'Cholangiocytes')))

# This custom 60-gene panel is a fixed upstream input, not a database signature.
# Its source is make_restricted_similarity_heatmap.R and the original tissue markers.
# Upstream: shared RNA/SCT/integrated features, adjusted P < 0.05,
# log2FC > 0.5, detection >= 0.15, and the original nuisance-gene exclusions.
# Tissue-only RNA means required a positive target-vs-other effect in >=4/5 donors.
# Ranking used donor consistency, median donor effect, then marker log2FC;
# 20 genes per tissue identity were retained. No marker re-selection occurs here.
# The integrated/data layer is the existing batch-corrected SCT residual space.
# No additional normalization, scaling, model, contrast, P value, or FDR is used.
# Means and Spearman correlations are deterministic; no random seed is required.

# 5. Select cells and process data
cell_group <- rep(NA_character_, nrow(md))
cell_group[md$dataset == 'Tissue' & md$identity_refined == 'Hepatocyte'] <- group_order[1]
cell_group[md$dataset == 'Tissue' & md$identity_refined == 'Biphenotypic'] <- group_order[2]
cell_group[md$dataset == 'BPCGM' & md$identity_refined == 'BPCGM_Bipotent'] <- group_order[3]
cell_group[md$dataset == 'Tissue' & md$identity_refined == 'Cholangiocyte'] <- group_order[4]
keep <- !is.na(cell_group)
cells_use <- rownames(md)[keep]
cell_group <- factor(cell_group[keep], levels = group_order)
donor <- as.character(md$Patient.ID[keep])
expression <- integrated[panel_genes, cells_use, drop = FALSE]
group_counts <- table(cell_group)
stopifnot(setequal(as.character(unique(cell_group)), group_order),
          identical(colnames(expression), cells_use),
          identical(rownames(expression), panel_genes),
          identical(as.integer(group_counts), c(13232L, 4245L, 6668L, 2439L)),
          sum(md$dataset == 'BPCGM' &
                md$identity_refined == 'BPCGM_Submature hepatocyte') == 2056L)
print(group_counts)
print(table(donor, cell_group))
cat('Integrated features before panel restriction:', nrow(integrated), '\n')
cat('Fixed panel features:', nrow(expression), '\n')

profiles <- matrix(NA_real_, nrow = length(panel_genes), ncol = length(group_order),
                   dimnames = list(panel_genes, group_order))
profiles[, group_order[3]] <- Matrix::rowMeans(
  expression[, cell_group == group_order[3], drop = FALSE]
)
tissue_donors <- sort(unique(donor[cell_group != group_order[3]]))
for (group in tissue_groups) {
  donor_profiles <- matrix(NA_real_, nrow = length(panel_genes),
                           ncol = length(tissue_donors),
                           dimnames = list(panel_genes, tissue_donors))
  eligible <- logical(length(tissue_donors))
  for (i in seq_along(tissue_donors)) {
    idx <- which(cell_group == group & donor == tissue_donors[i])
    if (length(idx) < minimum_donor_cells) next
    donor_profiles[, i] <- Matrix::rowMeans(expression[, idx, drop = FALSE])
    eligible[i] <- TRUE
  }
  profiles[, group] <- rowMeans(donor_profiles[, eligible, drop = FALSE])
}

# 6. Calculate descriptive similarity
similarity <- cor(profiles, method = 'spearman', use = 'pairwise.complete.obs')
print(round(similarity, 6))

# 7. Prepare plotting data
plot_df <- as.data.frame(as.table(similarity), stringsAsFactors = FALSE)
names(plot_df) <- c('row_group', 'column_group', 'rho')
plot_df$column_group <- factor(plot_df$column_group, levels = group_order)
plot_df$row_group <- factor(plot_df$row_group, levels = rev(group_order))
plot_df$is_focus <-
  (plot_df$row_group == group_order[2] & plot_df$column_group == group_order[3]) |
  (plot_df$row_group == group_order[3] & plot_df$column_group == group_order[2])
display_labels <- c('Hepatocytes' = 'Hepatocytes\nin vivo',
                    'BPC in vivo' = 'BPC in vivo',
                    'BPC in vitro' = 'BPC in vitro',
                    'Cholangiocytes' = 'Cholangiocytes\nin vivo')
# Labels follow the original identities; the supplied screenshot swapped the BPC labels.

# 8. Plot
use_cairo_pdf <- requireNamespace('Cairo', quietly = TRUE)
plot_font <- if (use_cairo_pdf) 'Arial' else 'Helvetica'
# Cairo 1.7.0 adds 0.5 pt; this compensation emits actual 8 pt text.
plot_size <- if (use_cairo_pdf) 8 - 0.5 else 8
p <- ggplot(plot_df, aes(column_group, row_group, fill = rho)) +
  geom_tile(color = 'white', linewidth = 0.3) +
  geom_tile(data = plot_df[plot_df$is_focus, ],
            fill = NA, color = '#1D2328', linewidth = 0.3) +
  geom_text(aes(label = sprintf('%.3f', rho),
                fontface = ifelse(is_focus, 'bold', 'plain'),
                color = is_focus),
            family = plot_font, size = plot_size / .pt, show.legend = FALSE) +
  scale_color_manual(values = c('FALSE' = '#182026', 'TRUE' = 'white'), guide = 'none') +
  scale_fill_gradient2(low = '#2166AC', mid = '#F7F7F7', high = '#B2182B',
                       midpoint = 0, limits = c(-1, 1), breaks = c(-1, 0, 1),
                       name = 'Spearman rho') +
  scale_x_discrete(labels = display_labels, expand = c(0, 0)) +
  scale_y_discrete(labels = display_labels, expand = c(0, 0)) +
  coord_equal() +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = plot_size, base_family = plot_font) +
  theme(panel.grid = element_blank(),
        axis.text = element_text(size = plot_size, color = 'black'),
        axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
        legend.position = 'bottom', legend.title = element_text(size = plot_size),
        legend.text = element_text(size = plot_size),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, 'mm'),
        plot.margin = margin(4, 4, 4, 4)) +
  guides(fill = guide_colorbar(direction = 'horizontal', title.position = 'top',
                                barwidth = unit(28, 'mm'), barheight = unit(2.5, 'mm')))
pdf_file <- file.path(output_dir, 'similarity.pdf')
if (use_cairo_pdf) {
  ggsave(pdf_file, p, width = 110, height = 80, units = 'mm',
         device = Cairo::CairoPDF, family = plot_font, bg = 'white')
} else {
  ggsave(pdf_file, p, width = 110, height = 80, units = 'mm',
         device = grDevices::pdf, family = plot_font, useDingbats = FALSE, bg = 'white')
}

# 9. Save necessary results
write.csv(similarity, file.path(output_dir, 'similarity.csv'))
write.csv(data.frame(gene = rownames(profiles), profiles, check.names = FALSE),
          file.path(output_dir, 'group_profiles.csv'), row.names = FALSE)
