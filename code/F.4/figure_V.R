# Required packages: Seurat, Matrix, ggplot2.
library(Seurat)
library(Matrix)
library(ggplot2)

# Run this script with UV_submission as the working directory.
input_file <- 'data/dhep_tissue_sct_rpca.rds'
output_dir <- 'results'
if (!file.exists(input_file)) stop('Missing input: ', input_file)
dir.create(output_dir, showWarnings = FALSE)

object <- readRDS(input_file)
metadata <- object[[]]

# Fixed upstream SCT-RPCA object shared with figure_U.R; all cells retained.
# Grouping uses experimental source and the supplied tissue annotations.
# Integrated features were selected upstream: 1,100 candidates, 1,082 retained.
# The feature universe is exactly every row of integrated/data in this RDS.
# No additional gene set, database or feature filter is used here.
group_field <- 'identity_plot'
group_order <- c(
  'Hepatocytes', 'dHep', 'Biphenotypic cells in vivo', 'Cholangiocytes'
)
assay_name <- 'integrated'
layer_name <- 'data'
seed <- 123L
set.seed(seed)

if (!all(c(group_field, 'dataset', 'integration_sample') %in% colnames(metadata))) {
  stop('Required metadata fields are missing.')
}
if (!assay_name %in% Assays(object)) stop('Integrated assay is missing.')
if (!layer_name %in% Layers(object[[assay_name]])) stop('Integrated data layer is missing.')
groups <- as.character(metadata[[group_field]])
if (anyNA(groups) || !setequal(unique(groups), group_order)) stop('Unexpected groups.')
if (!setequal(unique(as.character(metadata$dataset)), c('Tissue', 'HepDiff'))) {
  stop('Expected tissue and HepDiff cells only.')
}
if (!all((groups == 'dHep') == (metadata$dataset == 'HepDiff'))) {
  stop('Cell identity and experimental source disagree.')
}
integrated_data <- LayerData(object, assay = assay_name, layer = layer_name)
if (!identical(rownames(metadata), colnames(object)) ||
    !identical(colnames(integrated_data), colnames(object))) {
  stop('Cell order differs between metadata and integrated data.')
}

# Integrated/data contains corrected SCT residual patterns.
# Use stored values directly: no exponentiation or further normalization.
print(table(factor(groups, levels = group_order)))
cat('Features before additional filtering:', nrow(integrated_data), '\n')
cat('Features used:', nrow(integrated_data), '\n')
group_profiles <- matrix(
  NA_real_, nrow = nrow(integrated_data), ncol = length(group_order),
  dimnames = list(rownames(integrated_data), group_order)
)
for (group in group_order) {
  group_profiles[, group] <- Matrix::rowMeans(
    integrated_data[, groups == group, drop = FALSE]
  )
}

# Cell-weighted arithmetic means, then Spearman correlation across genes.
# No regression formula, directional contrast, P value or multiple testing.
similarity <- stats::cor(group_profiles, method = 'spearman')
print(similarity)

plot_data <- expand.grid(row = group_order, col = group_order, stringsAsFactors = FALSE)
plot_data$r <- similarity[cbind(
  match(plot_data$row, group_order), match(plot_data$col, group_order)
)]
plot_data$row <- factor(plot_data$row, levels = rev(group_order))
plot_data$col <- factor(plot_data$col, levels = group_order)
axis_labels <- as.expression(list(
  quote('Hepatocytes'),
  quote(bold('dHep')),
  quote(atop('Biphenotypic cells', 'in vivo')),
  quote('Cholangiocytes')
))
names(axis_labels) <- group_order

figure_v <- ggplot(plot_data, aes(col, row, fill = r)) +
  geom_tile(colour = 'white', linewidth = 0.45) +
  geom_text(
    aes(label = sprintf('%.2f', r), colour = abs(r) >= 0.50),
    size = 8 / ggplot2::.pt, family = 'sans', fontface = 'bold'
  ) +
  scale_colour_manual(values = c('FALSE' = '#20242A', 'TRUE' = 'white'), guide = 'none') +
  scale_fill_gradient2(
    low = '#2166AC', mid = '#F7F7F7', high = '#B2182B',
    midpoint = 0, limits = c(-1, 1), breaks = c(-1, -0.5, 0, 0.5, 1),
    name = 'Spearman r'
  ) +
  scale_x_discrete(labels = axis_labels[group_order], expand = c(0, 0)) +
  scale_y_discrete(labels = axis_labels[rev(group_order)], expand = c(0, 0)) +
  coord_equal(clip = 'off') +
  labs(title = 'Integrated expression', x = NULL, y = NULL) +
  theme_minimal(base_size = 8, base_family = 'sans') +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(size = 8, colour = '#20242A'),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, margin = margin(t = 4)),
    axis.text.y = element_text(margin = margin(r = 4)),
    axis.ticks = element_blank(),
    plot.title = element_text(face = 'bold', size = 8),
    legend.position = 'top',
    legend.direction = 'horizontal',
    legend.justification = 'right',
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 8),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = grid::unit(1, 'mm'),
    plot.margin = margin(5, 7, 5, 5)
  ) +
  guides(fill = guide_colourbar(
    direction = 'horizontal', title.position = 'top', title.hjust = 0.5,
    barwidth = grid::unit(27, 'mm'), barheight = grid::unit(2.3, 'mm')
  ))

ggsave(
  file.path(output_dir, 'V_dHep_tissue_similarity.pdf'), figure_v,
  width = 4.2, height = 4.1, device = grDevices::pdf, family = 'sans', bg = 'white'
)
write.csv(similarity, file.path(output_dir, 'V_similarity.csv'))
