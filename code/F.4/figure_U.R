# Required packages: Seurat, ggplot2, patchwork.
library(Seurat)
library(ggplot2)
library(patchwork)

# Run this script with UV_submission as the working directory.
input_file <- 'data/dhep_tissue_sct_rpca.rds'
output_dir <- 'results'
if (!file.exists(input_file)) stop('Missing input: ', input_file)
dir.create(output_dir, showWarnings = FALSE)

object <- readRDS(input_file)
metadata <- object[[]]

# The supplied RDS is the fixed upstream SCT-RPCA integration.
# Tissue: CL103, CL104, CL16, CL17 and CL18; end-stage tissue.
# Culture: all 3,610 harmonized HepDiff cells; no cultured BPCGM cells.
# Upstream SCT: v2, nb_offset, ncells=5000, variable.features.n=3000,
# seed.use=1448145. RPCA: 1,100 candidate features, 1,082 retained,
# dims=1:20, k.anchor=6; IntegrateData k.weight=50, tissue merged first.
# PCA: 25 PCs, seed=42. Stored UMAP: PC1:10, n.neighbors=15,
# min.dist=0.3, cosine, uwot, seed=123. No integration is refitted here.
group_field <- 'identity_plot'
group_order <- c(
  'Hepatocytes', 'Biphenotypic cells in vivo', 'Cholangiocytes', 'dHep'
)
group_colors <- c(
  'Hepatocytes' = '#1F4E79',
  'Biphenotypic cells in vivo' = '#7651A1',
  'Cholangiocytes' = '#F28E2B',
  'dHep' = '#D1495B'
)
reduction_name <- 'umap.rpca.multisample'
seed <- 20261026L

if (!all(c(group_field, 'dataset', 'integration_sample') %in% colnames(metadata))) {
  stop('Required metadata fields are missing.')
}
if (!reduction_name %in% Reductions(object)) stop('Required UMAP reduction is missing.')
groups <- as.character(metadata[[group_field]])
if (anyNA(groups) || !setequal(unique(groups), group_order)) stop('Unexpected groups.')
if (!setequal(unique(as.character(metadata$dataset)), c('Tissue', 'HepDiff'))) {
  stop('Expected tissue and HepDiff cells only.')
}
if (!all((groups == 'dHep') == (metadata$dataset == 'HepDiff'))) {
  stop('Cell identity and experimental source disagree.')
}
coordinates <- Embeddings(object, reduction = reduction_name)[, 1:2, drop = FALSE]
if (!identical(rownames(metadata), colnames(object)) ||
    !identical(rownames(coordinates), colnames(object))) {
  stop('Cell order differs between metadata and UMAP.')
}

# Keep every cell and the stored coordinates; no expression processing.
# No gene set, statistical model, contrast, P value or multiple testing.
plot_data <- data.frame(
  cell = colnames(object),
  UMAP1 = coordinates[, 1],
  UMAP2 = coordinates[, 2],
  group = groups,
  sample = as.character(metadata$integration_sample),
  dataset = as.character(metadata$dataset)
)
print(table(factor(groups, levels = group_order)))
print(table(plot_data$sample, factor(groups, levels = group_order)))
set.seed(seed)
plot_data <- plot_data[sample(nrow(plot_data)), ]
x_limits <- range(plot_data$UMAP1)
y_limits <- range(plot_data$UMAP2)
tissue_groups <- group_order[1:3]
tissue_count <- sum(groups != 'dHep')
culture_count <- sum(groups == 'dHep')

plot_theme <- theme_classic(base_family = 'sans', base_size = 8) +
  theme(
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 8, colour = '#485460'),
    axis.ticks = element_line(linewidth = 0.25),
    axis.line = element_line(linewidth = 0.3, colour = '#76818A'),
    plot.title = element_text(size = 8, face = 'bold', margin = margin(b = 5)),
    plot.subtitle = element_text(size = 8, colour = '#53616C', margin = margin(b = 5)),
    legend.position = 'bottom',
    legend.title = element_blank(),
    legend.text = element_text(size = 8),
    legend.key.height = grid::unit(3.7, 'mm'),
    legend.key.width = grid::unit(3.5, 'mm'),
    plot.margin = margin(5, 7, 5, 5)
  )

# Vector points retain the original size, opacity, order and coordinates.
tissue_plot <- ggplot() +
  geom_point(
    data = plot_data[plot_data$group == 'dHep', ], aes(UMAP1, UMAP2),
    colour = '#DCE1E5', size = 0.22, alpha = 0.65, shape = 16, stroke = 0
  ) +
  geom_point(
    data = plot_data[plot_data$group %in% tissue_groups, ],
    aes(UMAP1, UMAP2, colour = group),
    size = 0.25, alpha = 0.82, shape = 16, stroke = 0
  ) +
  scale_colour_manual(values = group_colors, breaks = tissue_groups, name = NULL) +
  coord_equal(xlim = x_limits, ylim = y_limits) +
  labs(
    x = 'UMAP 1', y = 'UMAP 2', title = 'Tissue identities',
    subtitle = sprintf('%s tissue cells; dHep in gray', format(tissue_count, big.mark = ','))
  ) +
  plot_theme +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.5, alpha = 1)))

culture_plot <- ggplot() +
  geom_point(
    data = plot_data[plot_data$group != 'dHep', ], aes(UMAP1, UMAP2),
    colour = '#DCE1E5', size = 0.22, alpha = 0.65, shape = 16, stroke = 0
  ) +
  geom_point(
    data = plot_data[plot_data$group == 'dHep', ], aes(UMAP1, UMAP2, colour = group),
    size = 0.25, alpha = 0.82, shape = 16, stroke = 0
  ) +
  scale_colour_manual(values = group_colors, breaks = 'dHep', name = NULL) +
  coord_equal(xlim = x_limits, ylim = y_limits) +
  labs(
    x = 'UMAP 1', y = 'UMAP 2', title = 'dHep positions',
    subtitle = sprintf('All %s dHep cells; tissue in gray', format(culture_count, big.mark = ','))
  ) +
  plot_theme +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.5, alpha = 1)))

figure_u <- (tissue_plot | culture_plot) +
  plot_annotation(
    title = 'Joint SCT-RPCA embedding',
    caption = paste0(
      'Same coordinates and axis limits; all ', format(nrow(plot_data), big.mark = ','),
      ' cells retained. Gray indicates non-highlighted cells.\n',
      'UMAP geometry alone does not establish distinct cell states or homogeneity.'
    ),
    theme = theme(
      plot.title = element_text(family = 'sans', size = 8, face = 'bold'),
      plot.caption = element_text(
        family = 'sans', size = 8, hjust = 0, colour = '#53616C', lineheight = 1.15
      ),
      plot.margin = margin(7, 7, 7, 7)
    )
  )

ggsave(
  file.path(output_dir, 'U_dHep_tissue_mapping_clarified.pdf'), figure_u,
  width = 8.1, height = 4.45, device = grDevices::pdf, family = 'sans', bg = 'white'
)
