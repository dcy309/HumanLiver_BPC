# Required packages: Matrix, UCell, BiocParallel, monocle3,
# SingleCellExperiment, igraph, rhdf5, ggplot2, patchwork and splines.
# Tested with R 4.4.2, monocle3 1.3.7, igraph 2.1.4, UCell 2.8.0,
# Matrix 1.7.3, rhdf5 2.48.0, ggplot2 3.5.2 and patchwork 1.3.1.
library(Matrix)
library(UCell)
library(BiocParallel)
library(monocle3)
library(SingleCellExperiment)
library(igraph)
library(rhdf5)
library(ggplot2)
library(patchwork)
library(splines)

# Run with the extracted SCENIC_submission folder as the working directory.
rna_file <- 'data/culture_rna_umap.rds'
scenic_file <- 'data/scenic.loom'
gene_set_file <- 'data/root_cycle_gene_sets.csv'
output_dir <- 'results'
if (!all(file.exists(c(rna_file, scenic_file, gene_set_file)))) stop('A required input file is missing.')
dir.create(output_dir, showWarnings = FALSE)

input <- readRDS(rna_file)
counts <- input$counts
metadata <- input$metadata
umap <- input$umap
gene_set_table <- read.csv(gene_set_file, stringsAsFactors = FALSE)
loom_cells <- as.vector(rhdf5::h5read(scenic_file, 'col_attrs/CellID'))
loom_genes <- as.vector(rhdf5::h5read(scenic_file, 'row_attrs/Gene'))
auc <- as.matrix(rhdf5::h5read(scenic_file, 'col_attrs/RegulonsAUC'))
rownames(auc) <- loom_cells
membership <- as.matrix(rhdf5::h5read(scenic_file, 'row_attrs/Regulons'))
rownames(membership) <- loom_genes
rm(input)

# RNA/counts and the saved umap_rpca coordinates are the upstream input.
# SCENIC network inference and AUCell scoring are supplied in the original loom.
# The same raw AUC values serve all group comparisons and trajectory panels.
cells <- colnames(counts)
group_field <- 'harmonized_condition'
group_order <- c('BPCGM', 'HepDiff')
regulon_names <- paste0(c('TBX2', 'HNF4A', 'SMAD5', 'SMAD1', 'TEAD4', 'KLF5'), '(+)')
program_order <- c('Hepatocyte_identity', 'Biliary_identity', 'S_phase', 'G2M_phase')
seed <- 20261028L
bins_number <- 20L
minimum_bin_cells <- 30L

if (!all(c(group_field, 'sample') %in% names(metadata))) stop('Required metadata fields are missing.')
if (anyNA(metadata[[group_field]]) || !setequal(unique(metadata[[group_field]]), group_order)) {
  stop('Unexpected culture conditions.')
}
if (!identical(cells, rownames(metadata)) || !identical(cells, rownames(umap))) {
  stop('Cell order differs between counts, metadata and UMAP.')
}
if (!setequal(cells, loom_cells)) stop('RNA and SCENIC cells differ.')
if (!all(regulon_names %in% colnames(auc)) || !all(regulon_names %in% colnames(membership))) {
  stop('A requested regulon is missing.')
}
if (!all(c('program', 'gene', 'source', 'version') %in% names(gene_set_table)) ||
    !all(program_order %in% gene_set_table$program)) stop('Required gene sets are missing.')
if (any(counts@x < 0) || any(counts@x != round(counts@x))) {
  stop('RNA counts must be non-negative integers.')
}
if (!all(c('MKI67', 'TOP2A') %in% rownames(counts))) stop('Cell-cycle marker genes are missing.')
auc <- auc[cells, regulon_names, drop = FALSE]
metadata$condition_analysis <- as.character(metadata[[group_field]])
print(table(metadata$sample, metadata$condition_analysis))
cat('RNA features retained:', nrow(counts), '; cells retained:', length(cells), '\n')

# One SCENIC AUC matrix supplies both condition contrasts and path summaries.
regulons <- paste0(c('TBX2', 'HNF4A', 'SMAD5', 'SMAD1', 'TEAD4', 'KLF5'), '(+)')
focus_regulons <- paste0(c('TEAD4', 'HNF4A', 'KLF5', 'TBX2'), '(+)')
condition_order <- c('BPCGM', 'HepDiff')
condition_colors <- c(BPCGM = '#159D75', HepDiff = '#E64B5D')
tf_colors <- c('TEAD4(+)' = '#537C84', 'HNF4A(+)' = '#1F4E79',
               'KLF5(+)' = '#D48335', 'TBX2(+)' = '#7651A1')
number_of_bins <- 20L
minimum_bin_cells <- 30L

predicted_targets <- data.frame(
  regulon = rep(c('HNF4A(+)', 'KLF5(+)', 'TBX2(+)'), each = 4),
  gene = c('KNG1', 'SDC1', 'B4GALT1', 'PIGR',
           'KRT7', 'TACSTD2', 'MUC1', 'HNF1B',
           'COL1A1', 'ACTA2', 'IGFBP6', 'PDGFA'),
  annotation = c('Plasma protein', 'Cell-surface proteoglycan', 'Glycosylation',
                 'Epithelial immunoglobulin transport', 'Biliary epithelial keratin',
                 'Epithelial glycoprotein', 'Epithelial mucin', 'Biliary transcription factor',
                 'Extracellular matrix', 'Contractile cytoskeleton',
                 'Growth-factor binding', 'Growth-factor ligand')
)
associated_genes <- list(
  'TEAD4(+)' = c('CCN1', 'CCN2', 'ANKRD1'),
  'HNF4A(+)' = c('KNG1', 'SDC1', 'B4GALT1'),
  'KLF5(+)' = c('KRT7', 'TACSTD2', 'MUC1', 'HNF1B'),
  'TBX2(+)' = c('COL1A1', 'ACTA2', 'IGFBP6')
)
# TEAD4-column genes are literature YAP/TEAD readouts, not inferred edges.
requested_genes <- unique(c(
  sub('\\(.*', '', regulons), predicted_targets$gene,
  'YAP1', 'WWTR1', 'CCN1', 'CCN2', 'ANKRD1', 'CTGF', 'CYR61',
  'ID1', 'ID2', 'ID3', 'SMAD6', 'HES1', 'SOX9', 'ALB', 'ASGR1', 'CYP3A4'
))
rna_genes <- intersect(requested_genes, rownames(counts))
if (!all(unique(c(sub('\\(.*', '', regulons), unlist(associated_genes))) %in% rna_genes)) {
  stop('A displayed RNA gene is missing.')
}
if (!all(regulons %in% colnames(auc)) || !identical(rownames(auc), cells)) {
  stop('AUC regulons or cell order do not match the RNA input.')
}
for (i in seq_len(nrow(predicted_targets))) {
  gene <- predicted_targets$gene[i]
  regulon <- predicted_targets$regulon[i]
  if (!gene %in% rownames(membership) || !regulon %in% colnames(membership) ||
      membership[gene, regulon] <= 0) stop('A displayed target is absent from the supplied regulon.')
}

# Frozen identity signatures and Seurat cc.genes.updated.2019 definitions.
# All genes in RNA/counts form the UCell ranking background.
program_genes <- vector('list', length(program_order))
names(program_genes) <- program_order
for (program in program_order) {
  program_genes[[program]] <- intersect(
    gene_set_table$gene[gene_set_table$program == program], rownames(counts)
  )
}
print(data.frame(
  program = program_order,
  defined_genes = as.integer(table(factor(gene_set_table$program, levels = program_order))),
  genes_in_RNA = as.integer(lengths(program_genes))
))
set.seed(20261017L)
program_scores <- UCell::ScoreSignatures_UCell(
  matrix = counts, features = program_genes, maxRank = 1500L,
  chunk.size = 250, ncores = 1, BPPARAM = BiocParallel::SerialParam(), force.gc = TRUE
)
program_scores <- as.data.frame(program_scores)[cells, , drop = FALSE]
colnames(program_scores) <- sub('_UCell$', '', colnames(program_scores))
metadata$cycle_score <- pmax(program_scores$S_phase, program_scores$G2M_phase)
cycle_threshold <- as.numeric(quantile(metadata$cycle_score, 0.75))
metadata$high_cycle <- metadata$cycle_score >= cycle_threshold &
  as.vector(Matrix::colSums(counts[c('MKI67', 'TOP2A'), , drop = FALSE]) > 0)

# Learn the principal graph in the supplied UMAP, retaining partitions.
set.seed(seed)
cds <- monocle3::new_cell_data_set(
  counts, cell_metadata = metadata,
  gene_metadata = data.frame(gene_short_name = rownames(counts), row.names = rownames(counts))
)
cds <- monocle3::estimate_size_factors(cds)
SingleCellExperiment::reducedDims(cds)$UMAP <- umap
cds <- monocle3::cluster_cells(
  cds, reduction_method = 'UMAP', k = 30, random_seed = seed,
  partition_qval = 0.05, verbose = FALSE
)
cds <- monocle3::learn_graph(
  cds, use_partition = TRUE, close_loop = FALSE,
  learn_graph_control = list(ncenter = 100, minimal_branch_len = 10, euclidean_distance_ratio = 1),
  verbose = FALSE
)
graph <- monocle3::principal_graph(cds)[['UMAP']]
graph_aux <- monocle3::principal_graph_aux(cds)[['UMAP']]
node_names <- igraph::V(graph)$name
closest_node <- node_names[as.integer(as.matrix(
  graph_aux$pr_graph_cell_proj_closest_vertex[cells, , drop = FALSE]
)[, 1])]
names(closest_node) <- cells
components <- igraph::components(graph)$membership
nodes <- as.data.frame(t(graph_aux$dp_mst))
colnames(nodes)[1:2] <- c('x', 'y')
nodes$node <- rownames(nodes)

# Two-hop neighborhoods define root and terminal-node support.
neighborhood_rows <- list()
for (node in node_names) {
  nearby_nodes <- igraph::as_ids(igraph::ego(graph, order = 2, nodes = node)[[1]])
  neighborhood_cells <- cells[closest_node %in% nearby_nodes]
  neighborhood_rows[[node]] <- data.frame(
    node = node, component = unname(components[node]), n = length(neighborhood_cells),
    BPCGM = sum(metadata[neighborhood_cells, 'condition_analysis'] == 'BPCGM'),
    HepDiff = sum(metadata[neighborhood_cells, 'condition_analysis'] == 'HepDiff'),
    BPCGM_fraction = mean(metadata[neighborhood_cells, 'condition_analysis'] == 'BPCGM'),
    hep = mean(program_scores[neighborhood_cells, 'Hepatocyte_identity']),
    biliary = mean(program_scores[neighborhood_cells, 'Biliary_identity'])
  )
}
neighborhoods <- do.call(rbind, neighborhood_rows)
rownames(neighborhoods) <- NULL
before_cells <- cells[metadata$condition_analysis == 'BPCGM']
neighborhoods$eligible <- with(neighborhoods,
  n >= 30 & BPCGM_fraction >= 0.8 &
  hep <= median(program_scores[before_cells, 'Hepatocyte_identity']) &
  biliary >= median(program_scores[before_cells, 'Biliary_identity']))
root_candidates <- neighborhoods[neighborhoods$eligible, , drop = FALSE]
if (nrow(root_candidates) > 0) {
  root_candidates <- root_candidates[order(
    -root_candidates$BPCGM, -root_candidates$BPCGM_fraction, root_candidates$node
  ), ]
  root_rule <- 'Absolute early-program thresholds; highest BPCGM count'
} else {
  # Original fallback: rank early identity programs within BPCGM-enriched nodes.
  neighborhoods$early_program_rank <- rank(-neighborhoods$hep, ties.method = 'average') +
    rank(neighborhoods$biliary, ties.method = 'average')
  neighborhoods$fallback_eligible <- with(neighborhoods, n >= 30 & BPCGM_fraction >= 0.8)
  root_candidates <- neighborhoods[neighborhoods$fallback_eligible, , drop = FALSE]
  root_candidates <- root_candidates[order(
    -root_candidates$early_program_rank, -root_candidates$BPCGM, root_candidates$node
  ), ]
  root_rule <- 'BPCGM-enriched nodes; highest early-program rank'
}
root <- root_candidates[1, , drop = FALSE]
root$root_rule <- root_rule
cds <- monocle3::order_cells(cds, root_pr_nodes = root$node)
raw_pseudotime <- monocle3::pseudotime(cds)[cells]
reachable <- is.finite(raw_pseudotime)
normalized_pseudotime <- rep(NA_real_, length(cells))
normalized_pseudotime[reachable] <- (
  raw_pseudotime[reachable] - min(raw_pseudotime[reachable])
) / diff(range(raw_pseudotime[reachable]))

# Choose the farthest supported terminal node by unweighted graph distance.
terminal_nodes <- node_names[igraph::degree(graph) == 1]
terminals <- neighborhoods[match(terminal_nodes, neighborhoods$node), ]
terminals$root_distance <- as.numeric(igraph::distances(
  graph, v = root$node, to = terminal_nodes, weights = NA
))
terminals <- terminals[is.finite(terminals$root_distance) & terminals$n >= 20, , drop = FALSE]
terminals <- terminals[order(-terminals$root_distance, terminals$node), ]
endpoint <- terminals[1, , drop = FALSE]
path_nodes <- igraph::as_ids(igraph::shortest_paths(
  graph, from = root$node, to = endpoint$node, weights = NA
)$vpath[[1]])

trajectory_cells <- data.frame(
  cell = cells, condition = metadata$condition_analysis,
  partition = as.character(monocle3::partitions(cds)[cells]),
  component = unname(components[closest_node]), node = closest_node,
  pt_raw = as.numeric(raw_pseudotime), pt = normalized_pseudotime,
  reachable = reachable, on_root_endpoint_path = closest_node %in% path_nodes,
  x = umap[, 1], y = umap[, 2], high_cycle = metadata$high_cycle,
  row.names = cells
)
edges <- igraph::as_data_frame(graph, what = 'edges')
edges$x_from <- nodes$x[match(edges$from, nodes$node)]
edges$y_from <- nodes$y[match(edges$from, nodes$node)]
edges$x_to <- nodes$x[match(edges$to, nodes$node)]
edges$y_to <- nodes$y[match(edges$to, nodes$node)]
trajectory <- list(
  cells = trajectory_cells, nodes = nodes, edges = edges, roots = root,
  endpoints = endpoint, path_nodes = path_nodes
)
cat('Root:', root$node, '; endpoint:', endpoint$node, '\n')
print(with(trajectory_cells, table(condition, partition, reachable)))
print(with(trajectory_cells, table(condition, on_root_endpoint_path)))
rm(cds)

groups <- setNames(as.character(metadata[cells, 'condition_analysis']), cells)
trajectory_cells <- trajectory$cells
rownames(trajectory_cells) <- trajectory_cells$cell
path_cells <- trajectory_cells$cell[
  trajectory_cells$reachable & trajectory_cells$on_root_endpoint_path
]
path_cells <- path_cells[order(trajectory_cells[path_cells, 'pt'], path_cells)]
raw_auc <- auc[cells, regulons, drop = FALSE]

# RNA assay/counts, log1p(count / full RNA library size * 10000).
library_sizes <- Matrix::colSums(counts[, cells, drop = FALSE])
rna_counts <- as.matrix(counts[rna_genes, cells, drop = FALSE])
rna_expression <- log1p(sweep(rna_counts, 2, library_sizes, '/') * 10000)

# Descriptive contrast: HepDiff minus BPCGM. No P values or multiple testing.
scopes <- list(
  'All cells' = cells,
  'Fixed path' = path_cells,
  'Low-cycle all cells' = cells[!metadata[cells, 'high_cycle']]
)
effect_rows <- list()
row_number <- 0L
for (scope in names(scopes)) {
  selected_cells <- scopes[[scope]]
  before_cells <- selected_cells[groups[selected_cells] == 'BPCGM']
  after_cells <- selected_cells[groups[selected_cells] == 'HepDiff']
  for (regulon in regulons) {
    before <- raw_auc[before_cells, regulon]
    after <- raw_auc[after_cells, regulon]
    ranks <- rank(c(before, after), ties.method = 'average')
    n_before <- length(before)
    n_after <- length(after)
    u <- sum(ranks[n_before + seq_len(n_after)]) - n_after * (n_after + 1) / 2
    row_number <- row_number + 1L
    effect_rows[[row_number]] <- data.frame(
      regulon = regulon, scope = scope, n_BPCGM = n_before, n_HepDiff = n_after,
      BPCGM_mean = mean(before), HepDiff_mean = mean(after),
      delta_mean = mean(after) - mean(before), cliffs_delta = 2 * u / (n_before * n_after) - 1,
      BPCGM_median = median(before), HepDiff_median = median(after)
    )
  }
}
effects <- do.call(rbind, effect_rows)
all_cell_effects <- effects[effects$scope == 'All cells', ]
all_cell_effects <- all_cell_effects[order(-all_cell_effects$cliffs_delta), ]
regulon_order <- all_cell_effects$regulon
raw_auc <- raw_auc[, regulon_order, drop = FALSE]

# The same root-to-endpoint path and 20 equal-width bins supply panels B/C.
path_bins <- data.frame(
  cell = path_cells,
  bin = pmin(number_of_bins, floor(trajectory_cells[path_cells, 'pt'] * number_of_bins) + 1L),
  pt = trajectory_cells[path_cells, 'pt'], condition = groups[path_cells],
  sample = as.character(metadata[path_cells, 'sample']),
  cycle_score = metadata[path_cells, 'cycle_score'],
  high_cycle = metadata[path_cells, 'high_cycle']
)
bin_support <- data.frame(
  bin = seq_len(number_of_bins), n = 0L, n_BPCGM = 0L, n_HepDiff = 0L,
  HepDiff_fraction = NA_real_, n_samples = 0L, samples = NA_character_,
  mean_cycle = NA_real_, high_cycle_fraction = NA_real_, pt_min = NA_real_, pt_max = NA_real_
)
for (bin in seq_len(number_of_bins)) {
  rows <- path_bins$bin == bin
  bin_support$n[bin] <- sum(rows)
  bin_support$n_BPCGM[bin] <- sum(path_bins$condition[rows] == 'BPCGM')
  bin_support$n_HepDiff[bin] <- sum(path_bins$condition[rows] == 'HepDiff')
  bin_support$n_samples[bin] <- length(unique(path_bins$sample[rows]))
  if (any(rows)) {
    bin_support$HepDiff_fraction[bin] <- mean(path_bins$condition[rows] == 'HepDiff')
    bin_support$samples[bin] <- paste(sort(unique(path_bins$sample[rows])), collapse = ';')
    bin_support$mean_cycle[bin] <- mean(path_bins$cycle_score[rows])
    bin_support$high_cycle_fraction[bin] <- mean(path_bins$high_cycle[rows])
    bin_support$pt_min[bin] <- min(path_bins$pt[rows])
    bin_support$pt_max[bin] <- max(path_bins$pt[rows])
  }
}
bin_support$left <- (bin_support$bin - 1) / number_of_bins
bin_support$right <- bin_support$bin / number_of_bins
bin_support$center <- (bin_support$bin - 0.5) / number_of_bins
bin_support$supported <- bin_support$n >= minimum_bin_cells

auc_rows <- list()
rna_rows <- list()
auc_row <- 0L
rna_row <- 0L
for (scope in c('Pooled', condition_order)) {
  for (bin in seq_len(number_of_bins)) {
    selected_cells <- path_bins$cell[path_bins$bin == bin &
      (scope == 'Pooled' | path_bins$condition == scope)]
    n_cells <- length(selected_cells)
    for (regulon in regulon_order) {
      values <- raw_auc[selected_cells, regulon]
      auc_row <- auc_row + 1L
      auc_rows[[auc_row]] <- data.frame(
        regulon = regulon, scope = scope, bin = bin, center = (bin - 0.5) / number_of_bins,
        n = n_cells, supported = n_cells >= minimum_bin_cells,
        mean_AUC = if (n_cells) mean(values) else NA_real_,
        median_AUC = if (n_cells) median(values) else NA_real_,
        q25 = if (n_cells) unname(quantile(values, 0.25)) else NA_real_,
        q75 = if (n_cells) unname(quantile(values, 0.75)) else NA_real_
      )
    }
    for (gene in rna_genes) {
      rna_row <- rna_row + 1L
      rna_rows[[rna_row]] <- data.frame(
        gene = gene, scope = scope, bin = bin, center = (bin - 0.5) / number_of_bins,
        n = n_cells, supported = n_cells >= minimum_bin_cells,
        mean_log1p_CP10k = if (n_cells) mean(rna_expression[gene, selected_cells]) else NA_real_,
        pct_detected = if (n_cells) 100 * mean(rna_counts[gene, selected_cells] > 0) else NA_real_
      )
    }
  }
}
auc_bins <- do.call(rbind, auc_rows)
rna_bins <- do.call(rbind, rna_rows)
heatmap_data <- auc_bins[auc_bins$scope == 'Pooled', ]
heatmap_data$display <- ifelse(heatmap_data$supported, heatmap_data$mean_AUC, NA_real_)
heatmap_data$z <- NA_real_
for (regulon in regulon_order) {
  rows <- heatmap_data$regulon == regulon
  values <- heatmap_data$display[rows]
  heatmap_data$z[rows] <- (values - mean(values, na.rm = TRUE)) / sd(values, na.rm = TRUE)
}

rna_group_rows <- list()
rna_row <- 0L
for (gene in rna_genes) {
  for (condition in condition_order) {
    selected_cells <- cells[groups[cells] == condition]
    values <- rna_expression[gene, selected_cells]
    rna_row <- rna_row + 1L
    rna_group_rows[[rna_row]] <- data.frame(
      gene = gene, condition = condition, n = length(selected_cells),
      mean_log1p_CP10k = mean(values), mean_CP10k = mean(expm1(values)),
      pct_detected = 100 * mean(rna_counts[gene, selected_cells] > 0)
    )
  }
}
rna_group_summary <- do.call(rbind, rna_group_rows)

# Natural cubic regression splines describe raw AUC within supported intervals.
# Model: AUC ~ ns(pseudotime, df=min(3, number_of_segment_bins-1)).
# Curves use cell-level observations and never cross unsupported bins.
# As in the original fit, only spline predictions are constrained to [0, 1].
supported <- bin_support$supported
segment_number <- cumsum(c(TRUE, diff(as.integer(supported)) != 0))
spline_rows <- list()
spline_row <- 0L
for (segment in unique(segment_number[supported])) {
  segment_bins <- which(segment_number == segment & supported)
  selected_cells <- path_bins$cell[path_bins$bin %in% segment_bins]
  pseudotime <- trajectory_cells[selected_cells, 'pt']
  if (length(unique(pseudotime)) < 5L || length(segment_bins) < 2L) next
  spline_df <- min(3L, length(segment_bins) - 1L)
  basis <- splines::ns(pseudotime, df = spline_df)
  design_matrix <- cbind(1, basis)
  coefficients <- qr.coef(qr(design_matrix), raw_auc[selected_cells, , drop = FALSE])
  grid <- seq(min(pseudotime), max(pseudotime), length.out = max(30, 20 * length(segment_bins)))
  fitted_auc <- cbind(1, predict(basis, newx = grid)) %*% coefficients
  fitted_auc <- pmin(pmax(fitted_auc, 0), 1)
  for (regulon in focus_regulons) {
    spline_row <- spline_row + 1L
    spline_rows[[spline_row]] <- data.frame(
      pt = grid, segment = segment, regulon = regulon, AUC = fitted_auc[, regulon]
    )
  }
}
spline_curves <- do.call(rbind, spline_rows)

base_theme <- theme_classic(base_size = 8, base_family = 'sans') +
  theme(
    axis.text = element_text(colour = '#31404A', size = 8),
    axis.title = element_text(size = 8),
    plot.title = element_text(size = 8, face = 'bold', colour = '#243642'),
    plot.subtitle = element_text(size = 8, colour = '#63717B'),
    legend.title = element_text(size = 8), legend.text = element_text(size = 8),
    plot.margin = margin(3, 6, 3, 6), panel.spacing = grid::unit(7, 'pt')
  )
annotation_theme <- base_theme + theme(
  axis.line = element_blank(), axis.ticks = element_blank(),
  axis.text.x = element_blank(), axis.title.x = element_blank(),
  axis.title.y = element_text(size = 8, angle = 0, hjust = 1),
  legend.position = 'none', plot.margin = margin(1, 6, 1, 6)
)
regulon_labels <- setNames(gsub('(+)',' (+)', regulon_order, fixed = TRUE), regulon_order)
heatmap_data$regulon <- factor(heatmap_data$regulon, levels = rev(regulon_order))

plot_b_heatmap <- ggplot(heatmap_data, aes(center, regulon, fill = z)) +
  geom_tile(width = 0.05, height = 0.94) +
  scale_fill_gradient2(
    low = '#2166AC', mid = '#FBFBFA', high = '#B2182B',
    limits = c(-2, 2), oob = scales::squish, na.value = '#E6E8EA', name = 'AUC row Z'
  ) +
  scale_y_discrete(labels = regulon_labels) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1), expand = c(0, 0)) +
  labs(x = 'Pseudotime', y = NULL) + base_theme +
  theme(axis.line = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(face = 'italic'), legend.position = 'bottom') +
  guides(fill = guide_colourbar(barwidth = grid::unit(40, 'mm'),
    barheight = grid::unit(2.4, 'mm'), title.position = 'top', title.hjust = 0.5))

plot_b_counts <- ggplot(bin_support, aes(center, n)) +
  geom_col(width = 0.046, fill = '#879AA6') +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12)), breaks = c(0, max(bin_support$n))) +
  labs(y = 'Cells') + annotation_theme
source_composition <- rbind(
  data.frame(center = bin_support$center, condition = 'BPCGM',
    fraction = ifelse(bin_support$n > 0, 1 - bin_support$HepDiff_fraction, NA_real_)),
  data.frame(center = bin_support$center, condition = 'HepDiff',
    fraction = bin_support$HepDiff_fraction)
)
plot_b_source <- ggplot(source_composition, aes(center, fraction, fill = condition)) +
  geom_col(width = 0.05, na.rm = TRUE) +
  geom_rect(data = bin_support[!bin_support$supported & bin_support$n == 0, ],
    aes(xmin = left, xmax = right, ymin = 0, ymax = 1), inherit.aes = FALSE, fill = '#E6E8EA') +
  scale_fill_manual(values = condition_colors) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 1), expand = c(0, 0)) +
  labs(y = 'Source') + annotation_theme
all_cell_effects$regulon <- factor(all_cell_effects$regulon, levels = rev(regulon_order))
plot_b_effects <- ggplot(all_cell_effects, aes(cliffs_delta, regulon)) +
  geom_vline(xintercept = 0, colour = '#AAB6BF', linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = cliffs_delta, yend = regulon), colour = '#7893A3', linewidth = 0.7) +
  geom_point(size = 2.0, colour = '#294858') +
  geom_text(aes(label = sprintf('%+.2f', cliffs_delta),
    hjust = ifelse(cliffs_delta >= 0, -0.25, 1.25)), size = 8 / ggplot2::.pt, colour = '#263F52') +
  scale_x_continuous(limits = c(-1.2, 0.75), breaks = c(-1, -0.5, 0, 0.5)) +
  scale_y_discrete(labels = regulon_labels) +
  coord_cartesian(clip = 'off') +
  labs(x = "dHep vs BPC\nCliff's delta", y = NULL) + base_theme +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
    axis.text.y = element_blank(), legend.position = 'none', plot.margin = margin(3, 16, 3, 16))
effect_column <- patchwork::wrap_plots(
  list(patchwork::plot_spacer(), patchwork::plot_spacer(), plot_b_effects),
  ncol = 1, heights = c(0.7, 0.25, 2.35)
)
heatmap_column <- patchwork::wrap_plots(
  list(plot_b_counts, plot_b_source, plot_b_heatmap),
  ncol = 1, heights = c(0.7, 0.25, 2.35)
)
panel_b <- patchwork::wrap_plots(
  list(heatmap_column, effect_column), nrow = 1, widths = c(3.1, 1)
)

gap_data <- bin_support[!bin_support$supported, ]
associated_rna_rows <- list()
associated_row <- 0L
column_plots <- list()
# The original slide uses this zero-based axis rule for eight profile plots.
axis_maximum <- function(values) {
  value <- max(values)
  if (value <= 0) return(1)
  exponent <- 10^floor(log10(value))
  multiples <- c(1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10)
  index <- which(multiples >= value / exponent * 1.06)
  if (length(index) == 0) return(10 * exponent)
  multiples[index[1]] * exponent
}
for (i in seq_along(focus_regulons)) {
  regulon <- focus_regulons[i]
  tf <- sub('\\(.*', '', regulon)
  color <- unname(tf_colors[regulon])
  auc_data <- auc_bins[auc_bins$scope == 'Pooled' & auc_bins$regulon == regulon & auc_bins$supported, ]
  auc_data$run <- cumsum(c(TRUE, diff(auc_data$bin) != 1))
  curve_data <- spline_curves[spline_curves$regulon == regulon, ]
  auc_axis_maximum <- axis_maximum(c(auc_data$q75, curve_data$AUC, auc_data$median_AUC))
  auc_plot <- ggplot() +
    geom_rect(data = gap_data, aes(xmin = left, xmax = right, ymin = -Inf, ymax = Inf),
      fill = '#E6E8EA', alpha = 0.8) +
    geom_ribbon(data = auc_data, aes(center, ymin = q25, ymax = q75, group = run),
      fill = color, alpha = 0.16) +
    geom_line(data = curve_data, aes(pt, AUC, group = segment), colour = color, linewidth = 0.65) +
    geom_point(data = auc_data, aes(center, median_AUC), colour = color, size = 1.3) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = c(0.01, 0)) +
    scale_y_continuous(limits = c(0, auc_axis_maximum),
      breaks = c(0, auc_axis_maximum / 2, auc_axis_maximum), expand = c(0, 0)) +
    labs(title = tf, x = NULL, y = if (i == 1L) 'Regulon AUC' else NULL) + base_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
      plot.title = element_text(colour = color, size = 8, face = 'bold.italic', hjust = 0.5))
  tf_rna <- rna_bins[rna_bins$gene == tf & rna_bins$scope == 'Pooled' & rna_bins$supported, ]
  tf_rna$run <- cumsum(c(TRUE, diff(tf_rna$bin) != 1))
  detection <- rna_group_summary[rna_group_summary$gene == tf, ]
  rna_axis_maximum <- axis_maximum(tf_rna$mean_log1p_CP10k)
  rna_plot <- ggplot(tf_rna, aes(center, mean_log1p_CP10k)) +
    geom_rect(data = gap_data, aes(xmin = left, xmax = right, ymin = -Inf, ymax = Inf),
      inherit.aes = FALSE, fill = '#E6E8EA', alpha = 0.8) +
    geom_line(aes(group = run), colour = color, linewidth = 0.55) +
    geom_point(colour = color, size = 1.2) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = c(0.01, 0)) +
    scale_y_continuous(limits = c(0, rna_axis_maximum),
      breaks = c(0, rna_axis_maximum / 2, rna_axis_maximum), expand = c(0, 0)) +
    labs(subtitle = sprintf('RNA detected: %.1f%% / %.1f%%',
      detection$pct_detected[detection$condition == 'BPCGM'],
      detection$pct_detected[detection$condition == 'HepDiff']),
      x = NULL, y = if (i == 1L) 'TF RNA\nmean log1p(CP10k)' else NULL) + base_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  associated_data <- rna_bins[rna_bins$scope == 'Pooled' &
    rna_bins$gene %in% associated_genes[[regulon]], ]
  associated_data$z <- NA_real_
  for (gene in associated_genes[[regulon]]) {
    rows <- associated_data$gene == gene
    values <- ifelse(associated_data$supported[rows], associated_data$mean_log1p_CP10k[rows], NA_real_)
    associated_data$z[rows] <- (values - mean(values, na.rm = TRUE)) / sd(values, na.rm = TRUE)
  }
  associated_data$regulon_context <- regulon
  associated_data$evidence_type <- if (regulon == 'TEAD4(+)') {
    'Literature readout; not inferred TEAD4 edge'
  } else 'Actual predicted regulon member'
  associated_row <- associated_row + 1L
  associated_rna_rows[[associated_row]] <- associated_data
  associated_data$gene <- factor(associated_data$gene, levels = rev(associated_genes[[regulon]]))
  target_plot <- ggplot(associated_data, aes(center, gene, fill = z)) +
    geom_tile(width = 0.05, height = 0.94) +
    scale_fill_gradient2(low = '#2166AC', mid = '#FBFBFA', high = '#B2182B',
      limits = c(-2, 2), oob = scales::squish, na.value = '#E6E8EA', name = 'RNA row Z') +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = c(0, 0)) +
    labs(x = 'Pseudotime', y = NULL) + base_theme +
    theme(axis.line = element_blank(), axis.ticks.y = element_blank(),
      axis.text.y = element_text(face = 'italic', size = 8),
      legend.position = if (i == length(focus_regulons)) 'bottom' else 'none') +
    guides(fill = guide_colourbar(barwidth = grid::unit(35, 'mm'),
      barheight = grid::unit(2.3, 'mm'), title.position = 'top'))
  column_plots[[i]] <- patchwork::wrap_plots(
    list(auc_plot, rna_plot, target_plot), ncol = 1, heights = c(1.35, 1.05, 1)
  )
}
panel_c <- patchwork::wrap_plots(column_plots, nrow = 1, guides = 'collect') &
  theme(legend.position = 'bottom')
associated_rna_data <- do.call(rbind, associated_rna_rows)


# Two views of the same stored UMAP and newly learned principal graph.
plot_cells <- trajectory$cells
set.seed(seed)
plot_cells <- plot_cells[sample(nrow(plot_cells)), ]
path_edges <- trajectory$edges[
  trajectory$edges$from %in% trajectory$path_nodes &
  trajectory$edges$to %in% trajectory$path_nodes, , drop = FALSE
]
root_endpoint_nodes <- trajectory$nodes[
  trajectory$nodes$node %in% c(trajectory$roots$node, trajectory$endpoints$node), , drop = FALSE
]
root_endpoint_nodes$label <- ifelse(root_endpoint_nodes$node == trajectory$roots$node, 'R', 'E')
condition_labels <- c(
  BPCGM = sprintf('Biphenotypic cells (n = %s)', format(sum(groups == 'BPCGM'), big.mark = ',')),
  HepDiff = sprintf('dHep (n = %s)', format(sum(groups == 'HepDiff'), big.mark = ','))
)
map_theme <- theme_void(base_family = 'sans', base_size = 8) +
  theme(
    axis.title = element_text(size = 8, colour = '#263B48'),
    axis.title.y = element_text(angle = 90),
    legend.position = 'bottom', legend.title = element_text(size = 8),
    legend.text = element_text(size = 8), plot.margin = margin(12, 8, 3, 12)
  )
map_plots <- list()
for (view in c('condition', 'pt')) {
  map_plot <- ggplot(plot_cells, aes(x, y)) +
    geom_point(aes(colour = .data[[view]]), size = 0.22, alpha = 215 / 255, stroke = 0) +
    geom_segment(
      data = trajectory$edges, aes(x = x_from, y = y_from, xend = x_to, yend = y_to),
      inherit.aes = FALSE, colour = '#AEB9C0', linewidth = 0.12
    ) +
    geom_segment(
      data = path_edges, aes(x = x_from, y = y_from, xend = x_to, yend = y_to),
      inherit.aes = FALSE, colour = 'white', linewidth = 0.66
    ) +
    geom_segment(
      data = path_edges, aes(x = x_from, y = y_from, xend = x_to, yend = y_to),
      inherit.aes = FALSE, colour = '#253F4E', linewidth = 0.32
    ) +
    geom_point(
      data = root_endpoint_nodes, aes(x, y), shape = 21, fill = 'white',
      colour = '#263B48', size = 2.7, stroke = 0.35
    ) +
    geom_text(
      data = root_endpoint_nodes, aes(x, y, label = label),
      colour = '#263B48', size = 8 / ggplot2::.pt, fontface = 'bold'
    ) +
    coord_equal() + labs(x = 'UMAP 1', y = 'UMAP 2') + map_theme
  if (view == 'condition') {
    map_plot <- map_plot +
      scale_colour_manual(values = condition_colors, labels = condition_labels, name = NULL) +
      guides(colour = guide_legend(ncol = 1, override.aes = list(size = 2, alpha = 1)))
  } else {
    map_plot <- map_plot +
      scale_colour_gradientn(
        colours = grDevices::colorRampPalette(c('#159D75', '#ECE5C5', '#E64B5D'), space = 'rgb')(201),
        limits = c(0, 1), breaks = c(0, 0.5, 1), name = 'Pseudotime'
      ) +
      guides(colour = guide_colourbar(
        title.position = 'top', title.hjust = 0.5,
        barwidth = grid::unit(35, 'mm'), barheight = grid::unit(2.4, 'mm')
      ))
  }
  map_plots[[view]] <- map_plot
}
panel_a <- patchwork::wrap_plots(map_plots, nrow = 1)
top_panels <- patchwork::wrap_plots(list(panel_a, panel_b), nrow = 1, widths = c(1, 1))
figure <- patchwork::wrap_plots(list(top_panels, panel_c), ncol = 1, heights = c(0.45, 0.55))

grDevices::pdf(
  file.path(output_dir, 'Figure_SCENIC_state_dynamics.pdf'),
  width = 36.7 / 2.54, height = 27.5 / 2.54, family = 'sans', useDingbats = FALSE
)
print(figure)
grid::grid.text('A', x = 0.018, y = 0.983, gp = grid::gpar(fontsize = 8, fontface = 'bold'))
grid::grid.text('B', x = 0.510, y = 0.983, gp = grid::gpar(fontsize = 8, fontface = 'bold'))
grid::grid.text('C', x = 0.018, y = 0.543, gp = grid::gpar(fontsize = 8, fontface = 'bold'))
invisible(grDevices::dev.off())
write.csv(trajectory$cells, file.path(output_dir, 'cell_pseudotime.csv'), row.names = FALSE)
write.csv(neighborhoods, file.path(output_dir, 'root_neighborhoods.csv'), row.names = FALSE)
write.csv(trajectory$nodes, file.path(output_dir, 'principal_graph_nodes.csv'), row.names = FALSE)
write.csv(trajectory$edges, file.path(output_dir, 'principal_graph_edges.csv'), row.names = FALSE)

print(effects[effects$scope == 'All cells', ])
print(bin_support[, c('bin', 'n', 'n_BPCGM', 'n_HepDiff', 'supported')])
write.csv(effects, file.path(output_dir, 'regulon_group_effects.csv'), row.names = FALSE)
write.csv(bin_support, file.path(output_dir, 'bin_support.csv'), row.names = FALSE)
write.csv(heatmap_data, file.path(output_dir, 'regulon_heatmap_data.csv'), row.names = FALSE)
write.csv(rna_bins, file.path(output_dir, 'rna_bin_summaries.csv'), row.names = FALSE)
write.csv(rna_group_summary, file.path(output_dir, 'rna_group_summaries.csv'), row.names = FALSE)
write.csv(spline_curves, file.path(output_dir, 'auc_spline_curves.csv'), row.names = FALSE)
write.csv(associated_rna_data, file.path(output_dir, 'associated_rna_heatmap_data.csv'), row.names = FALSE)

