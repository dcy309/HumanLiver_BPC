# Run from this project directory: Rscript --vanilla reproduce_G_PCA.R
# Required packages must already be installed.
# Original analysis: R 4.5.1 and DESeq2 1.50.2.

# 1. Load packages
library(DESeq2)
library(SummarizedExperiment)
library(ggplot2)
library(ggrepel)

# 2. Set relative paths
count_file <- "input/count_all.csv"
sample_file <- "input/sample_info.csv"
output_dir <- "output"
stopifnot(all(file.exists(c(count_file, sample_file))))
dir.create(output_dir, showWarnings = FALSE)

# 3. Read data
# The two ALI technical replicates belong to one biological sample.
# T063/LIVT001 = donor 07; T064/LIVT007 = donor 10; T065/LIVT027 = donor 27.
raw_counts <- read.csv(count_file, check.names = FALSE)
sample_info <- read.csv(sample_file, colClasses = "character")
stopifnot(all(c("original_sample", "sample", "donor", "condition", "study", "sample_order") %in%
              names(sample_info)))
stopifnot(nrow(sample_info) == 12L, !anyDuplicated(sample_info$original_sample),
          !anyDuplicated(names(raw_counts)),
          all(c("gene_name", sample_info$original_sample) %in% names(raw_counts)))

# 4. Define sample groups and analysis parameters
random_seed <- 20261022L
top_n <- 500L
minimum_count <- 10L
minimum_samples <- 3L
group_colors <- c(BPC = "#D6A700", dChol = "#00A087", CholOrg = "#F28E2B")
group_shapes <- c(BPC = 21, dChol = 22, CholOrg = 24)

sample_info$sample_order <- as.integer(sample_info$sample_order)
sample_metadata <- unique(sample_info[, c("sample", "donor", "condition", "study", "sample_order")])
sample_metadata <- sample_metadata[order(sample_metadata$sample_order), ]
sample_ids <- sample_metadata$sample
rownames(sample_metadata) <- sample_ids
stopifnot(identical(sample_ids, c("BPC-07", "BPC-10", "BPC-27",
                                "dChol-07", "dChol-10", "dChol-27",
                                "CholOrg-13", "CholOrg-14", "CholOrg-16")),
          identical(sample_metadata$sample_order, seq_len(9L)),
          identical(sample_metadata$condition, rep(c("BPC", "dChol", "CholOrg"), each = 3)),
          identical(sample_metadata$study, rep(c("Own", "External"), c(6, 3))),
          identical(sample_metadata$donor[1:6], rep(c("07", "10", "27"), 2)))
sample_metadata$condition <- factor(sample_metadata$condition,
                                    levels = c("BPC", "dChol", "CholOrg"))
print(table(sample_metadata$condition))

# 5. Process counts: sum duplicate symbols and technical replicates, then round once
gene_names <- toupper(trimws(raw_counts$gene_name))
count_matrix <- as.matrix(raw_counts[, sample_info$original_sample, drop = FALSE])
storage.mode(count_matrix) <- "double"
stopifnot(!anyNA(gene_names), all(nzchar(gene_names)),
          all(is.finite(count_matrix)), all(count_matrix >= 0))
count_matrix <- rowsum(count_matrix, gene_names, reorder = FALSE)
merged_counts <- matrix(0, nrow(count_matrix), length(sample_ids),
                        dimnames = list(rownames(count_matrix), sample_ids))
for (sample_id in sample_ids) {
  columns <- sample_info$original_sample[sample_info$sample == sample_id]
  merged_counts[, sample_id] <- rowSums(count_matrix[, columns, drop = FALSE])
}
stopifnot(max(merged_counts) <= .Machine$integer.max, all(colSums(merged_counts) > 0))
integer_counts <- round(merged_counts)
storage.mode(integer_counts) <- "integer"
stopifnot(!anyNA(integer_counts), is.integer(integer_counts), all(integer_counts >= 0L),
          identical(colnames(integer_counts), rownames(sample_metadata)))
keep <- rowSums(integer_counts >= minimum_count) >= minimum_samples
filtered_counts <- integer_counts[keep, , drop = FALSE]
print(data.frame(input_gene_rows = nrow(raw_counts),
                 unique_gene_symbols = nrow(integer_counts),
                 retained_genes = nrow(filtered_counts),
                 raw_sample_columns = nrow(sample_info),
                 merged_biological_samples = ncol(filtered_counts)))

# 6. Statistics: normalize, transform and calculate the descriptive global PCA
# This is bulk RNA-seq: no Seurat object, assay or layer is used.
# DESeq2 stores filtered integer counts in its counts assay. The PCA input is
# the transformed assay of the DESeqTransform returned by vst(blind = TRUE).
# Size factors use the standard DESeq2 median-ratio normalization.
# The design is ~ 1; no differential-expression model or contrast is tested here.
# External organoids are references only. Study and group are confounded;
# no batch correction is applied and this PCA does not establish differentiation.
dds <- DESeqDataSetFromMatrix(filtered_counts, sample_metadata, design = ~ 1)
dds <- estimateSizeFactors(dds, type = "ratio")
vst_matrix <- SummarizedExperiment::assay(vst(dds, blind = TRUE))

# Select the 500 most variable genes. PCA itself is deterministic; the original
# random seed is retained for reproducible automatic label placement below.
# Samples are observations; genes are centered but not scaled to unit variance.
set.seed(random_seed)
Sys.setlocale("LC_COLLATE", "C")
gene_variance <- apply(vst_matrix, 1, var)
ranked_genes <- names(sort(gene_variance, decreasing = TRUE))
ranked_genes <- ranked_genes[gene_variance[ranked_genes] > 0]
top_genes <- head(ranked_genes, top_n)
stopifnot(length(top_genes) == top_n)
pca_fit <- prcomp(t(vst_matrix[top_genes, ]), center = TRUE, scale. = FALSE)

# PCA signs are arbitrary. Orient PC1 so the external reference is right of BPC.
# Apply the same sign change to scores and loadings; distances do not change.
pc1_flipped <- mean(pca_fit$x[sample_metadata$condition == "CholOrg", 1]) <
               mean(pca_fit$x[sample_metadata$condition == "BPC", 1])
if (pc1_flipped) {
  pca_fit$x[, 1] <- -pca_fit$x[, 1]
  pca_fit$rotation[, 1] <- -pca_fit$rotation[, 1]
}
variance_percent <- pca_fit$sdev^2 / sum(pca_fit$sdev^2) * 100

# 7. Prepare plotting data
pca_scores <- cbind(sample_metadata, data.frame(PC1 = pca_fit$x[, 1], PC2 = pca_fit$x[, 2]))

# Connect only the three matched BPC-to-dChol donor pairs.
bpc_rows <- which(pca_scores$condition == "BPC")
dchol_rows <- match(paste0("dChol-", pca_scores$donor[bpc_rows]), pca_scores$sample)
paired_segments <- data.frame(
  x = pca_scores$PC1[bpc_rows], y = pca_scores$PC2[bpc_rows],
  xend = pca_scores$PC1[dchol_rows], yend = pca_scores$PC2[dchol_rows]
)

# 8. Plot with portable sans text at 8 pt
# Labels are positioned by ggrepel, not by stored coordinates. Their positions
# can differ from the original manually placed labels; PCA values are unchanged.
pca_plot <- ggplot(pca_scores, aes(PC1, PC2)) +
  geom_segment(data = paired_segments, aes(x = x, y = y, xend = xend, yend = yend),
               inherit.aes = FALSE, color = "#B7B7B7", linewidth = 0.16, linetype = "dashed") +
  geom_point(aes(fill = condition, shape = condition), size = 2.1,
             stroke = 0.25, color = "#333333") +
  geom_text_repel(aes(label = sample), family = "sans", size = 8 / ggplot2::.pt,
                  box.padding = 0.22, point.padding = 0.20, min.segment.length = 0,
                  segment.size = 0.20, segment.color = "#777777", max.overlaps = Inf,
                  seed = random_seed, max.iter = 20000, max.time = Inf, force = 2,
                  show.legend = FALSE) +
  scale_fill_manual(values = group_colors) +
  scale_shape_manual(values = group_shapes) +
  scale_x_continuous(expand = expansion(mult = 0.28), breaks = scales::breaks_pretty(4)) +
  scale_y_continuous(expand = expansion(mult = 0.24), breaks = scales::breaks_pretty(4)) +
  labs(title = "Global PCA: top 500 variable genes",
       x = sprintf("PC1 (%.1f%%)", variance_percent[1]),
       y = sprintf("PC2 (%.1f%%)", variance_percent[2]),
       caption = "CholOrg: external reference") +
  theme_classic(base_family = "sans", base_size = 8) +
  theme(text = element_text(size = 8, family = "sans"),
        axis.text = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8),
        plot.title = element_text(size = 8, hjust = 0.5),
        plot.caption = element_text(size = 8, hjust = 0.5),
        axis.line = element_line(linewidth = 0.23, color = "#333333"),
        axis.ticks = element_line(linewidth = 0.18),
        axis.ticks.length = grid::unit(1, "mm"),
        legend.position = "none", plot.margin = margin(4, 5, 3, 3))

# 9. Save the 67 x 63 mm vector PDF and print the calculated PCA results
grDevices::pdf(file.path(output_dir, "G_PCA_global.pdf"),
               width = 67 / 25.4, height = 63 / 25.4, family = "sans", useDingbats = FALSE)
print(pca_plot)
dev.off()

print(pca_scores[, c("sample", "condition", "PC1", "PC2")], row.names = FALSE)
print(data.frame(PC = seq_along(variance_percent), variance_percent = variance_percent),
      row.names = FALSE)
