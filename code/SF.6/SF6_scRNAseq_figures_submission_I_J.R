# Reproducible analysis for three culture scRNA-seq figures.
# Command line:
#   Rscript Culture_scRNAseq_three_figures.R BPCGM_HepDiff_final.rds results
# RStudio:
#   Set INPUT and RESULTS below, then source this file.

args <- commandArgs(trailingOnly = TRUE)
INPUT <- if (length(args) >= 1L) args[1] else 'BPCGM_HepDiff_final.rds'
RESULTS <- if (length(args) >= 2L) args[2] else 'results'

options(stringsAsFactors = FALSE, width = 120, mc.cores = 1)
if (.Platform$OS.type == 'windows') invisible(try(Sys.setlocale('LC_CTYPE', 'English_United States.utf8'), silent = TRUE))
packages <- c('Seurat', 'Matrix', 'UCell', 'BiocParallel', 'ggplot2', 'ggrastr', 'digest')
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop('Missing R packages: ', paste(missing, collapse = ', '))
files <- INPUT
if (any(!file.exists(files))) stop('Missing input file: ', paste(files[!file.exists(files)], collapse = ', '))
if (!capabilities('cairo')) stop('A Cairo-enabled R installation is required for Arial PDF output.')
dir.create(RESULTS, recursive = TRUE, showWarnings = FALSE)

# Section 1: culture-condition UMAP and hepatic-function radar plot.
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(UCell);library(ggplot2);library(digest)})
OUT <- file.path(RESULTS, 'dimplot_radar')
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
input <- INPUT
SEED <- 20261027L
set.seed(SEED)
csv <- function(x, name) write.csv(x, file.path(OUT, paste0(name, '.csv')), row.names = FALSE, na = '')
msg <- function(...) message(format(Sys.time(), '%H:%M:%S'), ' | ', ...)
palette <- c(BPCGM = '#159D75', HepDiff = '#E64B5D')
group_labels <- c(BPCGM = 'Biphenotypic cells', HepDiff = 'dHep')

# Fixed pathway definitions used for the published radar plot.
spec <- data.frame(
  key = c('Xenobiotic', 'Lipoprotein', 'Fatty_acid', 'Urea', 'Bile_acid', 'Secretion'),
  label = c('Xenobiotic metabolism', 'Lipoprotein assembly, remodeling and clearance',
            'Fatty acid metabolism', 'Urea cycle', 'Bile acid metabolism', 'Protein secretion'),
  display = c('Xenobiotic\nmetabolism', 'Lipoprotein\nmetabolism', 'Fatty acid\nmetabolism',
              'Urea\ncycle', 'Bile acid\nmetabolism', 'Protein\nsecretion'),
  database = c('MSigDB Hallmark', 'Reactome', 'MSigDB Hallmark', 'Reactome', 'MSigDB Hallmark', 'MSigDB Hallmark'),
  gs_name = c('HALLMARK_XENOBIOTIC_METABOLISM',
              'REACTOME_PLASMA_LIPOPROTEIN_ASSEMBLY_REMODELING_AND_CLEARANCE',
              'HALLMARK_FATTY_ACID_METABOLISM', 'REACTOME_UREA_CYCLE',
              'HALLMARK_BILE_ACID_METABOLISM', 'HALLMARK_PROTEIN_SECRETION'),
  interpretation = c('Drug / xenobiotic handling; not an enzyme activity assay',
                     'Lipoprotein handling; not hepatocyte-specific or a secretion assay',
                     'Fatty acid metabolic transcription; not hepatocyte-specific',
                     'Nitrogen disposal-related transcription; small gene set, not a urea production assay',
                     'Broad bile acid-associated metabolism; not a bile transport assay',
                     'General secretory machinery; NOT a liver-specific maturity marker'))
spec$source_url <- paste0('https://www.gsea-msigdb.org/gsea/msigdb/cards/', spec$gs_name)
csv(spec, 'fixed_pathway_manifest')
msg('Read input and validate RNA / metadata / embedding')
x <- readRDS(input)
md <- x[[]]
counts <- LayerData(x, assay = 'RNA', layer = 'counts')
um <- Embeddings(x, reduction = 'umap_rpca')[, 1:2, drop = FALSE]
stopifnot(identical(colnames(counts), rownames(md)), identical(rownames(um), rownames(md)),
          !anyDuplicated(colnames(counts)), !anyDuplicated(rownames(counts)),
          all(counts@x >= 0), all(counts@x == round(counts@x)), all(is.finite(um)))
g <- factor(md$harmonized_condition, levels = names(palette))
stopifnot(!anyNA(g), sum(g == 'BPCGM') == 5044L, sum(g == 'HepDiff') == 3610L)
lib <- Matrix::colSums(counts)
depth <- Matrix::colSums(counts > 0)
stopifnot(all(lib > 0))
cells <- data.frame(cell = colnames(counts), condition = g,
                    label = unname(group_labels[as.character(g)]), sample = as.character(md$sample),
                    UMAP_1 = um[, 1], UMAP_2 = um[, 2], RNA_UMIs = lib, RNA_detected_genes = depth)
csv(cells, 'cell_metadata_and_UMAP')
csv(as.data.frame(table(sample = cells$sample, condition = cells$condition)), 'sample_condition_counts')
capture.output({print(dim(x)); print(Assays(x)); print(Layers(x[['RNA']])); print(Reductions(x));
  print(table(g)); print(colnames(md)); print(names(x@misc)); print(x@commands)}, file = file.path(OUT, 'input_audit.txt'))
csv(data.frame(file = input, sha256 = digest(input, algo = 'sha256', file = TRUE)), 'input_SHA256')
rm(x, md); invisible(gc())
# Fixed MSigDB 2025.1.Hs definitions; embedded so this script has no external gene-set dependency.
raw_sets <- list(Xenobiotic = c("ABCC2", "ABCC3", "ABCD2", "ABHD6", "ACO2", 
"ACOX1", "ACOX2", "ACOX3", "ACP1", "ACP2", "ACSM1", "ADH1C", 
"ADH5", "ADH7", "AHCY", "AKR1C2", "AKR1C3", "ALAS1", "ALDH2", 
"ALDH3A1", "ALDH9A1", "ANGPTL3", "AOX1", "AP4B1", "APOE", "AQP9", 
"ARG1", "ARG2", "ARPP19", "ASL", "ATOH8", "ATP2A2", "BCAR1", 
"BCAT1", "BLVRB", "BPHL", "CA2", "CASP6", "CAT", "CBR1", "CCL25", 
"CD36", "CDA", "CDO1", "CES1", "CFB", "CNDP2", "COMT", "CROT", 
"CRP", "CSAD", "CYB5A", "CYFIP2", "CYP17A1", "CYP1A1", "CYP1A2", 
"CYP26A1", "CYP27A1", "CYP2C18", "CYP2E1", "CYP2J2", "CYP2S1", 
"CYP4F2", "DCXR", "DDAH2", "DDC", "DDT", "DHPS", "DHRS1", "DHRS7", 
"ECH1", "ELOVL5", "ENPEP", "ENTPD5", "EPHA2", "EPHX1", "ESR1", 
"ETFDH", "ETS2", "F10", "F11", "FABP1", "FAH", "FAS", "FBLN1", 
"FBP1", "FETUB", "FMO1", "FMO3", "G6PC1", "GABARAPL1", "GAD1", 
"GART", "GCH1", "GCKR", "GCLC", "GCNT2", "GNMT", "GSR", "GSS", 
"GSTA3", "GSTM4", "GSTO1", "GSTT2", "HACL1", "HES6", "HGFAC", 
"HMOX1", "HNF4A", "HPRT1", "HRG", "HSD11B1", "HSD17B2", "ID2", 
"IDH1", "IGF1", "IGFBP1", "IGFBP4", "IL1R1", "IRF8", "ITIH1", 
"ITIH4", "JUP", "KARS1", "KYNU", "LCAT", "LEAP2", "LONP1", "LPIN2", 
"MAN1A1", "MAOA", "MARCHF6", "MBL2", "MCCC2", "MPP2", "MT2A", 
"MTHFD1", "NDRG2", "NFS1", "NINJ1", "NMT1", "NPC1", "NQO1", "PAPSS2", 
"PC", "PDK4", "PDLIM5", "PEMT", "PGD", "PGRMC1", "PINK1", "PLG", 
"PMM1", "POR", "PPARD", "PROS1", "PSMB10", "PTGDS", "PTGES", 
"PTGES3", "PTGR1", "PTS", "PYCR1", "RAP1GAP", "RBP4", "REG1A", 
"RETSAT", "SAR1B", "SERPINA6", "SERPINE1", "SERTAD1", "SHMT2", 
"SLC12A4", "SLC1A5", "SLC22A1", "SLC35B1", "SLC35D1", "SLC46A3", 
"SLC6A12", "SLC6A6", "SMOX", "SPINT2", "SSR3", "TAT", "TDO2", 
"TGFB2", "TKFC", "TMBIM6", "TMEM176B", "TMEM97", "TNFRSF1A", 
"TPST1", "TTPA", "TYR", "UGDH", "UPB1", "UPP1", "VNN1", "VTN", 
"XDH"), Lipoprotein = c("A2M", "ABCA1", "ABCG1", "ALB", "AMN", 
"ANGPTL3", "ANGPTL4", "ANGPTL8", "AP2A1", "AP2A2", "AP2B1", "AP2M1", 
"AP2S1", "APOA1", "APOA2", "APOA4", "APOA5", "APOB", "APOBR", 
"APOC1", "APOC2", "APOC3", "APOC4", "APOE", "APOF", "BMP1", "CES3", 
"CETP", "CIDEC", "CLTA", "CLTC", "CREB3L3", "CUBN", "FGF21", 
"FURIN", "GPIHBP1", "HDLBP", "LCAT", "LDLR", "LDLRAP1", "LIPA", 
"LIPC", "LIPG", "LMF1", "LMF2", "LPA", "LPL", "LSR", "MBTPS1", 
"MBTPS2", "MTTP", "MYLIP", "NCEH1", "NPC1", "NPC2", "NR1H2", 
"NR1H3", "P4HB", "PCSK5", "PCSK6", "PCSK9", "PLTP", "PRKACA", 
"PRKACB", "PRKACG", "RPS27A", "SAR1B", "SCARB1", "SOAT1", "SOAT2", 
"UBA52", "UBB", "UBC", "VLDLR", "ZDHHC8"), Fatty_acid = c("AADAT", 
"ACAA1", "ACAA2", "ACADL", "ACADM", "ACADS", "ACADVL", "ACAT2", 
"ACO2", "ACOT2", "ACOT8", "ACOX1", "ACSL1", "ACSL4", "ACSL5", 
"ACSM3", "ACSS1", "ADH1C", "ADH7", "ADIPOR2", "ADSL", "ALAD", 
"ALDH1A1", "ALDH3A1", "ALDH3A2", "ALDH9A1", "ALDOA", "AOC3", 
"APEX1", "AQP7", "AUH", "BCKDHB", "BLVRA", "BMPR1B", "BPHL", 
"CA2", "CA4", "CA6", "CBR1", "CBR3", "CD1D", "CD36", "CEL", "CIDEA", 
"CPOX", "CPT1A", "CPT2", "CRAT", "CRYZ", "CYP1A1", "CYP4A11", 
"CYP4A22", "D2HGDH", "DECR1", "DHCR24", "DLD", "DLST", "ECH1", 
"ECHS1", "ECI1", "ECI2", "EHHADH", "ELOVL5", "ENO2", "ENO3", 
"EPHX1", "ERP29", "ETFDH", "FABP1", "FABP2", "FASN", "FH", "FMO1", 
"G0S2", "GABARAPL1", "GAD2", "GAPDHS", "GCDH", "GLUL", "GPD1", 
"GPD2", "GRHPR", "GSTZ1", "H2AZ1", "HADH", "HADHB", "HAO2", "HCCS", 
"HIBCH", "HMGCL", "HMGCS1", "HMGCS2", "HPGD", "HSD17B10", "HSD17B11", 
"HSD17B4", "HSD17B7", "HSDL2", "HSP90AA1", "HSPH1", "IDH1", "IDH3B", 
"IDH3G", "IDI1", "IL4I1", "INMT", "KMT5A", "LDHA", "LGALS1", 
"LTC4S", "MAOA", "MCEE", "MDH1", "MDH2", "ME1", "METAP1", "MGLL", 
"MIF", "MIX23", "MLYCD", "NBN", "NCAPH2", "NSDHL", "NTHL1", "ODC1", 
"OSTC", "PCBD1", "PDHA1", "PDHB", "PPARA", "PRDX6", "PSME1", 
"PTPRG", "PTS", "RAP1GDS1", "RDH11", "RDH16", "REEP6", "RETSAT", 
"S100A10", "SDHA", "SDHC", "SDHD", "SERINC1", "SLC22A5", "SMS", 
"SUCLA2", "SUCLG1", "SUCLG2", "TDO2", "TP53INP2", "UBE2L6", "UGDH", 
"UROD", "UROS", "VNN1", "XIST", "YWHAH"), Urea = c("ARG1", "ARG2", 
"ASL", "ASS1", "CPS1", "NAGS", "NMRAL1", "OTC", "SLC25A15", "SLC25A2"
), Bile_acid = c("ABCA1", "ABCA2", "ABCA3", "ABCA4", "ABCA5", 
"ABCA6", "ABCA8", "ABCA9", "ABCD1", "ABCD2", "ABCD3", "ABCG4", 
"ABCG8", "ACSL1", "ACSL5", "AGXT", "AKR1D1", "ALDH1A1", "ALDH8A1", 
"ALDH9A1", "AMACR", "APOA1", "AQP9", "AR", "ATXN1", "BBOX1", 
"BCAR3", "BMP6", "CAT", "CH25H", "CROT", "CYP27A1", "CYP39A1", 
"CYP46A1", "CYP7A1", "CYP7B1", "CYP8B1", "DHCR24", "DIO1", "DIO2", 
"EFHC1", "EPHX2", "FADS1", "FADS2", "FDXR", "GC", "GCLM", "GNMT", 
"GNPAT", "GSTK1", "HACL1", "HAO1", "HSD17B11", "HSD17B4", "HSD17B6", 
"HSD3B1", "HSD3B7", "IDH1", "IDH2", "IDI1", "ISOC1", "KLF1", 
"LCK", "LIPE", "LONP2", "MLYCD", "NEDD4", "NPC1", "NR0B2", "NR1H4", 
"NR1I2", "NR3C2", "NUDT12", "OPTN", "PAOX", "PECR", "PEX1", "PEX11A", 
"PEX11G", "PEX12", "PEX13", "PEX16", "PEX19", "PEX26", "PEX6", 
"PEX7", "PFKM", "PHYH", "PIPOX", "PNPLA8", "PRDX5", "PXMP2", 
"RBP1", "RETSAT", "RXRA", "RXRG", "SCP2", "SERPINA6", "SLC22A18", 
"SLC23A1", "SLC23A2", "SLC27A2", "SLC27A5", "SLC29A1", "SLC35B2", 
"SLCO1A2", "SOAT2", "SOD1", "SULT1B1", "SULT2B1", "TFCP2L1", 
"TTR"), Secretion = c("ABCA1", "ADAM10", "ANP32E", "AP1G1", "AP2B1", 
"AP2M1", "AP2S1", "AP3B1", "AP3S1", "ARCN1", "ARF1", "ARFGAP3", 
"ARFGEF1", "ARFGEF2", "ARFIP1", "ATP1A1", "ATP6V1B1", "ATP6V1H", 
"ATP7A", "BET1", "BNIP3", "CAV2", "CD63", "CLCN3", "CLN5", "CLTA", 
"CLTC", "COG2", "COPB1", "COPB2", "COPE", "CTSC", "DNM1L", "DOP1A", 
"DST", "EGFR", "ERGIC3", "GALC", "GBF1", "GLA", "GNAS", "GOLGA4", 
"GOSR2", "ICA1", "IGF2R", "KIF1B", "KRT18", "LAMP2", "LMAN1", 
"M6PR", "MAPK1", "MON2", "NAPA", "NAPG", "OCRL", "PAM", "PPT1", 
"RAB14", "RAB22A", "RAB2A", "RAB5A", "RAB9A", "RER1", "RPS6KA3", 
"SCAMP1", "SCAMP3", "SCRN1", "SEC22B", "SEC24D", "SEC31A", "SGMS1", 
"SH3GL2", "SNAP23", "SNX2", "SOD1", "SSPN", "STAM", "STX12", 
"STX16", "STX7", "TMED10", "TMED2", "TMX1", "TOM1L1", "TPD52", 
"TSG101", "TSPAN8", "USO1", "VAMP3", "VAMP4", "VAMP7", "VPS45", 
"VPS4B", "YIPF6", "YKT6", "ZW10"))

aliases <- c(CCN1 = 'CYR61', CCN2 = 'CTGF', G6PC = 'G6PC1')
resolve <- function(z) if (z %in% rownames(counts)) z else if (z %in% names(aliases) && aliases[[z]] %in% rownames(counts)) aliases[[z]] else z
mapped_sets <- lapply(raw_sets, function(z) unique(vapply(z, resolve, character(1))))
sets <- lapply(mapped_sets, intersect, y = rownames(counts))
stopifnot(all(lengths(sets) >= 5))
det <- Matrix::rowSums(counts > 0)
membership <- do.call(rbind, lapply(seq_len(nrow(spec)), function(i) {
  k <- spec$key[i]
  zz <- data.frame(key = k, pathway = spec$label[i], database = spec$database[i], gs_name = spec$gs_name[i],
    db_version = '2025.1.Hs',
    source_url = spec$source_url[i], database_gene = raw_sets[[k]],
    RNA_gene = vapply(raw_sets[[k]], resolve, character(1)))
  zz$in_RNA_matrix <- zz$RNA_gene %in% rownames(counts)
  zz$detected_cells <- unname(det[zz$RNA_gene])
  zz$used_in_score <- zz$in_RNA_matrix
  zz
}))
csv(membership, 'pathway_complete_gene_membership')
coverage <- do.call(rbind, lapply(spec$key, function(k) data.frame(key = k, reference_genes = length(raw_sets[[k]]),
    in_RNA_matrix = length(sets[[k]]), detected_any_cell = sum(det[sets[[k]]] > 0),
    detected_in_at_least_1pct = sum(det[sets[[k]]] >= ceiling(.01 * ncol(counts))))))
coverage <- merge(spec[, c('key', 'label', 'database')], coverage, by = 'key', sort = FALSE)
coverage <- coverage[match(spec$key, coverage$key), ]; csv(coverage, 'pathway_coverage')
writeLines(unlist(lapply(seq_len(nrow(spec)), function(i) c(
  paste(spec$label[i], spec$gs_name[i], sep = ' | '), paste(raw_sets[[spec$key[i]]], collapse = ', '), ''))),
  file.path(OUT, 'Pathway_gene_lists.txt'))
csv(data.frame(gene = rownames(counts)), 'RNA_scoring_gene_universe')

# UCell ranks all genes within each cell; no integrated-expression values or axis-wise scaling.
# Ranks are invariant to per-cell CP10k / log1p transformations. Do not smooth across neighbors.
score_at <- function(mr) {
  msg('UCell maxRank=', mr)
  set.seed(SEED)
  z <- ScoreSignatures_UCell(matrix = counts, features = sets, maxRank = mr,
      name = '', chunk.size = 250, ncores = 1, BPPARAM = BiocParallel::SerialParam(),
      ties.method = 'average', force.gc = TRUE)
  z <- as.data.frame(z)[cells$cell, spec$key, drop = FALSE]
  stopifnot(identical(rownames(z), cells$cell), all(is.finite(as.matrix(z))),
            all(as.matrix(z) >= 0), all(as.matrix(z) <= 1))
  z
}
sc <- score_at(1500L)
csv(data.frame(cells, sc), 'per_cell_UCell_scores')
summarize_scores <- function(z, mr) do.call(rbind, lapply(spec$key, function(k) do.call(rbind,
  lapply(levels(g), function(gg) {v <- z[g == gg, k]; data.frame(key = k, pathway = spec$label[match(k, spec$key)],
     condition = gg, n = length(v), maxRank = mr, mean_UCell = mean(v), median_UCell = median(v),
     q25 = unname(quantile(v, .25)), q75 = unname(quantile(v, .75)), sd_cell = sd(v))}))))
summ <- summarize_scores(sc, 1500L)
csv(summ, 'pathway_group_summary')
sens <- rbind(summ, summarize_scores(score_at(1000L), 1000L), summarize_scores(score_at(2500L), 2500L))
csv(sens, 'maxRank_sensitivity')
effects <- do.call(rbind, lapply(spec$key, function(k) {
  s <- summ[summ$key == k, ]; b <- s$mean_UCell[s$condition == 'BPCGM']; h <- s$mean_UCell[s$condition == 'HepDiff']
  deltas <- vapply(c(1000L, 1500L, 2500L), function(mr) {
    dd <- sens[sens$key == k & sens$maxRank == mr, ]; dd$mean_UCell[dd$condition == 'HepDiff'] - dd$mean_UCell[dd$condition == 'BPCGM']
  }, numeric(1))
  data.frame(key = k, pathway = spec$label[match(k, spec$key)], mean_Biphenotypic = b, mean_dHep = h,
    delta_dHep_minus_Biphenotypic = h - b, mean_ratio_dHep_over_Biphenotypic = h / b,
    direction = ifelse(h > b, 'Higher in dHep', 'Lower in dHep'),
    direction_stable_across_maxRank = length(unique(sign(deltas))) == 1,
    delta_maxRank1000 = deltas[1], delta_maxRank1500 = deltas[2], delta_maxRank2500 = deltas[3])
}))
csv(effects, 'pathway_effects')
qc <- do.call(rbind, lapply(spec$key, function(k) do.call(rbind, lapply(levels(g), function(gg) {
  ii <- g == gg; data.frame(key = k, condition = gg, median_detected_genes = median(depth[ii]),
    spearman_UCell_vs_detected_genes = cor(sc[ii, k], depth[ii], method = 'spearman'),
    spearman_UCell_vs_UMIs = cor(sc[ii, k], lib[ii], method = 'spearman'))
}))))
csv(qc, 'detection_depth_QC')
# Complete per-gene RNA evidence, including zeros. No favorable-gene filtering.
gg <- unique(unlist(sets))
cp <- counts[gg, , drop = FALSE] %*% Diagonal(x = 10000 / lib); dimnames(cp) <- list(gg, cells$cell)
gene_expr <- do.call(rbind, lapply(levels(g), function(gr) {
  ii <- which(g == gr); data.frame(RNA_gene = gg, condition = gr,
    mean_CP10k = Matrix::rowMeans(cp[, ii, drop = FALSE]),
    percent_detected = 100 * Matrix::rowMeans(counts[gg, ii, drop = FALSE] > 0))
}))
csv(merge(membership, gene_expr, by = 'RNA_gene', all.x = TRUE), 'pathway_gene_expression')
overlap <- do.call(rbind, lapply(names(sets), function(a) do.call(rbind, lapply(names(sets), function(b)
  data.frame(pathway1 = a, pathway2 = b, intersection = length(intersect(sets[[a]], sets[[b]])),
             Jaccard = length(intersect(sets[[a]], sets[[b]])) / length(union(sets[[a]], sets[[b]])))))))
csv(overlap, 'pathway_overlap')
rm(cp, counts); invisible(gc())

# 1. Same stored UMAP, all cells; random drawing order avoids preferentially hiding one group.
msg('Draw UMAP and radar')
set.seed(SEED); draw <- cells[sample(nrow(cells)), ]
legend_lab <- c(BPCGM = 'Biphenotypic cells  |  n = 5,044', HepDiff = 'dHep  |  n = 3,610')
base <- theme_classic(base_size = 10, base_family = 'Arial') + theme(
  plot.title = element_text(size = 13, face = 'bold', colour = '#203447'),
  plot.subtitle = element_text(size = 9, colour = '#647484', margin = margin(b = 8)),
  plot.caption = element_text(size = 8, colour = '#647484', hjust = 0, margin = margin(t = 9)),
  legend.position = 'bottom', legend.title = element_blank(), legend.text = element_text(size = 9),
  plot.margin = margin(12, 14, 10, 14))
p_um <- ggplot(draw, aes(UMAP_1, UMAP_2, colour = condition)) +
  geom_point(size = .28, alpha = .83, shape = 16, stroke = 0) +
  scale_colour_manual(values = palette, breaks = names(palette), labels = legend_lab) +
  coord_fixed(ratio = 1) + base +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        axis.line = element_blank(), axis.title = element_text(size = 9, face = 'bold'),
        legend.direction = 'vertical', legend.key.height = grid::unit(4, 'mm')) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(title = 'Culture condition', subtitle = 'Before and after hepatic induction',
       x = 'UMAP 1', y = 'UMAP 2')
ggsave(file.path(OUT, 'Figure_Culture_condition_DimPlot.pdf'), p_um,
       width = 5.1, height = 5.0, device = cairo_pdf, family = 'Arial', bg = 'white')
ggsave(file.path(OUT, 'Figure_Culture_condition_DimPlot.png'), p_um,
       width = 5.1, height = 5.0, dpi = 350, bg = 'white')

# 2. Shared untransformed score scale, not percent maturity; same axes in both conditions.
theta <- pi / 2 - (0:5) * pi / 3
rad <- summ; rad$axis <- match(rad$key, spec$key)
top <- max(.1, ceiling(max(rad$mean_UCell) / .05) * .05)
ring_values <- seq(.05, top, by = .05)
grid_df <- do.call(rbind, lapply(ring_values, function(v) data.frame(
  x = v / top * cos(c(theta, theta[1])), y = v / top * sin(c(theta, theta[1])), ring = v)))
spokes <- data.frame(x = cos(theta), y = sin(theta))
rad$x <- rad$mean_UCell / top * cos(theta[rad$axis]); rad$y <- rad$mean_UCell / top * sin(theta[rad$axis])
rad <- rad[order(match(rad$condition, names(palette)), rad$axis), ]
rad$condition <- factor(rad$condition, levels = names(palette))
closed <- do.call(rbind, lapply(split(rad, rad$condition), function(d) rbind(d, d[1, ])))
lab <- data.frame(x = 1.13 * cos(theta), y = 1.13 * sin(theta), label = spec$display,
                  hj = c(.5, 0, 0, .5, 1, 1), vj = c(0, .5, .5, 1, .5, .5))
# Put exact score labels beside the lower spoke, away from the plotted profiles.
ticks <- data.frame(x = rep(.07, length(ring_values)),
                    y = -ring_values / top, label = sprintf('%.2f', ring_values))
p_rad <- ggplot() +
  geom_path(data = grid_df, aes(x, y, group = ring), colour = '#D7DFE4', linewidth = .40) +
  geom_polygon(data = spokes, aes(x, y), fill = NA, colour = '#99A8B2', linewidth = .55) +
  geom_segment(data = spokes, aes(x = 0, y = 0, xend = x, yend = y), colour = '#D7DFE4', linewidth = .35) +
  geom_polygon(data = rad, aes(x, y, group = condition, fill = condition), alpha = .11, colour = NA) +
  geom_path(data = closed, aes(x, y, group = condition, colour = condition), linewidth = 1.0) +
  geom_point(data = rad, aes(x, y, colour = condition, shape = condition), size = 2.7, fill = 'white', stroke = .9) +
  geom_label(data = ticks, aes(x, y, label = label), size = 2.65, family = 'Arial',
             colour = '#6D7C89', fill = '#FFFFFFDA', label.size = 0,
             label.padding = grid::unit(.07, 'lines')) +
  annotate('text', x = .06, y = .025, label = '0', family = 'Arial', size = 2.65, colour = '#6D7C89') +
  geom_text(data = lab, aes(x, y, label = label, hjust = hj, vjust = vj),
            family = 'Arial', fontface = 'bold', size = 3.35, lineheight = 1.03, colour = '#203447') +
  scale_colour_manual(values = palette, labels = group_labels, breaks = names(palette)) +
  scale_fill_manual(values = palette, labels = group_labels, breaks = names(palette)) +
  scale_shape_manual(values = c(BPCGM = 21, HepDiff = 22), labels = group_labels, breaks = names(palette)) +
  coord_fixed(xlim = c(-1.8, 1.8), ylim = c(-1.42, 1.47), expand = FALSE, clip = 'off') +
  theme_void(base_family = 'Arial') + theme(
    plot.title = element_text(size = 13, face = 'bold', colour = '#203447'),
    plot.subtitle = element_text(size = 9, colour = '#647484', margin = margin(t = 4, b = 0)),
    plot.caption = element_text(size = 8, colour = '#647484', hjust = 0, margin = margin(t = 9)),
    legend.position = 'bottom', legend.text = element_text(size = 9),
    legend.key.width = grid::unit(10, 'mm'), legend.key.height = grid::unit(5, 'mm'),
    plot.margin = margin(12, 16, 10, 16)) +
  labs(title = 'Hepatic functional program profile',
    subtitle = sprintf('Six database gene sets | mean RNA UCell score | outer ring = %.2f', top),
    colour = NULL, fill = NULL, shape = NULL,
    caption = 'Shared raw-score scale; not percentage maturity or measured functional capacity.\nMSigDB Hallmark / Reactome 2025.1.Hs | one independent culture sample per condition.')
ggsave(file.path(OUT, 'Figure_Hepatic_function_radar.pdf'), p_rad,
       width = 6.6, height = 5.7, device = cairo_pdf, family = 'Arial', bg = 'white')
ggsave(file.path(OUT, 'Figure_Hepatic_function_radar.png'), p_rad,
       width = 6.6, height = 5.7, dpi = 350, bg = 'white')
saveRDS(list(cells = cells, spec = spec, genes = sets, scores = sc, summary = summ,
             effects = effects, coverage = coverage, maxRank_sensitivity = sens, radial_max = top,
             palette = palette, input = input, seed = SEED), file.path(OUT, 'figure_source_data.rds'))
csv(data.frame(parameter = c('seed', 'reduction', 'RNA_layer', 'UCell_maxRank', 'UCell_version',
  'radial_max', 'axis_wise_rescaling', 'smoothing', 'source_cells_modified'),
  value = c(SEED, 'umap_rpca (unchanged)', 'counts', 1500, as.character(packageVersion('UCell')),
             top, 'none', 'none', 'no')), 'analysis_parameters')
capture.output(sessionInfo(), file = file.path(OUT, 'sessionInfo.txt'))

# Section 2: hepatocyte program score and marker RNA expression.
suppressPackageStartupMessages({library(Seurat);library(Matrix)})
OUT <- file.path(RESULTS, 'features')
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
set.seed(20261026L)
tab <- function(x, f) write.csv(x, file.path(OUT, f), row.names=FALSE, na='')
x <- readRDS(INPUT)
meta <- x[[]]
ra <- x[['RNA']]
if (!'counts' %in% Layers(ra)) ra <- JoinLayers(ra, layers='counts', new='counts')
counts <- LayerData(ra, layer='counts')[,colnames(x),drop=FALSE]
uv <- Embeddings(x, 'umap_rpca')[colnames(counts),1:2,drop=FALSE]
stopifnot(identical(rownames(meta),colnames(counts)), identical(rownames(uv),colnames(counts)),
  !anyDuplicated(colnames(counts)), all(is.finite(uv)), all(counts@x>=0),
  all(counts@x==round(counts@x)), all(Matrix::colSums(counts)>0),
  sum(meta$harmonized_condition=='BPCGM')==5044L, sum(meta$harmonized_condition=='HepDiff')==3610L)
count_sha <- digest::digest(counts, algo='sha256')
capture.output({print(dim(x));print(Assays(x));print(Layers(ra));print(Reductions(x));
  print(table(meta$sample,meta$harmonized_condition))},file=file.path(OUT,'input_audit.txt'))
rm(x,ra);invisible(gc())
cliff <- function(h,b) {
  n <- length(h); m <- length(b)
  2*(sum(rank(c(h,b), ties.method='average')[seq_len(n)])-n*(n+1)/2)/(n*m)-1
}
rna <- counts %*% Matrix::Diagonal(x=10000/Matrix::colSums(counts))
dimnames(rna) <- dimnames(counts)
rna@x <- log1p(rna@x)
CANDIDATES <- c('ALB','ASGR1','ASGR2','FABP1','SERPINA1','TTR','CPS1','ARG1','OTC','ASS1',
 'ASL','CYP3A4','CYP1A2','CYP2E1','CYP2C9','CYP7A1','UGT1A1','SLC10A1','ABCB11',
 'PCK1','G6PC','ALDOB','APOA1','APOA2','APOB','RBP4','TF','HP','AMBP')
group <- as.character(meta$harmonized_condition)
candidate <- do.call(rbind,lapply(CANDIDATES,function(g) {
  if(!g %in% rownames(rna)) return(data.frame(gene=g,detected_in_object=FALSE,
    n_BPCGM=sum(group=='BPCGM'),n_HepDiff=sum(group=='HepDiff'),
    mean_log1pCP10k_BPCGM=NA_real_,mean_log1pCP10k_HepDiff=NA_real_,
    median_log1pCP10k_BPCGM=NA_real_,median_log1pCP10k_HepDiff=NA_real_,
    difference_HepDiff_minus_BPCGM=NA_real_,mean_CP10k_BPCGM=NA_real_,mean_CP10k_HepDiff=NA_real_,
    percent_detected_BPCGM=NA_real_,percent_detected_HepDiff=NA_real_,
    Cliff_delta_HepDiff_minus_BPCGM=NA_real_))
  v <- as.numeric(rna[g,]); h <- v[group=='HepDiff']; b <- v[group=='BPCGM']
  data.frame(gene=g,detected_in_object=TRUE,
    n_BPCGM=length(b),n_HepDiff=length(h),
    mean_log1pCP10k_BPCGM=mean(b),mean_log1pCP10k_HepDiff=mean(h),
    median_log1pCP10k_BPCGM=median(b),median_log1pCP10k_HepDiff=median(h),
    difference_HepDiff_minus_BPCGM=mean(h)-mean(b),
    mean_CP10k_BPCGM=mean(expm1(b)),mean_CP10k_HepDiff=mean(expm1(h)),
    percent_detected_BPCGM=mean(b>0)*100,percent_detected_HepDiff=mean(h>0)*100,
    Cliff_delta_HepDiff_minus_BPCGM=cliff(h,b))
}))
tab(candidate,'candidate_marker_RNA_effects.csv')
SIGNATURE <- c('ALB','TTR','APOA1','APOA2','ASGR1','ASGR2','HNF4A','HNF1A','CEBPA',
 'SERPINA1','HP','FABP1','AMBP','TF','RBP4')
programs <- list(Hepatocyte_program=SIGNATURE,
 Hepatocyte_without_displayed=setdiff(SIGNATURE,c('ALB','ASGR1','FABP1','SERPINA1','UGT1A1')))
used <- lapply(programs,intersect,y=rownames(counts))
tab(do.call(rbind,lapply(names(programs),function(n) data.frame(program=n,
 gene=programs[[n]],present=programs[[n]] %in% rownames(counts),
 definition='Prior prespecified hepatocyte identity/program signature, v2026-10-26',
 method=paste0('UCell ',packageVersion('UCell'),', RNA counts, maxRank 1500')))),'program_gene_manifest.csv')
message('Recompute RNA UCell programs: ',Sys.time())
scores <- UCell::ScoreSignatures_UCell(counts,features=used,maxRank=1500,ncores=1,
 BPPARAM=BiocParallel::SerialParam(),chunk.size=200,name='_UCell')
scores <- as.data.frame(scores[colnames(counts),,drop=FALSE])
tab(data.frame(program=names(used),defined_genes=lengths(programs),detected_genes=lengths(used)),
 'program_coverage.csv')
tab(do.call(rbind,lapply(names(scores),function(n){
 v <- scores[[n]];h<-v[group=='HepDiff'];b<-v[group=='BPCGM'];
 data.frame(program=n,mean_BPCGM=mean(b),mean_HepDiff=mean(h),
  median_BPCGM=median(b),median_HepDiff=median(h),difference=mean(h)-mean(b),Cliff_delta=cliff(h,b))})),
 'program_score_effects.csv')
tab(as.data.frame(table(sample=meta$sample,condition=group)),'sample_condition_counts.csv')
tab(do.call(rbind,lapply(intersect(CANDIDATES,rownames(rna)),function(g) {
 do.call(rbind,lapply(unique(paste(meta$sample,group,sep='::')),function(s) {
  ii<-which(paste(meta$sample,group,sep='::')==s);v<-as.numeric(rna[g,ii]);
  data.frame(gene=g,sample=as.character(meta$sample[ii[1]]),condition=group[ii[1]],
   n_cells=length(ii),mean_log1pCP10k=mean(v),mean_CP10k=mean(expm1(v)),percent_detected=100*mean(v>0))}))})),
 'candidate_marker_per_sample.csv')
tab(data.frame(input=INPUT,md5=unname(tools::md5sum(INPUT))), 'input_file_manifest.csv')
cell_data <- data.frame(cell=colnames(counts),condition=group,sample=meta$sample,
 UMAP1=uv[,1],UMAP2=uv[,2],scores,check.names=FALSE)
tab(cell_data,'cell_scores_coordinates.csv')
saveRDS(list(cells=cell_data,marker_RNA=as.matrix(rna[intersect(CANDIDATES,rownames(rna)),,drop=FALSE]),
 candidate_effects=candidate,counts_sha256=count_sha),file.path(OUT,'plot_inputs.rds'),compress=FALSE)
capture.output(sessionInfo(),file=file.path(OUT,'sessionInfo_analysis.txt'))
message('T audit and scores complete: ',Sys.time())

# The five genes were chosen after candidate audit, from established hepatic
# functions, requiring a positive pooled RNA effect and substantial detection.
suppressPackageStartupMessages({library(ggplot2);library(ggrastr)})
z <- readRDS(file.path(OUT,'plot_inputs.rds'))
genes <- c('ALB','ASGR1','FABP1','SERPINA1','UGT1A1')
selected <- z$candidate_effects[match(genes,z$candidate_effects$gene),]
selected$positive_mean_RNA_effect <- selected$difference_HepDiff_minus_BPCGM>0
selected$positive_linear_CP10k_effect <- selected$mean_CP10k_HepDiff>selected$mean_CP10k_BPCGM
selected$positive_detection_effect <- selected$percent_detected_HepDiff>selected$percent_detected_BPCGM
selected$HepDiff_detection_at_least_50percent <- selected$percent_detected_HepDiff>=50
selected$function_description <- c('Secreted albumin; plasma protein synthesis and transport',
 'Hepatic asialoglycoprotein receptor; glycoprotein uptake',
 'Intracellular fatty-acid binding and trafficking',
 'Secreted alpha-1-antitrypsin; protease-inhibitory secretory function',
 'Bilirubin glucuronidation; phase-II metabolism')
stopifnot(all(selected$positive_mean_RNA_effect),all(selected$positive_linear_CP10k_effect),
 all(selected$positive_detection_effect),all(selected$HepDiff_detection_at_least_50percent))
write.csv(selected,file.path(OUT,'selected_marker_RNA_effects.csv'),row.names=FALSE)
features <- c('Hepatocyte program',genes)
vals <- c(list('Hepatocyte program'=z$cells$Hepatocyte_program_UCell),
 setNames(lapply(genes,function(g)as.numeric(z$marker_RNA[g,])),genes))
limits <- list()
dat <- do.call(rbind,lapply(features,function(f){
 v<-vals[[f]];stopifnot(all(is.finite(v)),all(v>=0));cap<-unname(quantile(v,.99,type=7))
 stopifnot(cap>0)
 limits[[f]]<<-data.frame(feature=f,source=if(f=='Hepatocyte program')
  'UCell score on original RNA counts; maxRank=1500' else 'RNA log1p(CP10k)',
  lower=0,pooled_99percentile=cap,clipped_cells=sum(v>cap),zero_cells=sum(v==0),total_cells=length(v))
 data.frame(z$cells[,c('cell','condition','sample','UMAP1','UMAP2')],feature=f,
  raw_value=v,relative_level=pmin(v/cap,1))
}))
dat$feature <- factor(dat$feature,levels=features)
# Single fixed rule for every panel. All cells retained; high values drawn last.
dat <- dat[order(dat$relative_level,dat$cell),]
strip_labels <- c('Hepatocyte program'="bold('Hepatocyte program')",
                 setNames(paste0("bolditalic('",genes,"')"),genes))
# Same four-colour map and stop locations as the reference Figure2 feature plots.
palette <- c('#E6E6E6','#74ADD1','#FEE090','#D73027')
stops <- c(0,.25,.65,1)
p <- ggplot(dat,aes(UMAP1,UMAP2,colour=relative_level)) +
  ggrastr::geom_point_rast(size=.75,shape=16,stroke=0,alpha=.9,raster.dpi=600) +
  facet_wrap(~feature,ncol=3,labeller=as_labeller(strip_labels,default=label_parsed)) +
  coord_fixed(expand=TRUE) +
  scale_colour_gradientn(colours=palette,values=stops,limits=c(0,1),
    breaks=c(0,.25,.5,.75,1),labels=c('0.00','0.25','0.50','0.75','1.00'),name='Relative\nlevel') +
  guides(colour=guide_colourbar(title.position='top',barheight=grid::unit(31,'mm'),
    barwidth=grid::unit(3.2,'mm'),ticks.colour='white',frame.colour=NA)) +
  theme_void(base_size=8,base_family='Arial') +
  theme(strip.background=element_rect(fill='#F2F2F2',colour=NA),
    strip.text=element_text(size=8,colour='#252525',margin=margin(3.5,0,3.5,0)),
    panel.spacing.x=grid::unit(1.5,'mm'),panel.spacing.y=grid::unit(2,'mm'),
    legend.title=element_text(size=8,face='bold'),legend.text=element_text(size=8),
    legend.box.margin=margin(0,0,0,3),plot.margin=margin(3,3,3,3))
pdf <- file.path(OUT,'T_Hepatocyte_program_and_function_markers_refined.pdf')
ggsave(pdf,p,width=8.4,height=4.8,device=cairo_pdf,bg='white')
ggsave(sub('[.]pdf$','.png',pdf),p,width=8.4,height=4.8,dpi=350,bg='white')

write.csv(dat,file.path(OUT,'T_feature_source_data.csv'),row.names=FALSE)
write.csv(do.call(rbind,limits),file.path(OUT,'colour_scaling.csv'),row.names=FALSE)
write.csv(data.frame(feature=features,cells_per_panel=vapply(features,function(f)sum(dat$feature==f),1L)),
          file.path(OUT,'plot_integrity_checks.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(OUT,'sessionInfo_plot.txt'))


writeLines(capture.output(sessionInfo()), file.path(RESULTS, 'sessionInfo.txt'))
write.csv(data.frame(package = packages, version = vapply(packages, function(p) as.character(packageVersion(p)), '')),
          file.path(RESULTS, 'package_versions.csv'), row.names = FALSE)
message('Results saved to: ', normalizePath(RESULTS, winslash = '/', mustWork = TRUE))

