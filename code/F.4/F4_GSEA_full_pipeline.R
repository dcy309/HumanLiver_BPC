# =============================================================================
# Fig.4 肝实质分化功能 GSEA：原始 count -> DESeq2 -> GSEA -> 曲线 + 热图
# 整理日期：2026-10-22；文件编码：UTF-8
#
# 用法：在 RStudio 打开本文件，检查下方 CONFIG 后点击 Source。
# 或：Rscript F4_GSEA_full_pipeline.R
# Windows若source提示invalid input且Sys.getlocale("LC_CTYPE")为C，先运行：
# Sys.setlocale("LC_CTYPE", ".UTF-8")，再source本文件（encoding="UTF-8"）。
# 只依赖 count_all.csv 和固定的本地 MSigDB RDS，不依赖之前的分析结果。
# 默认新建带时间戳的输出目录，不覆盖原来的图、PPT 或统计结果。
#
# 重要说明：
# 1. 复现原 ~group 模型，未配对、无 batch 校正。07/10/27 仅为显示名称，
#    不能据此推断供者配对。三个 dHep 的培养条件不同，仍按原分析合为一组。
# 2. GSEA 使用全部有限 Wald statistic，不先按差异 P 值筛选基因。
# 3. BH-FDR 针对原有全部数据库集合 + 3 个自定义集合计算，不只检验展示的7条。
# 4. 7条是既有图的固定展示名单，并非7条均事先预注册。
#    糖代谢通路是原分析的后续探索性筛选；糖原储存阴性结果保留在审计表中。
# 5. 自定义集合表达的是功能假设；糖代谢集合并不特异于成熟肝细胞。
#    富集结果是转录层面的支持，不能替代分泌/转运/酶活实验或证明小分子因果。
# 6. 热图仅展示12个（糖代谢15个）以内的 leading-edge 基因，曲线和统计量
#    始终使用完整、未删减的通路。不会通过调整集合成员或阈值获取显著性。
#
# 主要输出：
# tables/ 样本核对、QC、DESeq2全结果、全库GSEA、审计表、热图矩阵
# figures/GseaVis_reference/ 原先的大版 GseaVis 曲线+热图
# figures/F4_68x62mm/ 最近PPT同布局的小版曲线+热图，Arial 8 pt
# objects/ 完整分析对象、GSEA对象、绘图对象；sessionInfo.txt；run.log
#
# 安装示例（本工作目录的 _Rlib 已有依赖，不会自动联网或安装）：
# install.packages(c("BiocManager", "remotes", "ggplot2", "cowplot", "systemfonts"))
# BiocManager::install(c("DESeq2", "edgeR", "clusterProfiler", "BiocParallel"))
# remotes::install_github(
#   "junjunlab/GseaVis@dbedddc126936cb1f59527dede77a65a29e55e65")
# 推荐沿用现有 _Rlib。不同R/包版本的fgsea结果可有小幅随机差异。
# =============================================================================

CONFIG <- list(
  project_root = Sys.getenv("HEP_GSEA_ROOT", "F:/RFile/bulk RNA-seq/hep"),
  count_filename = "count_all.csv",
  msigdb_filename = "msigdb_human_collections_2026.1.rds",
  gene_column = "gene_name",
  external_last_column = 107L, # 与旧脚本相同：按输入CSV的完整列序号计数
  require_current_study = TRUE,
  seed = 20260918L,
  plot_supported_only = TRUE, # 仅对固定7条中NES>0且BH-FDR<.05者作主图；全部结果照存
  export_reference = TRUE,
  export_compact = TRUE,
  export_png = TRUE,
  export_svg = TRUE,
  dpi = 600L,
  font = "Arial",
  font_pt = 8,
  output_dir = Sys.getenv("HEP_GSEA_OUTPUT", ""), # 空值时自动创建新目录
  # 默认从头计算；仅在需重画本脚本已保存的对象时使用 replot。
  mode = Sys.getenv("HEP_GSEA_MODE", "from_raw"),
  cache_file = Sys.getenv("HEP_GSEA_CACHE", "")
)

sample_table <- function() {
  data.frame(
    sample = c("T063_BPCGM:read count", "T064_BPCGM:read count", "T065_BPCGM:read count",
               "hP_ALI_BCDIF", "hP_ALI_BPCGM", "PHH_GM"),
    display_name = c("BPC-07", "BPC-10", "BPC-27", "dHep-07", "dHep-10", "dHep-27"),
    # GseaVis内部避免用含连字符的列名参与表达式，显示时再转换。
    internal_label = c("BPC_07", "BPC_10", "BPC_27", "dHep_07", "dHep_10", "dHep_27"),
    group = factor(rep(c("Bipotent expansion", "ALI hepatocyte differentiation"), each = 3),
                   levels = c("Bipotent expansion", "ALI hepatocyte differentiation")),
    culture_format = c(rep("Expansion", 3), rep("ALI", 3)),
    condition = c(rep("BPCGM", 3), "BCDIF", "BPCGM", "PHH_GM"),
    stringsAsFactors = FALSE
  )
}

custom_gene_sets <- function() {
  # 保持旧检验族，包括未显著的糖原集合。不是根据本次表达方向删选成员。
  list(
    CUSTOM_HEPATIC_PLASMA_PROTEIN_SECRETION = c(
      "ALB", "TTR", "APOA1", "APOB", "SERPINA1", "TF", "FGA", "FGB", "FGG", "HP", "ORM1", "ORM2", "C3", "C4BPA"),
    CUSTOM_HEPATIC_UPTAKE_CANALICULAR_TRANSPORT = c(
      "SLCO1B1", "SLCO1B3", "SLC10A1", "SLC22A1", "ABCC2", "ABCB11", "ATP8B1", "ABCB4", "BAAT", "RDX", "TJP1"),
    CUSTOM_HEPATIC_GLYCOGEN_STORAGE = c(
      "GYS2", "UGP2", "GBE1", "GYG2", "PPP1R3B", "PPP1R3C", "PGM1", "SLC2A2")
  )
}

panel_registry <- function() {
  data.frame(
    panel = c("E", "G", "I", "K", "N", "P", "R"),
    ID = c("CUSTOM_HEPATIC_PLASMA_PROTEIN_SECRETION",
           "CUSTOM_HEPATIC_UPTAKE_CANALICULAR_TRANSPORT",
           "GOBP_CARBOHYDRATE_METABOLIC_PROCESS", "GOBP_UREA_CYCLE", "REACTOME_DRUG_ADME",
           "REACTOME_SYNTHESIS_OF_BILE_ACIDS_AND_BILE_SALTS", "REACTOME_PLASMA_LIPOPROTEIN_ASSEMBLY"),
    title = c("Hepatic plasma-protein secretion", "Hepatic uptake and canalicular transport",
              "Carbohydrate metabolic process", "Urea cycle",
              "Drug absorption, distribution, metabolism and excretion",
              "Bile acid and bile salt synthesis", "Plasma lipoprotein assembly"),
    stem = c("albumin_secretion", "icg_uptake_transport", "carbohydrate_metabolism", "urea_cycle",
             "drug_adme", "bile_acid_synthesis", "lipoprotein_assembly"),
    color = c("#7F8FB3", "#4F8F76", "#4F8C78", "#8A70A5", "#3F5F91", "#2F7D6A", "#C58A3A"),
    max_heatmap_genes = c(12L, 12L, 15L, 12L, 12L, 12L, 12L),
    stringsAsFactors = FALSE
  )
}

write_table <- function(x, path, rows = FALSE) {
  utils::write.csv(x, path, row.names = rows, na = "", fileEncoding = "UTF-8")
}

load_dependencies <- function(cfg) {
  local_lib <- file.path(cfg$project_root, "_Rlib")
  if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))
  needed <- c("DESeq2", "edgeR", "clusterProfiler", "GseaVis", "ggplot2", "cowplot",
              "BiocParallel", "SummarizedExperiment", "systemfonts")
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "),
                            ". See installation notes at the top of this script.")
  suppressPackageStartupMessages({
    library(DESeq2); library(edgeR); library(clusterProfiler)
    library(GseaVis); library(ggplot2); library(cowplot)
  })
  BiocParallel::register(BiocParallel::SerialParam())
  options(mc.cores = 1)
  if (.Platform$OS.type == "windows")
    grDevices::windowsFonts(Arial = grDevices::windowsFont("Arial"))
  if (!cfg$font %in% systemfonts::system_fonts()$family)
    stop("Required font is not installed: ", cfg$font)
  if (!capabilities("cairo")) stop("This R build needs Cairo support for vector PDFs.")
  ggplot2::theme_set(ggplot2::theme_bw(base_size = cfg$font_pt, base_family = cfg$font))
}

# ------------------------ 1. 原始数据与差异分析 -------------------------------
analyse_from_counts <- function(cfg, dirs, metadata) {
  count_file <- file.path(cfg$project_root, cfg$count_filename)
  msig_file <- file.path(cfg$project_root, cfg$msigdb_filename)
  if (!all(file.exists(c(count_file, msig_file)))) stop("Input count/MSigDB file missing.")
  hashes <- data.frame(file = normalizePath(c(count_file, msig_file), winslash = "/"),
                       md5 = unname(tools::md5sum(c(count_file, msig_file))))
  write_table(hashes, file.path(dirs$tables, "00_input_file_md5.csv"))
  raw <- utils::read.csv(count_file, check.names = FALSE, stringsAsFactors = FALSE)
  matching <- do.call(rbind, lapply(metadata$sample, function(s) {
    ix <- which(names(raw) == s)
    data.frame(sample = s, exact_matches = length(ix),
               column_index = if (length(ix) == 1) ix else NA_integer_,
               numeric = if (length(ix) == 1) is.numeric(raw[[ix]]) else FALSE,
               current_study = if (length(ix) == 1) ix > cfg$external_last_column else FALSE)
  }))
  cat("\n=== Exact sample matching (before statistical analysis) ===\n")
  print(matching, row.names = FALSE)
  write_table(matching, file.path(dirs$tables, "01_exact_sample_matching.csv"))
  if (any(matching$exact_matches != 1L) || any(!matching$numeric))
    stop("Missing, duplicated, or nonnumeric sample columns; see matching table.")
  if (cfg$require_current_study && any(!matching$current_study))
    stop("Some samples are not in the expected current-study columns (>107).")
  if (sum(names(raw) == cfg$gene_column) != 1L) stop("Gene symbol column missing/duplicated.")
  gene_original <- as.character(raw[[cfg$gene_column]])
  gene <- toupper(trimws(gene_original))
  if (mean(grepl("^ENSG[0-9]", gene), na.rm = TRUE) > .5)
    stop("Input appears to contain Ensembl IDs. Supply a validated gene-symbol column.")
  x <- as.matrix(raw[, metadata$sample, drop = FALSE])
  storage.mode(x) <- "double"
  if (any(!is.finite(x)) || any(x < 0)) stop("Counts must be finite and nonnegative.")
  non_integer <- sum(abs(x - round(x)) > 1e-8)
  if (non_integer > 0) stop("Noninteger counts detected (", non_integer,
                            "). Do not silently round normalized expression to raw counts.")
  valid <- !is.na(gene) & nzchar(gene)
  duplicate_rows <- sum(duplicated(gene[valid]))
  gene_audit <- data.frame(input_row = seq_along(gene), original = gene_original,
                            symbol = gene, valid_symbol = valid,
                            duplicate_symbol = duplicated(gene) | duplicated(gene, fromLast = TRUE))
  write_table(gene_audit, file.path(dirs$tables, "02_gene_symbol_audit.csv"))
  # 与原分析相同：重复symbol相加，保留该symbol全部计数，非随机保留第一行。
  x <- rowsum(x[valid, , drop = FALSE], group = gene[valid], reorder = FALSE)
  n_aggregated <- nrow(x)
  x <- x[rowSums(x) > 0, , drop = FALSE]
  if (any(x > .Machine$integer.max)) stop("Aggregated counts exceed R integer range.")
  # 只消除已通过1e-8整数容差验证的浮点表示误差，不将分数型表达量转换为counts。
  x <- round(x)
  storage.mode(x) <- "integer"
  qc <- data.frame(sample = metadata$sample, display_name = metadata$display_name,
                   library_size = colSums(x), detected_genes = colSums(x > 0))
  keep <- edgeR::filterByExpr(edgeR::DGEList(x, group = metadata$group), group = metadata$group)
  counts <- x[keep, , drop = FALSE]
  if (nrow(counts) < 1000) stop("Unexpectedly few expressed genes; inspect the count matrix.")
  filtering <- data.frame(
    metric = c("input_rows", "missing_symbol_rows_removed", "duplicate_rows_aggregated",
               "unique_symbols_before_zero_filter", "all_zero_symbols_removed",
               "genes_before_filterByExpr", "genes_after_filterByExpr", "noninteger_entries"),
    value = c(nrow(raw), sum(!valid), duplicate_rows, n_aggregated, n_aggregated - nrow(x),
              nrow(x), nrow(counts), non_integer))
  write_table(filtering, file.path(dirs$tables, "03_gene_filtering_counts.csv"))
  cat("\n=== Gene filtering ===\n"); print(filtering, row.names = FALSE)
  write_table(data.frame(gene_symbol = rownames(x), kept = keep),
              file.path(dirs$tables, "04_filterByExpr_gene_audit.csv"))
  coldata <- metadata; rownames(coldata) <- coldata$sample
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = ~ group)
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  res <- DESeq2::results(dds, contrast = c("group", "ALI hepatocyte differentiation", "Bipotent expansion"),
                         alpha = 0.05)
  de <- data.frame(gene_symbol = rownames(res), baseMean = res$baseMean,
                   log2FoldChange = res$log2FoldChange, lfcSE = res$lfcSE,
                   stat = res$stat, pvalue = res$pvalue, padj = res$padj)
  write_table(de, file.path(dirs$tables, "05_DESeq2_dHep_vs_BPC_all.csv"))
  write_table(de[!is.na(de$padj) & de$padj < .05, , drop = FALSE],
              file.path(dirs$tables, "05a_DESeq2_FDR_lt_0.05.csv"))
  qc$DESeq2_size_factor <- DESeq2::sizeFactors(dds)
  write_table(qc, file.path(dirs$tables, "06_sample_QC.csv"))
  normalized <- DESeq2::counts(dds, normalized = TRUE)
  write_table(data.frame(gene_symbol = rownames(normalized), normalized, check.names = FALSE),
              file.path(dirs$tables, "07_DESeq2_normalized_counts.csv"))
  vsd <- DESeq2::vst(dds, blind = TRUE)
  vst_mat <- SummarizedExperiment::assay(vsd)
  colnames(vst_mat) <- metadata$display_name
  write_table(data.frame(gene_symbol = rownames(vst_mat), vst_mat, check.names = FALSE),
              file.path(dirs$tables, "08_VST_expression.csv"))
  write_table(stats::cor(vst_mat), file.path(dirs$tables, "08a_VST_sample_correlations.csv"), rows = TRUE)
  ranks <- stats::setNames(de$stat, de$gene_symbol)
  ranks <- sort(ranks[is.finite(ranks) & !duplicated(names(ranks))], decreasing = TRUE)
  write_table(data.frame(gene_symbol = names(ranks), Wald_statistic = unname(ranks), rank = seq_along(ranks)),
              file.path(dirs$tables, "09_GSEA_ranked_gene_list.csv"))

  # --------------------- 2. 固定检验族的 GSEA ---------------------------------
  custom <- custom_gene_sets()
  custom_t2g <- do.call(rbind, lapply(names(custom), function(id)
    data.frame(gs_name = id, gene_symbol = custom[[id]], db = "Custom_prespecified")))
  write_table(custom_t2g, file.path(dirs$tables, "10_custom_gene_sets.csv"))
  msig <- readRDS(msig_file)
  if (!all(c("gs_name", "gene_symbol", "db") %in% names(msig))) stop("Unexpected MSigDB cache schema.")
  msig <- unique(as.data.frame(msig[msig[["db"]] %in% c("GO_BP", "Reactome", "Hallmark", "KEGG"),
                                   c("gs_name", "gene_symbol", "db")]))
  msig <- unique(rbind(msig, custom_t2g)) # 保持旧集合顺序，不按7条图筛选
  saveRDS(msig, file.path(dirs$objects, "TERM2GENE_exact_test_family.rds"))
  cat("\nRunning GSEA over ", length(unique(msig$gs_name)), " input gene sets...\n", sep = "")
  # set.seed在主入口调用；勿在中途额外抽样/改变随机状态以追求更小P值。
  gsea <- clusterProfiler::GSEA(
    geneList = ranks, TERM2GENE = msig[, c("gs_name", "gene_symbol")],
    TERM2NAME = unique(data.frame(term = msig$gs_name, name = msig$gs_name)),
    exponent = 1, minGSSize = 5, maxGSSize = 500, eps = 0,
    pvalueCutoff = 1, pAdjustMethod = "BH", verbose = FALSE, seed = TRUE, by = "fgsea")
  all_results <- as.data.frame(gsea)
  all_results$collection <- msig$db[match(all_results$ID, msig$gs_name)]
  all_results <- all_results[order(all_results$p.adjust, -abs(all_results$NES)), ]
  write_table(all_results, file.path(dirs$tables, "11_GSEA_all_results_unfiltered.csv"))
  list(metadata = metadata, dds = dds, DESeq2 = de, vst = vst_mat, GSEA = gsea,
       all_results = all_results, input_hashes = hashes, filtering = filtering, sample_QC = qc,
       package_versions = sapply(c("DESeq2", "edgeR", "clusterProfiler", "fgsea", "DOSE", "GseaVis"),
                                  function(p) as.character(utils::packageVersion(p))))
}

# ------------------------ 3. 展示审计和 leading edge ---------------------------
make_audits <- function(obj, dirs) {
  specs <- panel_registry()
  cols <- c("ID", "NES", "pvalue", "p.adjust", "qvalue", "setSize", "core_enrichment")
  audit <- merge(specs, obj$all_results[, cols], by = "ID", all.x = TRUE, sort = FALSE)
  audit <- audit[match(specs$ID, audit$ID), ]
  audit$supports_positive_enrichment <- !is.na(audit$NES) & audit$NES > 0 &
    !is.na(audit$p.adjust) & audit$p.adjust < .05
  audit$selection_history <- ifelse(audit$panel == "I", "Previously selected exploratory carbohydrate pathway",
                                     "Fixed pathway from the previous functional figure")
  audit$status <- ifelse(is.na(audit$NES), "Not tested after overlap/size filtering",
                         ifelse(audit$supports_positive_enrichment, "Positive NES and BH-FDR < 0.05",
                                "Does not meet the positive-NES/FDR display criterion"))
  write_table(audit, file.path(dirs$tables, "12_seven_pathway_complete_audit.csv"))
  candidate_ids <- c("CUSTOM_HEPATIC_GLYCOGEN_STORAGE", "GOBP_CARBOHYDRATE_METABOLIC_PROCESS",
                     "GOBP_MONOSACCHARIDE_METABOLIC_PROCESS", "GOBP_GLUCOSE_METABOLIC_PROCESS",
                     "REACTOME_METABOLISM_OF_CARBOHYDRATES_AND_CARBOHYDRATE_DERIVATIVES",
                     "REACTOME_GLUCOSE_METABOLISM", "HALLMARK_GLYCOLYSIS", "REACTOME_GLUCONEOGENESIS")
  candidate <- merge(data.frame(ID = candidate_ids), obj$all_results[, cols],
                     by = "ID", all.x = TRUE, sort = FALSE)
  candidate <- candidate[match(candidate_ids, candidate$ID), ]
  candidate$shown_in_previous_figure <- candidate$ID == "GOBP_CARBOHYDRATE_METABOLIC_PROCESS"
  write_table(candidate, file.path(dirs$tables, "13_carbohydrate_and_glycogen_full_audit.csv"))
  audit
}

prepare_panel <- function(obj, spec, dirs) {
  rr <- obj$GSEA@result[obj$GSEA@result$ID == spec$ID, , drop = FALSE]
  if (nrow(rr) != 1) stop("Missing or duplicated GSEA result: ", spec$ID)
  core <- unique(strsplit(rr$core_enrichment, "/", fixed = TRUE)[[1]])
  core <- intersect(core, rownames(obj$vst))
  core <- core[order(obj$DESeq2$stat[match(core, obj$DESeq2$gene_symbol)], decreasing = TRUE, na.last = TRUE)]
  display <- head(core, spec$max_heatmap_genes)
  if (!length(display)) stop("No leading-edge expression for ", spec$ID)
  hm <- obj$vst[display, obj$metadata$display_name, drop = FALSE]
  z <- t(scale(t(hm)))
  if (any(!is.finite(z))) stop("Constant/invalid leading-edge VST rows: ", spec$ID)
  prefix <- paste0(spec$panel, "_", spec$stem)
  manifest <- data.frame(panel = spec$panel, pathway_ID = spec$ID, gene_symbol = core,
                          Wald_statistic = obj$DESeq2$stat[match(core, obj$DESeq2$gene_symbol)],
                          displayed = core %in% display)
  write_table(manifest, file.path(dirs$tables, paste0(prefix, "_all_leading_edge.csv")))
  write_table(data.frame(gene_symbol = display, hm, check.names = FALSE),
              file.path(dirs$tables, paste0(prefix, "_heatmap_VST.csv")))
  write_table(data.frame(gene_symbol = display, z, check.names = FALSE),
              file.path(dirs$tables, paste0(prefix, "_heatmap_rowZ.csv")))
  list(spec = spec, stats = rr, genes = display, vst = hm, z = z, manifest = manifest)
}

gseavis_plot <- function(obj, panel, cfg, include_heatmap = TRUE) {
  g <- obj$GSEA
  ix <- match(panel$spec$ID, g@result$ID)
  g@result$Description[ix] <- panel$spec$title # 仅改显示名称
  exp_data <- data.frame(gene_name = panel$genes, panel$vst, check.names = FALSE)
  names(exp_data)[-1] <- obj$metadata$internal_label
  GseaVis::gseaNb(
    object = g, geneSetID = panel$spec$ID, subPlot = 2,
    lineSize = 1, base_size = cfg$font_pt, rmSegment = TRUE,
    curveCol = panel$spec$color, htCol = c("#668BB3", "#C95F5F"),
    rankCol = c("#668BB3", "white", "#C95F5F"),
    newGsea = TRUE, addPoint = TRUE,
    newCurveCol = c(panel$spec$color, "grey82", panel$spec$color),
    newHtCol = c("#668BB3", "white", "#C95F5F"),
    addPval = include_heatmap, nesDigit = 2, pDigit = 3,
    pCol = "grey15", pvalX = .96, pvalY = .90, pvalSize = cfg$font_pt / ggplot2::.pt, pHjust = 1,
    add.geneExpHt = include_heatmap, exp = exp_data, scale.exp = TRUE,
    sample.order = obj$metadata$internal_label, exp.col = c("#668BB3", "white", "#C95F5F"),
    ht.legend = TRUE, ght.relHight = .43, ght.geneText.size = cfg$font_pt,
    ght.sampleText.size = cfg$font_pt, legend.position = if (include_heatmap) "right" else "none",
    rmPrefix = TRUE, rm.newGsea.ticks = TRUE)
}

# gseaNb返回的组合图有独立文本主题。转为grob后统一文字为真正的Arial 8pt。
fix_grob_text <- function(g, cfg, metadata) {
  if (inherits(g, "text")) {
    if (is.null(g$gp)) g$gp <- grid::gpar()
    g$gp$fontfamily <- cfg$font; g$gp$fontsize <- cfg$font_pt
    if (is.character(g$label)) {
      for (i in seq_len(nrow(metadata)))
        g$label[g$label == metadata$internal_label[i]] <- metadata$display_name[i]
    }
  }
  if (length(g$grobs)) g$grobs <- lapply(g$grobs, fix_grob_text, cfg = cfg, metadata = metadata)
  if (length(g$children)) {
    children <- lapply(g$children, fix_grob_text, cfg = cfg, metadata = metadata)
    g$children <- do.call(grid::gList, children)
  }
  g
}

save_devices <- function(draw, stem, width_mm, height_mm, cfg) {
  render <- function(device) {
    device()
    on.exit(grDevices::dev.off(), add = TRUE)
    draw()
  }
  render(function() grDevices::cairo_pdf(paste0(stem, ".pdf"), width = width_mm / 25.4,
                                         height = height_mm / 25.4, family = cfg$font))
  if (cfg$export_svg) render(function() grDevices::svg(paste0(stem, ".svg"),
    width = width_mm / 25.4, height = height_mm / 25.4, family = cfg$font))
  if (cfg$export_png) render(function() grDevices::png(paste0(stem, ".png"), width = width_mm,
    height = height_mm, units = "mm", res = cfg$dpi, type = "cairo", bg = "white"))
}

# ------------------------ 4. 最近PPT版式的R矢量绘图 ----------------------------
# GseaVis先实际调用gseaNb；下面仅提取其完整running-score与命中位置作版式调整。
# 不重算/修改ES、NES、P、FDR。此grid布局保留全部原热图基因，不用3基因简略版。
draw_compact_panel <- function(panel, curve, hits, cfg) {
  W <- 68 * 96 / 25.4; H <- 62 * 96 / 25.4
  X <- 17; Y <- 44; PW <- 168; CH <- 55; HY <- 113; HH <- 59
  grid::grid.newpage()
  rect <- function(x, y, w, h, fill = NA, col = NA, lwd = .45) grid::grid.rect(
    x = (x + w/2)/W, y = 1 - (y + h/2)/H, width = w/W, height = h/H,
    gp = grid::gpar(fill = fill, col = col, lwd = lwd))
  txt <- function(label, x, y, just = "left", rot = 0) grid::grid.text(
    label, x = x/W, y = 1 - y/H, just = just, rot = rot,
    gp = grid::gpar(fontfamily = cfg$font, fontsize = cfg$font_pt, col = "#111111"))
  lines <- function(x, y, col, lwd = .6, lty = 1) grid::grid.lines(
    x = x/W, y = 1 - y/H, gp = grid::gpar(col = col, lwd = lwd, lty = lty))
  mix <- function(a, b, t) {
    rgb <- grDevices::col2rgb(a) * (1-t) + grDevices::col2rgb(b) * t
    grDevices::rgb(rgb[1], rgb[2], rgb[3], maxColorValue = 255)
  }
  heat_color <- function(z) mix("#FFFFFF", if (z < 0) "#668BB3" else "#C95F5F", min(abs(z)/2, 1))
  p_text <- function(x) if (x < .001) "< 0.001" else sprintf("= %.3f", x)
  title <- switch(panel$spec$panel,
    G = c("Hepatic uptake and", "canalicular transport"),
    N = c("Drug absorption, distribution,", "metabolism and excretion"), panel$spec$title)
  for (i in seq_along(title)) txt(title[i], W/2, 8.4 + (i-1)*11.2, "centre")
  txt(sprintf("NES = %.2f", panel$stats$NES), 17, 34.3)
  txt(paste("P", p_text(panel$stats$pvalue)), 94, 34.3)
  txt(paste("FDR", p_text(panel$stats$p.adjust)), 164, 34.3)
  rng <- range(c(0, curve$runningScore)); span <- diff(rng)
  lo <- rng[1] - span*.07; hi <- rng[2] + span*.12
  fx <- function(x) X + (x-1)/(nrow(curve)-1)*PW
  fy <- function(y) Y + CH*(1-(y-lo)/(hi-lo))
  for (k in 1:3) lines(c(X,X+PW), rep(Y+CH*k/4,2), "#ECECEC", .4)
  lines(c(X,X+PW), rep(fy(0),2), "#777777", .5, "dashed")
  grid::grid.segments(x0 = fx(hits$x)/W, x1 = fx(hits$x)/W,
    y0 = 1-fy(0)/H, y1 = 1-fy(hits$runningScore)/H,
    gp = grid::gpar(col = mix(panel$spec$color,"white",.38), lwd = .45))
  lines(fx(curve$x), fy(curve$runningScore), panel$spec$color, 1.05)
  rect(X,Y,PW,CH,col="#555555")
  txt("Running ES", 7, Y+CH/2, "centre", 90)
  for (b in 0:79) {
    j <- min(nrow(curve), floor((b+.5)/80*nrow(curve))+1L)
    v <- curve$geneList[j]
    lim <- if (v < 0) -min(curve$geneList) else max(curve$geneList)
    fill <- mix("white", if (v < 0) "#668BB3" else "#C95F5F", if (lim > 0) min(abs(v)/lim,1) else 0)
    rect(X+b*PW/80,Y+CH+2,PW/80+.03,6,fill)
  }
  rect(X,Y+CH+2,PW,6,col="#666666")
  cw <- PW/length(panel$genes)
  for (row in 1:6) {
    si <- 7-row
    for (g in seq_along(panel$genes)) rect(X+(g-1)*cw,HY+(row-1)*HH/6,cw+.02,HH/6+.02,
                                          heat_color(panel$z[g,si]))
    txt(colnames(panel$z)[si], X+PW+3, HY+(row-.5)*HH/6)
  }
  rect(X,HY,PW,HH,col="#666666")
  for (g in seq_along(panel$genes)) txt(panel$genes[g],X+(g-.5)*cw,HY+HH+3,"right",90)
  txt("Z-score",222,180,"centre")
  for (b in 0:39) rect(203+36*b/40,187,36/40+.03,4,heat_color(-2+4*(b+.5)/40))
  for (k in 0:2) txt(c("-2","0","2")[k+1],203+18*k,198,"centre")
}

plot_all_panels <- function(obj, audit, cfg, dirs) {
  selected <- if (cfg$plot_supported_only) audit[audit$supports_positive_enrichment, , drop = FALSE] else
    audit[!is.na(audit$NES), , drop = FALSE]
  write_table(selected, file.path(dirs$tables, "14_visualized_pathway_manifest.csv"))
  if (!nrow(selected)) { warning("No requested pathway meets the display criterion; full results retained."); return(invisible(NULL)) }
  plot_list <- list()
  for (i in seq_len(nrow(selected))) {
    spec <- selected[i, , drop = FALSE]
    cat("Plotting panel ", spec$panel, ": ", spec$title, "\n", sep = "")
    p <- prepare_panel(obj, spec, dirs)
    prefix <- paste0(spec$panel, "_", spec$stem)
    # 实际使用GseaVis绘图函数生成两种版式的基础对象。
    base <- gseavis_plot(obj, p, cfg, include_heatmap = FALSE)
    curve <- base[[1]]$data
    if (!all(c("x", "runningScore", "geneList") %in% names(curve)))
      stop("GseaVis object layout changed. Use the documented package version.")
    # 用完整通路命中位置索引同一GseaVis曲线，避免依赖固定的图层编号。
    hit_idx <- which(names(obj$GSEA@geneList) %in% obj$GSEA@geneSets[[spec$ID]])
    hits <- curve[hit_idx, , drop = FALSE]
    stopifnot(nrow(curve) == length(obj$GSEA@geneList), length(hit_idx) == p$stats$setSize,
              isTRUE(all.equal(as.numeric(curve$geneList), as.numeric(obj$GSEA@geneList))))
    write_table(curve[, c("x","runningScore","geneList")],
                file.path(dirs$tables,paste0(prefix,"_GseaVis_curve.csv")))
    if (cfg$export_compact) save_devices(function() draw_compact_panel(p,curve,hits,cfg),
      file.path(dirs$compact,prefix),68,62,cfg)
    if (cfg$export_reference) {
      ref <- gseavis_plot(obj,p,cfg,include_heatmap = TRUE)
      grob <- fix_grob_text(cowplot::as_grob(ref),cfg,obj$metadata)
      save_devices(function() {grid::grid.newpage();grid::grid.draw(grob)},
                   file.path(dirs$reference,prefix),190,155,cfg)
      plot_list[[prefix]] <- list(GseaVis_object = ref, final_Arial8_grob = grob)
    }
  }
  saveRDS(plot_list,file.path(dirs$objects,"GseaVis_reference_plot_objects.rds"))
  invisible(NULL)
}

# ------------------------ 5. 主入口 ------------------------------------------
main <- function(cfg = CONFIG) {
  options(stringsAsFactors = FALSE)
  cfg$project_root <- normalizePath(cfg$project_root,winslash="/",mustWork=TRUE)
  if (!cfg$mode %in% c("from_raw","replot")) stop("mode must be from_raw or replot.")
  startup_warnings <- character()
  withCallingHandlers(load_dependencies(cfg), warning = function(w) {
    startup_warnings <<- c(startup_warnings, conditionMessage(w))
  })
  set.seed(cfg$seed)
  if (!nzchar(cfg$output_dir)) cfg$output_dir <- file.path(cfg$project_root,"F4_GSEA_R_script","results",
    paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",cfg$mode))
  if (dir.exists(cfg$output_dir) && length(list.files(cfg$output_dir,all.files=TRUE,no..=TRUE)))
    stop("Output directory is not empty. Choose a new output_dir to avoid overwriting.")
  dirs <- list(root=cfg$output_dir,tables=file.path(cfg$output_dir,"tables"),
    objects=file.path(cfg$output_dir,"objects"),reference=file.path(cfg$output_dir,"figures","GseaVis_reference"),
    compact=file.path(cfg$output_dir,"figures","F4_68x62mm"))
  for (d in dirs) dir.create(d,recursive=TRUE,showWarnings=FALSE)
  if (length(startup_warnings)) writeLines(startup_warnings,file.path(dirs$root,"warnings.log"))
  sink(file.path(dirs$root,"run.log"),split=TRUE)
  on.exit(sink(),add=TRUE)
  on.exit(writeLines(capture.output(sessionInfo()),file.path(dirs$root,"sessionInfo.txt")),add=TRUE)
  capture_step <- function(expr) withCallingHandlers(expr, warning = function(w) {
    cat(conditionMessage(w), "\n", file=file.path(dirs$root,"warnings.log"), append=TRUE)
  })
  metadata <- sample_table()
  write_table(metadata,file.path(dirs$tables,"00_sample_metadata.csv"))
  dput(cfg,file=file.path(dirs$root,"run_configuration.R"))
  if (cfg$mode == "from_raw") {
    obj <- capture_step(analyse_from_counts(cfg,dirs,metadata))
    saveRDS(obj,file.path(dirs$objects,"F4_complete_analysis_objects.rds"))
    saveRDS(obj$GSEA,file.path(dirs$objects,"F4_clusterProfiler_GSEA.rds"))
  } else {
    if (!nzchar(cfg$cache_file) || !file.exists(cfg$cache_file)) stop("Set cache_file to this script's complete analysis RDS.")
    obj <- readRDS(cfg$cache_file)
    if (!identical(obj$metadata$sample,metadata$sample) ||
        !identical(obj$metadata$display_name,metadata$display_name)) stop("Cache sample mapping mismatch.")
    write_table(obj$all_results,file.path(dirs$tables,"11_GSEA_all_results_unfiltered.csv"))
    cat("Replot only: unchanged stored statistics from ",cfg$cache_file,"\n",sep="")
  }
  audit <- make_audits(obj,dirs)
  cat("\n=== Fixed seven-pathway audit ===\n")
  print(audit[,c("panel","ID","NES","pvalue","p.adjust","setSize","status")],row.names=FALSE)
  capture_step(plot_all_panels(obj,audit,cfg,dirs))
  note <- c(
    "Comparison: three ALI differentiation samples versus three BPC expansion samples.",
    "Model: DESeq2 ~group, unpaired. Display IDs do not establish donor pairing.",
    "The three differentiation samples have different culture conditions; group comparison is descriptive.",
    "Source-column check is not a sequencing-batch check. No batch metadata were supplied or corrected.",
    "Full ranked Wald statistics; GO_BP, Reactome, Hallmark, KEGG plus all three original custom sets.",
    "BH-FDR is calculated over the original full testing family, not just the displayed seven pathways.",
    "Fixed previous-figure shortlist; carbohydrate pathway selection was exploratory, not preregistered.",
    "Heatmaps show strongest leading-edge genes only. NES uses all matched genes in each unmodified set.",
    "VST blind=TRUE; per-gene sample-standard-deviation Z-score across the same six samples.",
    "Compact figure uses symmetric color limits [-2,2], saturating colors only; saved Z values are unmodified.",
    "Reference figures call GseaVis::gseaNb with its expression heatmap; compact layout uses its curve data.",
    "The local MSigDB cache filename contains 2026.1 but has no embedded release provenance; see input MD5.",
    "These are transcriptomic associations, not direct functional assays or proof of medium-component causality.",
    paste0("Filtered genes: ",nrow(obj$vst),"; tested gene sets: ",nrow(obj$all_results),"."))
  writeLines(note,file.path(dirs$root,"METHODS_and_limitations.txt"))
  cat("\nFinished. Results: ",normalizePath(dirs$root,winslash="/"),"\n",sep="")
  invisible(obj)
}

# 可设 Sys.setenv(HEP_GSEA_AUTORUN="0") 后source本文件，仅加载函数用于调试。
if (Sys.getenv("HEP_GSEA_AUTORUN", "1") != "0") main()
