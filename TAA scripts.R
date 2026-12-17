Figure 3 - Consistency of key Flex findings in TAA-injured liver across platforms
##   Flex (fixed, this atlas; TAA i.p. 10 weeks; n = 3 vs 3)
##   Fresh scRNA-seq (GSE221481; TAA i.p. 12 weeks; n = 1 vs 1)
##   snRNA-seq (Carlessi et al. 2023; TAA in drinking water 3 weeks; n = 3 vs 3)
##
## Part A (preprocessing, run once): load the three datasets, cluster/annotate
##   GSE221481, build one table per cell (lineage, macrophage subset, HSC state,
##   focus-gene counts). Skip Part A if the saved objects already exist.
## Part B (figures): one section per panel. Each section has a "SETTINGS" block.
## =====================================================================


## =====================================================================
## SETUP: packages, paths, colours, gene sets, helper functions
## =====================================================================
options(error = NULL)
suppressPackageStartupMessages({
  library(SeuratObject); library(Matrix); library(data.table)
  library(ggplot2); library(patchwork)
})

## ---- paths ----
data_dir  <- "C:/Users/vanba/Desktop/Bao san/9. New review/Data healthy in vivo scfresh healthy"
save_dir  <- file.path(data_dir, "saved_objects")
out_dir   <- file.path(data_dir, "figures_final_v2")
panel_dir <- file.path(out_dir, "panels"); tab_dir <- file.path(out_dir, "tables")
stopifnot(dir.exists(data_dir))
for (d in c(save_dir, panel_dir, tab_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

## raw inputs (only needed for Part A)
flex_file     <- "C:/Users/vanba/Desktop/Bao san/6. Duc-san fixed RNA sequencing/Annotation/combined_TAA_fibrosis_annotated.rds"
flex_mac_file <- "C:/PATH/TO/Flex_macrophage_subset.rds"     # CHECK: object with column Cell.types
carl_file     <- "C:/Users/vanba/Downloads/All_cells.rds"
gse_dir       <- "C:/Users/vanba/Desktop/Bao san/9. New review/GSE221481_RAW_fresh TAA 12w"

RUN_PREPROCESSING <- FALSE   # TRUE: re-run Part A (overwrites files in saved_objects)
## ---- platforms, conditions, colours ----
PF_T     <- c("Flex", "scRNA-seq (fresh)", "snRNA-seq")
COND_COL <- c(Control = "grey60", TAA = "#B2182B")
CT_COLS  <- c("Hepatocytes" = "#E64B35", "Endothelial cells" = "#4DBBD5", "Stellate cells" = "#00A087",
              "Cholangiocytes" = "#F39B7F", "Mesothelial cells" = "#7E6148", "Macrophages" = "#3C5488",
              "Dendritic cells" = "#9467BD", "Neutrophils" = "#B09C85", "Basophils" = "#DBB54B",
              "B cells" = "#8491B4", "T/NK cells" = "#91D1C2", "Proliferating" = "#FF7F0E")
CT_TAA   <- names(CT_COLS)

## ---- GSE221481 samples -> group (check against the GEO sample pages) ----
FRESH_GRP <- c(GSM6873873_gan1134 = "Control", GSM6873874_gan1154 = "TAA",
               GSM6873875_gan1160 = "TAA_C7.5", GSM6873876_gan1162 = "TAA_C30")
## k-means cluster labels (from the top marker genes of each cluster)
FRESH_CLUSTER_LAB <- c(`1` = "B cells", `2` = "Endothelial cells", `3` = "Macrophages", `4` = "Neutrophils",
                       `5` = "B cells", `6` = "T/NK cells", `7` = "Dendritic cells", `8` = "Neutrophils", `9` = "Endothelial cells",
                       `10` = "Hepatocytes", `11` = "Neutrophils", `12` = "Dendritic cells", `13` = "Endothelial cells",
                       `14` = "Macrophages", `15` = "Endothelial cells", `16` = "Monocytes", `17` = "Macrophages",
                       `18` = "Low quality", `19` = "T/NK cells", `20` = "Neutrophils", `21` = "B cells", `22` = "Monocytes",
                       `23` = "Macrophages", `24` = "Endothelial cells", `25` = "Basophils", `26` = "T/NK cells",
                       `27` = "Proliferating", `28` = "Cholangiocytes", `29` = "Endothelial cells", `30` = "Low quality")

## ---- gene sets and thresholds ----
GENES_FOCUS <- c("Sema4d","Plxnb2","Mmp7","Lmcd1","Fhl2","Fhl3","Pdlim2","Pdlim7","Limk2","Lima1")
LIM         <- c("Lmcd1","Fhl2","Fhl3","Pdlim2","Pdlim7","Limk2","Lima1")
KC_SET      <- c("Clec4f","Vsig4","Cd5l","Adgre1")            # KC identity (KC1 + KC2)
MOMAC_SET   <- c("Itgam","Fcgr2b","Ccr2","Cx3cr1","Ly6c2")    # monocyte-derived macrophages
KC2_UP      <- c("Trem2","Gpnmb","Cd63","Cd9")                # KC2 score: up ...
KC1_MK      <- c("Folr2","Timd4","Cd163","Marco")             # ... minus KC1 markers
PROLIF_SET  <- c("Mki67","Top2a")                             # KC3 (proliferating)
HSC_ACT     <- c("Col1a1","Col1a2","Col3a1","Acta2","Timp1","Lox","Tagln")
MIN_CELLS   <- 20            # minimum cells per mouse x compartment for pseudobulk
HSC_ACT_Q   <- 0.90          # activated HSC: > P90 of control HSCs in the same dataset
## ---- fonts, theme, saving ----
panel_fonts <- function(base = 7, title = base + 1, axis_title = base, axis_text = base - 0.5,
                        legend_title = base, legend_text = base - 0.5, strip = base + 0.5,
                        stat = base, label = base - 1, point = 1)
  list(base = base, title = title, axis_title = axis_title, axis_text = axis_text,
       legend_title = legend_title, legend_text = legend_text, strip = strip,
       stat = stat, label = label, point = point)
pt <- function(x) x / ggplot2::.pt
wrap_lab <- function(x) gsub(" \\(", "\n(", x)
theme_pub <- function(fs) theme_classic(base_size = fs$base) +
  theme(plot.title   = element_text(size = fs$title, face = "bold", hjust = 0.5),
        axis.title   = element_text(size = fs$axis_title),
        axis.text    = element_text(size = fs$axis_text, colour = "black"),
        legend.title = element_text(size = fs$legend_title),
        legend.text  = element_text(size = fs$legend_text),
        legend.key.size = unit(0.3, "cm"),
        strip.text   = element_text(size = fs$strip, face = "bold"),
        strip.background = element_blank())
save_panel <- function(p, name, w_mm, h_mm) {
  ggsave(file.path(panel_dir, paste0(name, ".pdf")), p, width = w_mm, height = h_mm, units = "mm")
  ggsave(file.path(panel_dir, paste0(name, ".png")), p, width = w_mm, height = h_mm, units = "mm",
         dpi = 600, bg = "white")
  saveRDS(p, file.path(panel_dir, paste0(name, ".rds")))
  cat("Saved", name, "\n"); print(p)
}

## ---- label harmonisation ----
harm <- function(v) fcase(
  grepl("low quality", v, ignore.case = TRUE), "Low quality",
  grepl("prolif", v, ignore.case = TRUE), "Proliferating",
  grepl("baso|mast", v, ignore.case = TRUE), "Basophils",
  grepl("progenitor|HpSC", v, ignore.case = TRUE), "Hepatic progenitors",
  grepl("^Hep", v, ignore.case = TRUE), "Hepatocytes",
  grepl("endo|LSEC", v, ignore.case = TRUE), "Endothelial cells",
  grepl("stellate|HSC|mesench|fibro", v, ignore.case = TRUE), "Stellate cells",
  grepl("cholang|BEC", v, ignore.case = TRUE), "Cholangiocytes",
  grepl("mesoth|^Meso$", v, ignore.case = TRUE), "Mesothelial cells",
  grepl("macro|kupffer|^KC|myeloid|mono|Macs", v, ignore.case = TRUE), "Macrophages",
  grepl("DC|dendritic", v, ignore.case = TRUE), "Dendritic cells",
  grepl("neutro", v, ignore.case = TRUE), "Neutrophils",
  grepl("B cell", v, ignore.case = TRUE), "B cells",
  grepl("T_NK|T/NK|T cell|NK", v), "T/NK cells",
  default = "Unassigned")

## ---- counts, normalisation ----
get_counts <- function(o) { a <- o[["RNA"]]
if (length(Layers(a, search = "counts")) > 1) a <- JoinLayers(a)
LayerData(a, layer = "counts") }
lognorm <- function(cnt, lib = Matrix::colSums(cnt)) {
  x <- as(cnt, "CsparseMatrix"); x@x <- log1p(x@x / rep(lib, diff(x@p)) * 1e4); x }

## ---- pseudobulk and statistics ----
## per-mouse pseudobulk of one gene: log2(CPM + 1), % expressing; mice with >= MIN_CELLS cells
pb_gene <- function(d, g, min_cells = MIN_CELLS)
  d[, .(n_cells = .N, umi = sum(get(g)), lib = sum(lib), pct = 100 * mean(get(g) > 0)),
    by = .(platform, condition, mouse)][, log2cpm := log2(1e6 * umi / lib + 1)][n_cells >= min_cells]
## TAA vs control within each platform: Welch t-test if n >= 2 per group, otherwise descriptive
welch_taa <- function(pb) pb[, {
  c0 <- log2cpm[condition == "Control"]; c1 <- log2cpm[condition == "TAA"]
  list(n_ctrl = length(c0), n_taa = length(c1),
       log2FC = if (length(c0) && length(c1)) mean(c1) - mean(c0) else NA_real_,
       p = if (length(c0) >= 2 && length(c1) >= 2 && (var(c0) + var(c1)) > 0) t.test(c1, c0)$p.value else NA_real_)
}, by = platform]

## ---- plot builders ----
vln <- function(d, x, fills, lab, ylab, fs, facet = ~ platform) {
  ggplot(d, aes(.data[[x]], expr, fill = .data[[x]])) +
    geom_violin(scale = "width", trim = TRUE, colour = NA) +
    geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", linewidth = 0.25) +
    geom_text(data = lab, aes(.data[[x]], Inf, label = txt), inherit.aes = FALSE,
              vjust = 1.1, size = pt(fs$label), lineheight = 0.9) +
    scale_fill_manual(values = fills, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.35))) +
    facet_grid(facet, labeller = as_labeller(wrap_lab)) + labs(x = NULL, y = ylab) + theme_pub(fs)
}
pb_plot <- function(pb, st, ylab, fs, point_size = 1.5) {
  st <- copy(st)[!is.na(log2FC)]
  st[, txt := fifelse(is.na(p), sprintf("log2FC %.2f\n(descriptive)", log2FC),
                      sprintf("log2FC %.2f\np = %.2g", log2FC, p))]
  ggplot(droplevels(pb), aes(condition, log2cpm, colour = condition)) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.5, colour = "black", linewidth = 0.25) +
    geom_point(size = point_size, position = position_jitter(width = 0.08, height = 0, seed = 1)) +
    geom_text(data = st, aes(x = 1.5, y = Inf, label = txt), inherit.aes = FALSE,
              vjust = 1.15, size = pt(fs$label), lineheight = 0.9) +
    scale_colour_manual(values = COND_COL, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
    facet_wrap(~ platform, nrow = 1, scales = "free_y", labeller = as_labeller(wrap_lab)) +
    labs(x = NULL, y = ylab) + theme_pub(fs)
}
## #####################################################################
## PART A - PREPROCESSING (run once; set RUN_PREPROCESSING <- TRUE)
## #####################################################################
if (RUN_PREPROCESSING) {
  
  ## =====================================================================
  ## A1. Flex: control, TAA and regression groups + original macrophage subtypes
  ## =====================================================================
  flex_all <- readRDS(flex_file)
  DefaultAssay(flex_all) <- "RNA"
  if (any(grepl("^counts\\.", Layers(flex_all[["RNA"]])))) flex_all[["RNA"]] <- JoinLayers(flex_all[["RNA"]])
  flex <- CreateSeuratObject(counts = LayerData(flex_all, layer = "counts"),
                             meta.data = flex_all@meta.data, project = "Flex")
  flex$platform  <- "Flex"
  flex$mouse     <- as.character(flex$orig.ident)
  flex$condition <- c(CONT = "Control", TAA = "TAA", TAA_RE = "Regression")[as.character(flex$group_plot)]
  rm(flex_all); gc()
  
  ## original macrophage subtypes: KUPs = KC1, aKUPs = KC2, ProMACs = KC3, MoMACs = Momacs
  md_mac  <- readRDS(flex_mac_file)@meta.data
  key_mac <- paste0(md_mac$orig.ident, "_", sub("_\\d+$", "", rownames(md_mac)))
  key_all <- paste0(flex$orig.ident, "_", sub("_\\d+$", "", colnames(flex)))
  flex$mac_author <- unname(setNames(as.character(md_mac$Cell.types), key_mac)[key_all])
  print(table(flex$mouse, !is.na(flex$mac_author)))            # every mouse should have matches
  print(table(flex$condition, flex$mouse))
  saveRDS(flex, file.path(save_dir, "10_Flex_CONT_TAA_REG.rds"))
  
  ## =====================================================================
  ## A2. Carlessi et al. 2023 snRNA-seq (Seurat v3 object, read from its slots without Seurat)
  ## =====================================================================
  carl   <- readRDS(carl_file)
  slot0  <- function(x, nm) tryCatch(methods::slot(x, nm), error = function(e) attr(x, nm))
  assays <- slot0(carl, "assays")
  cnt    <- slot0(assays[[if ("RNA" %in% names(assays)) "RNA" else names(assays)[1]]], "counts")
  md     <- slot0(carl, "meta.data")[colnames(cnt), , drop = FALSE]
  for (cl in colnames(md)) if (!is.numeric(md[[cl]]) && uniqueN(md[[cl]]) <= 40) {
    cat("\n--", cl, "--\n"); print(table(md[[cl]], useNA = "ifany")) }
  CARL_SAMPLE_COL <- "orig.ident"   # CHECK: column with C1-C3 / CDE1-3 / TAA1-3
  CARL_CT_COL     <- "cell_type"    # CHECK: author cell-type column
  carl5 <- CreateSeuratObject(counts = cnt, meta.data = md, project = "Carlessi_TAA_oral")
  carl5$platform  <- "snRNA-seq"
  carl5$mouse     <- as.character(carl5@meta.data[[CARL_SAMPLE_COL]])
  carl5$cell_type <- as.character(carl5@meta.data[[CARL_CT_COL]])
  carl5$condition <- fcase(grepl("^C\\d", carl5$mouse), "Control", grepl("^TAA", carl5$mouse), "TAA",
                           grepl("^CDE", carl5$mouse), "CDE", default = NA_character_)
  print(table(carl5$condition, carl5$mouse, useNA = "ifany"))
  saveRDS(carl5, file.path(save_dir, "20_Carlessi_snRNA_TAA_oral.rds"))
  rm(carl, cnt, md); gc()
  
  ## =====================================================================
  ## A3. GSE221481 fresh NPC scRNA-seq (4 samples; >= 200 genes per cell)
  ## =====================================================================
  read_gse_sample <- function(id) {
    f   <- list.files(gse_dir, recursive = TRUE, full.names = TRUE)
    mtx <- grep("\\.mtx(\\.gz)?$", f[grepl(id, f)], value = TRUE)[1]
    if (is.na(mtx)) stop("No matrix for ", id, " in ", gse_dir)
    d  <- dirname(mtx); pre <- sub("matrix\\.mtx(\\.gz)?$", "", basename(mtx))
    fd <- list.files(d, full.names = TRUE)
    fd <- if (nzchar(pre)) fd[startsWith(basename(fd), pre)] else fd
    bc   <- fread(grep("barcodes", fd, value = TRUE)[1], header = FALSE)[[1]]
    feat <- fread(grep("genes|features", fd, value = TRUE)[1], header = FALSE)
    m <- as(readMM(mtx), "CsparseMatrix")
    stopifnot(nrow(m) == nrow(feat), ncol(m) == length(bc))
    rownames(m) <- make.unique(as.character(if (ncol(feat) >= 2) feat[[2]] else feat[[1]]))
    colnames(m) <- paste0(id, "_", bc)
    m
  }
  objs <- lapply(names(FRESH_GRP), function(id) {
    o <- CreateSeuratObject(counts = read_gse_sample(id), project = id, min.features = 200)
    o$sample <- id; cat(id, ":", ncol(o), "cells\n"); o })
  fresh <- merge(objs[[1]], y = objs[-1]); rm(objs); gc()
  fresh[["RNA"]] <- JoinLayers(fresh[["RNA"]])
  fresh$platform  <- "scRNA-seq (fresh)"
  fresh$mouse     <- fresh$sample
  fresh$condition <- unname(FRESH_GRP[fresh$sample])
  cnt <- LayerData(fresh, layer = "counts")
  fresh$percent.mt <- 100 * Matrix::colSums(cnt[grepl("^mt-", rownames(cnt)), , drop = FALSE]) / Matrix::colSums(cnt)
  print(table(fresh$sample, fresh$condition))
  saveRDS(fresh, file.path(save_dir, "30_GSE221481_fresh_TAA12w_raw.rds"))
  
  ## =====================================================================
  ## A4. GSE221481 clustering (HVG -> PCA -> k-means) and cluster labels
  ## =====================================================================
  km_file <- file.path(save_dir, "32_GSE221481_kmeans_clusters.rds")
  sub_cells <- colnames(fresh)[fresh$condition %in% c("Control", "TAA")]
  if (file.exists(km_file)) {
    km_md <- readRDS(km_file)$md                                # re-use saved clusters
  } else {
    x <- lognorm(LayerData(fresh, layer = "counts")[, sub_cells])
    g_ok <- !grepl("^mt-|^Rp[sl]", rownames(x))
    mu <- Matrix::rowMeans(x[g_ok, ]); vv <- Matrix::rowMeans(x[g_ok, ]^2) - mu^2
    ok <- mu > 0.01
    fit <- loess(log(vv[ok]) ~ log(mu[ok]), span = 0.3)
    hv  <- names(sort(log(vv[ok]) - fitted(fit), decreasing = TRUE))[1:2000]
    X  <- scale(t(as.matrix(x[hv, ]))); X[X > 10] <- 10
    pc <- prcomp(X, rank. = 30, center = FALSE)$x; rm(X); gc()
    set.seed(1)
    km <- kmeans(pc, centers = 30, nstart = 10, iter.max = 100)
    km_md <- data.table(cell = sub_cells, cl = factor(km$cluster))
    M <- sparse.model.matrix(~ cl - 1, km_md)
    cl_mean <- as.matrix(x %*% M) / rep(Matrix::colSums(M), each = nrow(x))
    top <- sapply(seq_len(ncol(cl_mean)), function(k) {
      dd <- cl_mean[, k] - rowMeans(cl_mean[, -k, drop = FALSE])
      paste(names(sort(dd, decreasing = TRUE))[1:8], collapse = ", ") })
    summ <- km_md[, .N, by = cl][order(as.integer(cl))][, top_genes := top[as.integer(cl)]]
    print(as.data.frame(summ))
    saveRDS(list(md = km_md, pc = pc, summ = summ), km_file)
    stop("New clustering: check top genes, update FRESH_CLUSTER_LAB, then re-run A4.")
  }
  cl <- setNames(as.character(km_md$cl), km_md$cell)[colnames(fresh)]
  fresh$kmeans_cl  <- unname(cl)
  fresh$ct_cluster <- unname(FRESH_CLUSTER_LAB[cl])
  print(table(fresh$ct_cluster, fresh$condition, useNA = "ifany"))
  saveRDS(fresh, file.path(save_dir, "30_GSE221481_fresh_TAA12w_annot.rds"))
  
  ## =====================================================================
  ## A5. One table per cell (Control + TAA): lineage, macrophage subset, HSC state, focus genes
  ## =====================================================================
  ## KC2 threshold calibrated on the original Flex labels (fraction of KC2 among control KCs)
  tb <- table(flex$mac_author[flex$condition == "Control"])
  kc2_q <- as.numeric(1 - tb["aKUPs"] / (tb["aKUPs"] + tb["KUPs"]))
  cat("KC2 threshold percentile:", round(kc2_q, 3), "\n")
  
  prep <- function(obj, platform, label_col) {
    md    <- obj@meta.data
    cells <- rownames(md)[md$condition %in% c("Control", "TAA") & !is.na(md[[label_col]])]
    cnt   <- get_counts(obj)[, cells, drop = FALSE]
    lib   <- Matrix::colSums(cnt)
    need  <- intersect(unique(c(GENES_FOCUS, KC_SET, MOMAC_SET, KC2_UP, KC1_MK, PROLIF_SET, HSC_ACT)), rownames(cnt))
    y <- cnt[need, , drop = FALSE]; x <- lognorm(y, lib)
    sc <- function(g) { g <- intersect(g, rownames(x))
    if (!length(g)) return(rep(NA_real_, ncol(x))); Matrix::colMeans(x[g, , drop = FALSE]) }
    dt <- data.table(cell = cells, platform = platform,
                     mouse = as.character(md[cells, "mouse"]), condition = as.character(md[cells, "condition"]),
                     label = as.character(md[cells, label_col]), lib = as.numeric(lib))
    dt[, lineage := harm(label)]
    if ("mac_author" %in% colnames(md)) dt[, mac_author := as.character(md[cells, "mac_author"])]
    
    ## macrophage subsets (definitions of the original Flex study)
    dt[, `:=`(mac_sub = NA_character_, kc2_score = NA_real_)]
    mi <- which(dt$lineage == "Macrophages")
    if (length(mi)) {
      s_kc <- sc(KC_SET)[mi]; s_mo <- sc(MOMAC_SET)[mi]
      s_k2 <- sc(KC2_UP)[mi] - sc(KC1_MK)[mi]
      sub  <- ifelse(s_mo > s_kc, "Momac", "KC")
      kc   <- which(sub == "KC")
      ref  <- s_k2[kc][dt$condition[mi[kc]] == "Control"]
      sub[kc] <- ifelse(s_k2[kc] > quantile(ref, kc2_q, na.rm = TRUE), "KC2", "KC1")
      pr <- Matrix::colSums(y[intersect(PROLIF_SET, rownames(y)), mi, drop = FALSE] > 0) >= 1 & sc(PROLIF_SET)[mi] > 0.5
      sub[pr] <- "KC3"
      set(dt, i = mi, j = "mac_sub", value = sub); set(dt, i = mi, j = "kc2_score", value = s_k2)
    }
    ## activated HSCs: activation score > P90 of control HSCs in the same dataset
    dt[, `:=`(hsc_state = NA_character_, act_score = NA_real_)]
    hi <- which(dt$lineage == "Stellate cells")
    if (length(hi)) {
      a <- sc(HSC_ACT)[hi]; ac <- a[dt$condition[hi] == "Control"]
      set(dt, i = hi, j = "act_score", value = a)
      if (length(ac) >= 20)
        set(dt, i = hi, j = "hsc_state", value = ifelse(a > quantile(ac, HSC_ACT_Q), "Activated", "Non-activated"))
    }
    gf <- intersect(GENES_FOCUS, rownames(y))
    dt <- cbind(dt, as.data.table(as.matrix(t(y[gf, , drop = FALSE]))))
    for (g in setdiff(GENES_FOCUS, gf)) dt[, (g) := NA_real_]
    dt
  }
  d1 <- prep(flex,  "Flex",              "cell_type");  rm(flex);  gc()
  d2 <- prep(carl5, "snRNA-seq",         "cell_type");  rm(carl5); gc()
  d3 <- prep(fresh, "scRNA-seq (fresh)", "ct_cluster"); rm(fresh); gc()
  all_cells <- rbindlist(list(d1, d2, d3), fill = TRUE)
  
  mdc <- all_cells[, .(platform, mouse, condition, label, ct = lineage)]           # composition metadata
  print(mdc[, .N, by = .(platform, label, ct)][order(platform, ct)], nrows = 300)  # check mapping
  saveRDS(mdc, file.path(save_dir, "52_composition_metadata_3platforms.rds"))
  
  cd <- all_cells[!lineage %in% c("Low quality", "Unassigned")]
  cd[, comp := fcase(lineage == "Stellate cells" & hsc_state == "Activated", "Activated HSC",
                     lineage == "Stellate cells", "Non-activated HSC",
                     lineage == "Cholangiocytes", "Cholangiocytes",
                     lineage == "Macrophages", mac_sub, default = NA_character_)]
  tb <- table(author = cd[platform == "Flex" & lineage == "Macrophages", mac_author],
              rule   = cd[platform == "Flex" & lineage == "Macrophages", mac_sub], useNA = "ifany")
  print(round(100 * prop.table(tb, 1), 1))                                         # rule vs original labels
  saveRDS(cd, file.path(save_dir, "53_consistency_cell_table.rds"))
}
## PART B - FIGURE 3 PANELS
## #####################################################################

## ---- load data ----
cd  <- readRDS(file.path(save_dir, "53_consistency_cell_table.rds"))
cd[, `:=`(platform = factor(platform, levels = PF_T), condition = factor(condition, levels = c("Control", "TAA")))]
mdc <- readRDS(file.path(save_dir, "52_composition_metadata_3platforms.rds"))
print(dcast(cd[!is.na(comp), .N, by = .(platform, condition, mouse, comp)],
            platform + condition + mouse ~ comp, value.var = "N", fill = 0))

## =====================================================================
## Figure 3A - Cell-type composition, control vs TAA (mean of mice; low-quality/unassigned removed)
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 12, axis_text = 12, strip = 12, legend_text = 12, label = 12)
W <- 95; H <- 60
SHOW_N  <- TRUE              # "n=3" above the bars
BORDER  <- "white"
## ==================

d3A <- copy(mdc)[condition %in% c("Control", "TAA") & ct %in% CT_TAA]
fwrite(mdc[condition %in% c("Control", "TAA"), .(total = .N, removed = sum(!ct %in% CT_TAA)),
           by = .(platform, condition)], file.path(tab_dir, "Fig3A_removed_cells.csv"))
pm <- d3A[, .N, by = .(platform, condition, mouse, ct)][, pct := 100 * N / sum(N), by = .(platform, condition, mouse)]
nm <- pm[, .(n_mice = uniqueN(mouse)), by = .(platform, condition)]
comp3 <- pm[, .(pct = sum(pct)), by = .(platform, condition, ct)][nm, on = .(platform, condition)][, pct := pct / n_mice]
for (x in list(comp3, nm)) x[, `:=`(platform = factor(platform, levels = PF_T),
                                    condition = factor(condition, levels = c("Control", "TAA")))]
comp3[, ct := factor(ct, levels = rev(CT_TAA))]
fwrite(comp3, file.path(tab_dir, "Fig3A_composition_mean.csv"))
print(dcast(comp3, ct ~ platform + condition, value.var = "pct", fill = 0), digits = 3)

p3A <- ggplot(comp3, aes(condition, pct, fill = ct)) +
  geom_col(width = 0.75, colour = BORDER, linewidth = 0.2) +
  scale_fill_manual(values = CT_COLS, breaks = CT_TAA, name = NULL) +
  scale_y_continuous(limits = c(0, 106), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  facet_wrap(~ platform, nrow = 1, labeller = as_labeller(wrap_lab)) +
  labs(x = NULL, y = "Cells (%, mean of mice)") + theme_pub(fs) +
  theme(panel.border = element_rect(fill = NA, colour = "grey50", linewidth = 0.3))
if (SHOW_N) p3A <- p3A + geom_text(data = nm, aes(condition, 101, label = paste0("n=", n_mice)),
                                   inherit.aes = FALSE, size = pt(fs$label), vjust = 0)
save_panel(p3A, "Fig3A", W, H)

## Figure 3B - Sema4d in KC1, KC2 and monocyte-derived macrophages (Control + TAA pooled)
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 12, axis_text = 12, strip = 12, label = 12)
W <- 85; H <- 60
SUB_LAB  <- c(KC1 = "KC1", KC2 = "KC2", Momac = "Momacs")        # x-axis names
SUB_COLS <- c(KC1 = "grey30", KC2 = "#7CAE00", Momac = "#C77CFF")
X_ANGLE  <- 45
## ==================

mac <- cd[lineage == "Macrophages" & mac_sub %in% names(SUB_LAB)]
mac[, `:=`(sub = factor(SUB_LAB[mac_sub], levels = SUB_LAB), expr = log1p(1e4 * Sema4d / lib))]
lab3B <- mac[, .(n = .N, pct = 100 * mean(Sema4d > 0)), by = .(platform, sub)][, txt := sprintf("%.0f%%\nn=%d", pct, n)]
fwrite(lab3B, file.path(tab_dir, "Fig3B_sema4d_pct.csv"))

## within-mouse enrichment over KC1 in TAA mice (one-sample t-test on per-mouse differences)
k1 <- pb_gene(mac[mac_sub == "KC1"], "Sema4d")[, .(platform, condition, mouse, kc1 = log2cpm)]
wm <- function(subs, nm) {
  m <- merge(pb_gene(mac[mac_sub %in% subs], "Sema4d"), k1, by = c("platform", "condition", "mouse"))[condition == "TAA"]
  m[, .(n_mice = .N, effect = mean(log2cpm - kc1),
        p = if (.N >= 3 && sd(log2cpm - kc1) > 0) t.test(log2cpm - kc1)$p.value else NA_real_), by = platform][, comparison := nm]
}
st3B <- rbind(wm("Momac", "Momacs vs KC1"), wm("KC2", "KC2 vs KC1"), wm(c("KC2", "Momac"), "KC2+Momacs vs KC1"))
fwrite(st3B, file.path(tab_dir, "Fig3B_sema4d_within_mouse.csv")); print(st3B)

p3B <- vln(mac, "sub", setNames(SUB_COLS, SUB_LAB), lab3B, expression(italic(Sema4d)~"(log-normalised)"), fs) +
  theme(axis.text.x = element_text(angle = X_ANGLE, hjust = 1))
save_panel(p3B, "Fig3B", W, H)
## =====================================================================
## Figure 3C - Plxnb2 in HSCs (Flex and snRNA-seq; fresh data contain no HSCs)
##   top: single cells; bottom: per-mouse pseudobulk, Welch t-test TAA vs control
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 12, axis_text = 12, strip = 12, title = 12, label = 12)
W <- 85; H <- 85
POINT_SIZE <- 1.5
TITLES  <- c("Plxnb2 in HSCs (single cells)", "Per-mouse pseudobulk (Welch t-test)")
HEIGHTS <- c(1, 1)
## ==================

hs <- droplevels(cd[lineage == "Stellate cells" & platform != "scRNA-seq (fresh)"])
hs[, expr := log1p(1e4 * Plxnb2 / lib)]
lab3C <- hs[, .(txt = sprintf("%.0f%%\nn=%d", 100 * mean(Plxnb2 > 0), .N)), by = .(platform, condition)]
pb3C <- pb_gene(hs, "Plxnb2"); st3C <- welch_taa(pb3C)
fwrite(pb3C, file.path(tab_dir, "Fig3C_plxnb2_pseudobulk.csv"))
fwrite(st3C, file.path(tab_dir, "Fig3C_plxnb2_stats.csv")); print(st3C)

p3C <- (vln(hs, "condition", COND_COL, lab3C, expression(italic(Plxnb2)~"(log-norm.)"), fs) + ggtitle(TITLES[1])) /
  (pb_plot(pb3C, st3C, expression(italic(Plxnb2)~"log2(CPM+1)"), fs, POINT_SIZE) + ggtitle(TITLES[2])) +
  plot_layout(heights = HEIGHTS)
save_panel(p3C, "Fig3C", W, H)

## =====================================================================
## Figure 3D - LIM-domain genes in HSCs (Flex and snRNA-seq)
##   left: dot plot by condition; right: per mouse;
##   bottom: log2FC heatmap (per-mouse pseudobulk, Welch t-test, BH within platform)
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 12, axis_text = 12, strip = 12, title = 12, legend_text = 12, label = 12)
W <- 180; H <- 105
DOT_RANGE_GROUP <- c(0.5, 6)
DOT_RANGE_MOUSE <- c(0.3, 4)
TITLES  <- c("LIM-domain genes in HSCs", "Per mouse", "TAA vs control (pseudobulk per mouse)")
WIDTHS  <- c(1, 1.1)         # left / right dot plots
HEIGHTS <- c(1.5, 0.45)      # dot plots / heatmap
## ==================

long <- melt(hs[, c("platform", "condition", "mouse", "lib", LIM), with = FALSE],
             id.vars = c("platform", "condition", "mouse", "lib"), measure.vars = LIM,
             variable.name = "gene", value.name = "umi")
long[, `:=`(expr = log1p(1e4 * umi / lib), gene = factor(gene, levels = LIM))]
dot_col <- scale_colour_gradient(low = "grey90", high = "#B2182B", limits = c(0, 1), name = "Mean expr.\n(scaled to max)")
box <- theme(panel.border = element_rect(fill = NA, colour = "grey60", linewidth = 0.3),
             axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"))

dA <- long[, .(pct = 100 * mean(umi > 0), avg = mean(expr)), by = .(platform, condition, gene)]
dA[, scaled := avg / max(avg), by = .(platform, gene)]
pD1 <- ggplot(dA, aes(gene, condition)) + geom_point(aes(size = pct, colour = scaled)) +
  scale_size_continuous(range = DOT_RANGE_GROUP, name = "% expressing") + dot_col +
  facet_wrap(~ platform, ncol = 1) + labs(x = NULL, y = NULL, title = TITLES[1]) + theme_pub(fs) + box

dB <- long[, .(pct = 100 * mean(umi > 0), avg = mean(expr)), by = .(platform, condition, mouse, gene)]
dB[, scaled := avg / max(avg), by = .(platform, gene)]
dB[, mouse := factor(mouse, levels = unique(dB[order(platform, condition, mouse), mouse]))]
pD2 <- ggplot(dB, aes(gene, mouse)) + geom_point(aes(size = pct, colour = scaled)) +
  scale_size_continuous(range = DOT_RANGE_MOUSE, name = "% expressing") + dot_col +
  facet_grid(platform + condition ~ ., scales = "free_y", space = "free_y") +
  labs(x = NULL, y = NULL, title = TITLES[2]) + theme_pub(fs) + box +
  theme(strip.text.y = element_text(angle = 0))

st3D <- rbindlist(lapply(LIM, function(g) welch_taa(pb_gene(hs, g))[, gene := g]))
st3D[, p_adj := p.adjust(p, "BH"), by = platform]
st3D[, `:=`(lab = sprintf("%.2f%s", log2FC, fcase(!is.na(p_adj) & p_adj < 0.05, "**", !is.na(p) & p < 0.05, "*", default = "")),
            gene = factor(gene, levels = LIM))]
fwrite(st3D, file.path(tab_dir, "Fig3D_LIM_stats.csv")); print(st3D)
mx <- max(abs(st3D$log2FC), na.rm = TRUE)
pD3 <- ggplot(st3D, aes(gene, platform, fill = log2FC)) + geom_tile(colour = "white") +
  geom_text(aes(label = lab), size = pt(fs$label)) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-mx, mx)) +
  labs(x = NULL, y = NULL, title = TITLES[3],
       caption = "* raw p < 0.05; ** BH-adjusted p < 0.05 (Welch t-test, n = 3 vs 3)") +
  theme_pub(fs) + theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"))

p3D <- ((pD1 | pD2) + plot_layout(widths = WIDTHS)) / pD3 + plot_layout(heights = HEIGHTS)
save_panel(p3D, "Fig3D", W, H)

## =====================================================================
## Figure 3E - Mmp7 in cholangiocytes (three platforms)
##   top: single cells; bottom: per-mouse pseudobulk (mice with >= 20 cholangiocytes),
##   Welch t-test TAA vs control (fresh scRNA-seq: n = 1 per group, descriptive)
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 12, axis_text = 12, strip = 12, title = 12, label = 12)
W <- 95; H <- 85
POINT_SIZE <- 1.5
TITLES  <- c("Mmp7 in cholangiocytes (single cells)",
             "Per-mouse pseudobulk (mice with \u2265 20 cholangiocytes)")
HEIGHTS <- c(1, 1)
## ==================

ch <- cd[lineage == "Cholangiocytes"]
ch[, expr := log1p(1e4 * Mmp7 / lib)]
lab3E <- ch[, .(txt = sprintf("%.0f%%\nn=%d", 100 * mean(Mmp7 > 0), .N)), by = .(platform, condition)]
pb3E <- pb_gene(ch, "Mmp7"); st3E <- welch_taa(pb3E)
fwrite(pb3E, file.path(tab_dir, "Fig3E_mmp7_pseudobulk.csv"))
fwrite(st3E, file.path(tab_dir, "Fig3E_mmp7_stats.csv")); print(st3E)

p3E <- (vln(ch, "condition", COND_COL, lab3E, expression(italic(Mmp7)~"(log-normalised)"), fs) + ggtitle(TITLES[1])) /
  (pb_plot(pb3E, st3E, expression(italic(Mmp7)~"log2(CPM+1)"), fs, POINT_SIZE) + ggtitle(TITLES[2])) +
  plot_layout(heights = HEIGHTS)
save_panel(p3E, "Fig3E", W, H)
