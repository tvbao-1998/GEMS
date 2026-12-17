## =====================================================================
## Figure 2 - Healthy mouse liver: Flex (fixed) vs fresh scRNA-seq vs snRNA-seq
##
## Part A (preprocessing, run once): load the Liver Cell Atlas and Flex data,
##   integrate the three platforms (requires Seurat v5), compute QC metrics and
##   hepatocyte zonation. Skip Part A if the saved objects already exist.
## Part B (figures): one section per panel (2A-2G). Each section has a
##   "SETTINGS" block for font sizes and panel size.
##
## Data: Liver Cell Atlas digest protocols (Guilliams et al. 2022, GSE192742);
##       Flex atlas (GSE295293), control mice only.
## =====================================================================


## =====================================================================
## SETUP: packages, paths, colours, helper functions
## =====================================================================
options(error = NULL)
suppressPackageStartupMessages({
  library(SeuratObject); library(Matrix); library(data.table)
  library(ggplot2); library(patchwork)
})

## ---- paths ----
data_dir  <- "C:/Users/vanba/Desktop/Bao san/9. New review/Data healthy in vivo scfresh healthy"
flex_file <- "C:/Users/vanba/Desktop/Bao san/6. Duc-san fixed RNA sequencing/Annotation/combined_TAA_fibrosis_annotated.rds"
save_dir  <- file.path(data_dir, "saved_objects")
out_dir   <- file.path(data_dir, "figures_final_v2")
panel_dir <- file.path(out_dir, "panels"); tab_dir <- file.path(out_dir, "tables")
stopifnot(dir.exists(data_dir))
dir.create(save_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir,   recursive = TRUE, showWarnings = FALSE)
cat("Panels will be saved in:", normalizePath(panel_dir), "\n")

RUN_PREPROCESSING <- FALSE   # TRUE: re-run Part A (overwrites files in saved_objects)

## ---- platforms and colours ----
PF_H     <- c("Flex (fixed)", "scRNA-seq (in vivo digest)", "snRNA-seq")
PF_H_LAB <- setNames(c("Flex (fixed)", "scRNA-seq (fresh, in vivo digest)", "snRNA-seq (frozen)"), PF_H)
PF_H_COL <- setNames(c("#D55E00", "#0072B2", "#009E73"), PF_H_LAB)
CT_COLS <- c("Hepatocytes" = "#E64B35", "Endothelial cells" = "#4DBBD5", "Stellate cells" = "#00A087",
             "Cholangiocytes" = "#F39B7F", "Mesothelial cells" = "#7E6148", "Macrophages" = "#3C5488",
             "Dendritic cells" = "#9467BD", "Neutrophils" = "#B09C85", "Basophils" = "#DBB54B",
             "B cells" = "#8491B4", "T/NK cells" = "#91D1C2", "Hepatic progenitors" = "#E377C2",
             "Proliferating" = "#FF7F0E")
CT_HEALTHY <- c("Hepatocytes", "Endothelial cells", "Stellate cells", "Cholangiocytes", "Mesothelial cells",
                "Macrophages", "Dendritic cells", "Neutrophils", "B cells", "T/NK cells", "Hepatic progenitors")
MAIN_CT  <- c("Hepatocytes", "Endothelial cells", "Stellate cells", "Cholangiocytes",
              "Macrophages", "B cells", "T/NK cells")
CT_SHORT <- c("Hepatocytes" = "Hep", "Endothelial cells" = "Endo", "Stellate cells" = "HSC",
              "Cholangiocytes" = "Chol", "Macrophages" = "Mac", "B cells" = "B", "T/NK cells" = "T/NK")
MIN_CELLS_QC <- 10           # minimum cells per mouse x lineage for QC medians

## Liver Cell Atlas sequencing libraries -> mouse
MOUSE_MAP <- c(CS48 = "InVivo_A", CS52 = "InVivo_A", CS53 = "InVivo_A",
               CS88 = "InVivo_B", CS89 = "InVivo_B", CS90 = "InVivo_B",
               CS138 = "InVivo_C", CS139 = "InVivo_C", CS140 = "InVivo_C",
               ABU17 = "Nuclei_M2", ABU20 = "Nuclei_M3", ABU7 = "Nuclei_M4")

## gene sets
STRESS_GENES <- c("Fos","Fosb","Jun","Junb","Jund","Atf3","Egr1","Egr2","Ier2","Ier3","Ier5",
                  "Dusp1","Zfp36","Nr4a1","Socs3","Klf2","Klf4","Klf6","Btg2","Cebpd",
                  "Hspa1a","Hspa1b","Hspa8","Hsp90aa1","Hsp90ab1","Hspb1","Hspe1","Hspd1",
                  "Dnajb1","Dnaja1","Hsph1")                  # van den Brink et al. 2017
CV_SCORE <- c("Glul","Cyp2e1","Oat","Cyp1a2","Lect2","Rhbg","Cyp2a5","Slc1a2",
              "Gulo","Cyp7a1","Tbx3","Cyp2c37","Axin2")        # pericentral landmarks
PN_SCORE <- c("Cyp2f2","Hal","Sds","Pck1","Ass1","Arg1","Hsd17b13","Gls2",
              "Aldh1b1","Cdh1","Hamp","Sdhd")                  # periportal landmarks

## ---- fonts, theme, saving ----
panel_fonts <- function(base = 7, title = base + 1, axis_title = base, axis_text = base - 0.5,
                        legend_title = base, legend_text = base - 0.5, strip = base + 0.5,
                        stat = base, label = base - 1, point = 1)
  list(base = base, title = title, axis_title = axis_title, axis_text = axis_text,
       legend_title = legend_title, legend_text = legend_text, strip = strip,
       stat = stat, label = label, point = point)
pt <- function(x) x / ggplot2::.pt                         # points -> ggplot text size
wrap_lab <- function(x) gsub(" \\(", "\n(", x)             # line break before "("
theme_pub <- function(fs) theme_classic(base_size = fs$base) +
  theme(plot.title   = element_text(size = fs$title, face = "bold", hjust = 0.5),
        axis.title   = element_text(size = fs$axis_title),
        axis.text    = element_text(size = fs$axis_text, colour = "black"),
        legend.title = element_text(size = fs$legend_title),
        legend.text  = element_text(size = fs$legend_text),
        legend.key.size = unit(0.3, "cm"),
        strip.text   = element_text(size = fs$strip, face = "bold"),
        strip.background = element_blank())
legend_inside <- function(pos, just = pos) {
  if (packageVersion("ggplot2") >= "3.5.0")
    theme(legend.position = "inside", legend.position.inside = pos, legend.justification = just)
  else theme(legend.position = pos, legend.justification = just)
}
save_panel <- function(p, name, w_mm, h_mm) {
  ggsave(file.path(panel_dir, paste0(name, ".pdf")), p, width = w_mm, height = h_mm, units = "mm")
  ggsave(file.path(panel_dir, paste0(name, ".png")), p, width = w_mm, height = h_mm, units = "mm",
         dpi = 600, bg = "white")
  saveRDS(p, file.path(panel_dir, paste0(name, ".rds")))
  cat("Saved", name, "\n"); print(p)
}

## ---- statistics: Welch ANOVA + Welch t-test vs Flex, BH within panel ----
stars <- function(p) fifelse(is.na(p), "", fifelse(p < 0.001, "***", fifelse(p < 0.01, "**",
                                                                             fifelse(p < 0.05, "*", "ns"))))
welch_vs_ref <- function(d, value, group, ref = PF_H_LAB[[1]]) {
  res <- rbindlist(lapply(split(as.data.table(d), by = group), function(x) {
    v <- x[[value]]; g <- droplevels(factor(x$platform)); ok <- is.finite(v); v <- v[ok]; g <- droplevels(g[ok])
    pa <- if (nlevels(g) > 1 && all(table(g) >= 2))
      tryCatch(oneway.test(v ~ g, var.equal = FALSE)$p.value, error = function(e) NA_real_) else NA_real_
    r <- v[g == ref]
    rbindlist(lapply(setdiff(levels(g), ref), function(lv) {
      y <- v[g == lv]
      p <- if (length(y) >= 2 && length(r) >= 2) tryCatch(t.test(y, r)$p.value, error = function(e) NA_real_) else NA_real_
      data.table(group = as.character(x[[group]][1]), platform = lv, mean_ref = mean(r), mean = mean(y),
                 p_anova = pa, p = p)
    }))
  }))
  res[, p_adj := p.adjust(p, "BH")][, sig := stars(p_adj)][]
}

## ---- bar plot: mean of mice (bar), SD (error bar), individual mice (dots), stars vs Flex ----
## star_pos = "bar": label at a fixed distance above each bar; "group": same height within a group
bar_platform <- function(d, value, group, groups, st, ylab, fs, cols, xlabs = groups,
                         show_points = TRUE, bar_width = 0.25, point_stroke = 0.4,
                         jitter = 0.04, star_gap = 0.06, star_pos = c("group", "bar"),
                         show_ns = TRUE) {
  star_pos <- match.arg(star_pos)
  d <- copy(as.data.table(d)); pfl <- names(cols)
  d$g   <- factor(d[[group]], levels = groups)
  d$pf  <- factor(as.character(d$platform), levels = pfl)
  d$val <- as.numeric(d[[value]])
  d <- d[!is.na(g) & is.finite(val)]
  off <- setNames(seq(-0.27, 0.27, length.out = length(pfl)), pfl)
  d[, x := as.numeric(g) + off[as.character(pf)]]
  s   <- d[, .(mean = mean(val), sd = sd(val)), by = .(pf, g, x)]
  rng <- diff(range(c(0, d$val, s$mean + s$sd), na.rm = TRUE))
  bar_top <- merge(d[, .(pmax = max(val)), by = .(pf, g)],
                   s[, .(pf, g, msd = mean + fifelse(is.na(sd), 0, sd))], by = c("pf", "g"))[, top := pmax(pmax, msd)]
  grp_top <- bar_top[, .(top_g = max(top)), by = g]
  lab <- copy(as.data.table(st))[, `:=`(pf = factor(platform, levels = pfl), g = factor(group, levels = groups))]
  if (!show_ns) lab <- lab[sig != "ns"]
  lab <- merge(lab[!is.na(g)], bar_top[, .(pf, g, top)], by = c("pf", "g"))
  lab <- merge(lab, grp_top, by = "g")
  lab[, `:=`(x = as.numeric(g) + off[as.character(pf)],
             y = (if (star_pos == "bar") top else top_g) + rng * star_gap)]
  
  p <- ggplot() +
    geom_col(data = s, aes(x, mean, fill = pf), width = bar_width) +
    geom_errorbar(data = s, aes(x, ymin = pmax(mean - sd, 0), ymax = mean + sd),
                  width = bar_width * 0.4, linewidth = 0.3, na.rm = TRUE)
  if (show_points)
    p <- p + geom_point(data = d, aes(x, val, fill = pf), size = fs$point, shape = 21,
                        colour = "black", stroke = point_stroke, show.legend = FALSE,
                        position = position_jitter(width = jitter, height = 0, seed = 1))
  p + geom_text(data = lab, aes(x, y, label = sig, colour = pf), size = pt(fs$stat),
                vjust = 0, show.legend = FALSE) +
    scale_fill_manual(values = cols, name = NULL, drop = FALSE) +
    scale_colour_manual(values = cols, guide = "none", drop = FALSE) +
    scale_x_continuous(breaks = seq_along(groups), labels = xlabs) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
    labs(x = NULL, y = ylab) + theme_pub(fs)
}

## ---- read a 10x-style matrix folder (searches sub-folders; no Seurat needed) ----
read_mtx_dir <- function(folder) {
  if (!dir.exists(folder)) stop("Folder not found: ", folder)
  f   <- list.files(folder, recursive = TRUE, full.names = TRUE)
  mtx <- grep("\\.mtx(\\.gz)?$", f, value = TRUE)
  if (!length(mtx)) stop("No .mtx file in: ", folder, "\nFiles: ", paste(basename(f), collapse = ", "))
  d    <- dirname(mtx[1]); fd <- list.files(d)
  bc_f <- grep("barcodes|cells", fd, value = TRUE)[1]
  ft_f <- grep("features|genes", fd, value = TRUE)[1]
  if (is.na(bc_f) || is.na(ft_f)) stop("Missing barcodes/features file in: ", d, "\nFiles: ", paste(fd, collapse = ", "))
  bc   <- fread(file.path(d, bc_f), header = FALSE)[[1]]
  feat <- fread(file.path(d, ft_f), header = FALSE)
  gcol <- if (ncol(feat) >= 2 && all(grepl("^ENSMUSG", feat[[1]][1:10]))) 2 else 1   # gene symbol column
  m <- as(readMM(mtx[1]), "CsparseMatrix")
  stopifnot(nrow(m) == nrow(feat), ncol(m) == length(bc))
  rownames(m) <- make.unique(as.character(feat[[gcol]])); colnames(m) <- bc
  m
}
mt_pct <- function(m) 100 * Matrix::colSums(m[grepl("^mt-", rownames(m)), , drop = FALSE]) / Matrix::colSums(m)


## #####################################################################
## PART A - PREPROCESSING (run once; set RUN_PREPROCESSING <- TRUE)
## #####################################################################
if (RUN_PREPROCESSING) {
  
  ## =====================================================================
  ## A1. Load Liver Cell Atlas data (in vivo digest = fresh scRNA-seq; nuclei = snRNA-seq)
  ## =====================================================================
  make_lca <- function(folder, annot_file, platform) {
    counts <- read_mtx_dir(file.path(data_dir, folder))
    ann    <- as.data.frame(fread(file.path(data_dir, annot_file)))
    overlap <- sapply(ann, function(x) sum(as.character(x) %in% colnames(counts)))
    bc_col  <- names(which.max(overlap))
    cat(platform, ": barcode column", bc_col, "| matched", max(overlap), "/", ncol(counts), "cells\n")
    if (max(overlap) == 0) stop("Barcodes do not match the annotation file")
    rownames(ann) <- as.character(ann[[bc_col]])
    keep <- intersect(colnames(counts), rownames(ann))
    obj  <- CreateSeuratObject(counts[, keep], project = platform, meta.data = ann[keep, , drop = FALSE])
    obj$platform   <- platform
    obj$percent.mt <- mt_pct(LayerData(obj, layer = "counts"))
    obj
  }
  invivo <- make_lca("rawData_digestInVivo", "annot_digestInVivo.csv", "fresh_invivo")
  nuclei <- make_lca("rawData_digestNuclei", "annot_digestNuclei.csv", "snRNA")
  for (o in list(invivo, nuclei)) {
    cat("\n==", unique(o$platform), "| cells x genes:", ncol(o), "x", nrow(o),
        "| median genes/cell:", median(o$nFeature_RNA), "| median %mt:", round(median(o$percent.mt), 2), "\n")
    print(table(o$sample))
  }
  saveRDS(invivo, file.path(save_dir, "04_LCA_invivo_raw.rds"))
  saveRDS(nuclei, file.path(save_dir, "05_LCA_nuclei_raw.rds"))
  
  ## =====================================================================
  ## A2. Flex control mice
  ## =====================================================================
  flex <- readRDS(flex_file)
  DefaultAssay(flex) <- "RNA"
  if (any(grepl("^counts\\.", Layers(flex[["RNA"]])))) flex[["RNA"]] <- JoinLayers(flex[["RNA"]])
  print(table(flex$group_plot, useNA = "ifany"))                 # CONT, TAA, TAA_RE
  
  ctrl <- colnames(flex)[flex$group_plot == "CONT"]
  cat("Control cells:", length(ctrl), "(expected 13,948)\n")
  flex_h <- CreateSeuratObject(counts = LayerData(flex, assay = "RNA", layer = "counts")[, ctrl],
                               meta.data = flex@meta.data[ctrl, , drop = FALSE], project = "Flex")
  flex_h$platform       <- "Flex"
  flex_h$mouse          <- as.character(flex_h$orig.ident)
  flex_h$condition      <- "control"
  flex_h$cell_type_orig <- as.character(flex_h$cell_type)
  flex_h$percent.mt     <- mt_pct(LayerData(flex_h, layer = "counts"))
  print(table(flex_h$cell_type_orig, flex_h$mouse))
  writeLines(rownames(flex_h), file.path(data_dir, "flex_gene_list.txt"))
  saveRDS(flex_h, file.path(save_dir, "03_Flex_healthy_fullgenes.rds"))
  rm(flex); gc()
  
  ## =====================================================================
  ## A3. Label harmonisation, shared genes, minimal QC, RPCA integration (requires Seurat v5)
  ## =====================================================================
  library(Seurat)
  options(future.globals.maxSize = 8 * 1024^3)
  
  harmonise <- function(x) {
    y <- tolower(x)
    fcase(x == "Macs", "Macrophages", x == "HpSC", "Hepatic progenitors", x == "Fibroblasts", "Stellate cells",
          grepl("hepatocyte|^hep", y), "Hepatocytes",
          grepl("cholangio|biliary|^bec", y), "Cholangiocytes",
          grepl("mesothel", y), "Mesothelial cells",
          grepl("stellate|hsc|fibroblast|mesenchym|pericyte|smooth|vsmc", y), "Stellate cells",
          grepl("endothel|lsec|^ec|vein|arter|lymphatic|sinusoid", y), "Endothelial cells",
          grepl("neutro", y), "Neutrophils",
          grepl("kupffer|^kc|macrophage|mono|momac|lam", y), "Macrophages",
          grepl("dendritic|dc", y), "Dendritic cells",
          grepl("b cell|bcell|^b$|b cells|plasma", y), "B cells",
          grepl("t cell|tcell|nk|ilc|cd4|cd8|gd|mait|t/nk|nkt", y), "T/NK cells",
          default = "Other")
  }
  LCA_CT_COL <- "annot"                                          # author cell-type column (check)
  for (nm in c("invivo", "nuclei")) {
    o <- get(nm)
    o$cell_type_orig <- as.character(o@meta.data[[LCA_CT_COL]])
    o$sample_lca     <- as.character(o$sample)
    o$mouse          <- unname(MOUSE_MAP[o$sample_lca])          # 3 libraries per in vivo mouse
    assign(nm, o)
  }
  flex <- flex_h
  for (nm in c("flex", "invivo", "nuclei")) { o <- get(nm); o$cell_type_h <- harmonise(o$cell_type_orig); assign(nm, o) }
  print(table(invivo$cell_type_orig, invivo$cell_type_h))        # check mapping
  print(table(nuclei$cell_type_orig, nuclei$cell_type_h))
  
  genes <- Reduce(intersect, list(rownames(flex), rownames(invivo), rownames(nuclei)))
  cat("Shared genes:", length(genes), "\n")
  slim <- function(o) CreateSeuratObject(LayerData(o, assay = "RNA", layer = "counts")[genes, ],
                                         meta.data = o@meta.data[, intersect(c("platform", "mouse", "sample_lca", "cell_type_orig", "cell_type_h"),
                                                                             colnames(o@meta.data))])
  flex <- slim(flex); invivo <- slim(invivo); nuclei <- slim(nuclei)
  for (nm in c("flex", "invivo", "nuclei")) {
    o <- get(nm); n0 <- ncol(o); o <- subset(o, subset = nFeature_RNA >= 200)
    cat(nm, ": kept", ncol(o), "/", n0, "cells (>= 200 genes in shared space)\n"); assign(nm, o)
  }
  
  obj <- merge(flex, y = list(invivo, nuclei), add.cell.ids = c("Flex", "InVivo", "Nuclei"))
  obj <- JoinLayers(obj)
  obj$platform <- factor(obj$platform, levels = c("Flex", "fresh_invivo", "snRNA"), labels = PF_H)
  obj$batch <- paste(obj$platform, obj$mouse, sep = "_")
  obj[["RNA"]] <- split(obj[["RNA"]], f = obj$batch)
  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj, nfeatures = 2000)
  obj <- ScaleData(obj)
  obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
  obj <- RunUMAP(obj, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated")
  obj <- IntegrateLayers(obj, method = RPCAIntegration, orig.reduction = "pca",
                         new.reduction = "integrated.rpca", verbose = FALSE)
  obj <- RunUMAP(obj, dims = 1:30, reduction = "integrated.rpca", reduction.name = "umap.integrated")
  obj <- JoinLayers(obj)
  obj$cell_type_h <- factor(obj$cell_type_h, levels = CT_HEALTHY)
  print(table(obj$platform))                                      # Flex (fixed) = 13,948
  
  ## =====================================================================
  ## A4. QC metrics: complexity at 1,000 UMIs, mitochondrial fraction (full gene set),
  ##     dissociation-stress score (UCell), ambient Alb
  ## =====================================================================
  cnt  <- LayerData(obj, assay = "RNA", layer = "counts")
  keep <- colnames(obj)[obj$nCount_RNA >= 1000]
  set.seed(1)
  ds <- SampleUMI(cnt[, keep], max.umi = 1000, upsample = FALSE)
  g1k <- setNames(rep(NA_real_, ncol(obj)), colnames(obj)); g1k[keep] <- Matrix::colSums(ds > 0)
  obj$genes_at_1kUMI <- unname(g1k); rm(ds); gc()
  
  iv <- read_mtx_dir(file.path(data_dir, "rawData_digestInVivo"))
  sn <- read_mtx_dir(file.path(data_dir, "rawData_digestNuclei"))
  mt_all <- c(setNames(flex_h$percent.mt, paste0("Flex_", colnames(flex_h))),
              setNames(mt_pct(iv), paste0("InVivo_", colnames(iv))),
              setNames(mt_pct(sn), paste0("Nuclei_", colnames(sn))))
  obj$pct_mt_full <- unname(mt_all[colnames(obj)]); rm(iv, sn); gc()
  
  sc <- UCell::ScoreSignatures_UCell(cnt, features = list(stress = intersect(STRESS_GENES, rownames(obj))))
  obj$stress_score <- unname(sc[colnames(obj), "stress_UCell"])
  obj$alb_pos <- as.logical(cnt["Alb", ] > 0)
  saveRDS(obj, file.path(save_dir, "01_healthy_3platform_integrated.rds"))
  
  ## =====================================================================
  ## A5. Hepatocyte zonation: UCell CV/PN scores, zonation index, nine fixed layers
  ## =====================================================================
  hep <- subset(obj, cells = colnames(obj)[obj$cell_type_h == "Hepatocytes"])
  sc  <- UCell::ScoreSignatures_UCell(LayerData(hep, layer = "counts"),
                                      features = list(CV = intersect(CV_SCORE, rownames(hep)),
                                                      PN = intersect(PN_SCORE, rownames(hep))))
  hep$CV_score <- unname(sc[colnames(hep), "CV_UCell"])
  hep$PN_score <- unname(sc[colnames(hep), "PN_UCell"])
  hep$zidx <- with(hep@meta.data, ifelse(CV_score + PN_score > 0, CV_score / (CV_score + PN_score), NA))
  lims  <- quantile(hep$zidx, c(0.01, 0.99), na.rm = TRUE)
  brks9 <- seq(lims[1], lims[2], length.out = 10); brks9[1] <- -Inf; brks9[10] <- Inf
  hep$layer <- cut(hep$zidx, brks9, labels = paste0("L", 1:9))
  hep$zone  <- cut(as.integer(hep$layer), c(0, 3, 6, 9), labels = c("Periportal", "Midzonal", "Pericentral"))
  saveRDS(hep, file.path(save_dir, "02_hepatocytes_zonation.rds"))
}


## #####################################################################
## PART B - FIGURE 2 PANELS
## #####################################################################

## ---- load data ----
obj <- readRDS(file.path(save_dir, "01_healthy_3platform_integrated.rds"))
md  <- as.data.table(obj@meta.data, keep.rownames = "cell")[!is.na(mouse)]
md[, platform := factor(PF_H_LAB[as.character(platform)], levels = PF_H_LAB)]
print(table(md$platform, md$mouse))

hep <- readRDS(file.path(save_dir, "02_hepatocytes_zonation.rds"))
h   <- as.data.table(hep@meta.data, keep.rownames = "cell")[!is.na(mouse)]
h[, platform := factor(PF_H_LAB[as.character(platform)], levels = PF_H_LAB)]


## =====================================================================
## Figure 2A - Integrated UMAP, one plot per platform
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 7, title = 9, axis_title = 8, legend_text = 7.5)
W <- 180; H <- 62            # panel size (mm)
PT_SIZE    <- 0.15           # cell dot size
LEGEND_DOT <- 2.5            # dot size in the legend
PANEL_GAP  <- 4              # gap between plots (mm)
## ==================

emb <- Embeddings(obj, "umap.integrated")[md$cell, ]
d <- data.table(UMAP1 = emb[, 1], UMAP2 = emb[, 2], platform = md$platform,
                ct = factor(as.character(md$cell_type_h), levels = CT_HEALTHY))
xlim <- range(d$UMAP1); ylim <- range(d$UMAP2)                 # same limits for all plots
ct_show <- intersect(CT_HEALTHY, unique(as.character(d$ct)))

one_umap <- function(pf) {
  dd <- d[platform == pf]; set.seed(1); dd <- dd[sample(.N)]
  ggplot(dd, aes(UMAP1, UMAP2, colour = ct)) +
    geom_point(size = PT_SIZE, stroke = 0, show.legend = TRUE) +
    scale_colour_manual(values = CT_COLS, limits = ct_show, breaks = ct_show, drop = FALSE, name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = LEGEND_DOT), ncol = 1)) +
    coord_fixed(xlim = xlim, ylim = ylim) +
    labs(x = "UMAP 1", y = "UMAP 2",
         title = sprintf("%s\n(n = %s)", pf, format(nrow(dd), big.mark = ",", trim = TRUE))) +
    theme_pub(fs) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          plot.title = element_text(size = fs$title, face = "bold", hjust = 0.5, lineheight = 0.9),
          plot.margin = margin(2, PANEL_GAP / 2, 2, PANEL_GAP / 2, unit = "mm"))
}
umaps <- lapply(seq_along(levels(d$platform)), function(i) {
  p <- one_umap(levels(d$platform)[i])
  if (i < length(levels(d$platform))) p + theme(legend.position = "none") else p + theme(legend.position = "right")
})
p2A <- wrap_plots(umaps, nrow = 1)
save_panel(p2A, "Fig2A", W, H)


## =====================================================================
## Figure 2B - Cell-type composition (mean of 3 mice)
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 10, axis_title = 10, axis_text = 10)
W <- 40; H <- 65
BAR_WIDTH   <- 0.75
BORDER_COL  <- "black"
X_ANGLE     <- 45
SHOW_LEGEND <- FALSE         # legend shown in panel A
## ==================

pm <- md[, .N, by = .(platform, mouse, ct = as.character(cell_type_h))]
pm[, pct := 100 * N / sum(N), by = .(platform, mouse)]
nm <- pm[, .(n_mice = uniqueN(mouse)), by = platform]
comp <- pm[, .(pct = sum(pct)), by = .(platform, ct)][nm, on = "platform"][, pct := pct / n_mice]
comp[, `:=`(ct = factor(ct, levels = rev(CT_HEALTHY)),
            xlab = factor(wrap_lab(as.character(platform)), levels = wrap_lab(PF_H_LAB)))]
fwrite(comp, file.path(tab_dir, "Fig2B_composition_mean.csv"))
fwrite(pm,   file.path(tab_dir, "Fig2B_composition_per_mouse.csv"))
print(dcast(comp, ct ~ platform, value.var = "pct", fill = 0), digits = 3)

p2B <- ggplot(comp, aes(xlab, pct, fill = ct)) +
  geom_col(width = BAR_WIDTH, colour = BORDER_COL, linewidth = 0.15) +
  scale_fill_manual(values = CT_COLS, breaks = CT_HEALTHY, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.01)), labels = function(v) paste0(v, "%")) +
  labs(x = NULL, y = "Cell composition (mean of 3 mice)") +
  theme_pub(fs) +
  theme(axis.text.x = element_text(angle = X_ANGLE, hjust = 1),
        legend.position = if (SHOW_LEGEND) "right" else "none")
save_panel(p2B, "Fig2B", W, H)

## =====================================================================
## Figure S2A - Cell-type composition of each mouse
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 12,
                  axis_title  = 12,     # y-axis title (pt)
                  axis_text   = 12,   # mouse IDs and % labels (pt)
                  strip       = 10,     # platform titles above each block (pt)
                  legend_text = 12)     # cell-type legend (pt)
W <- 180; H <- 80            # panel size (mm)
BAR_WIDTH   <- 0.85
BORDER_COL  <- "black"       # "white" for a lighter look
X_ANGLE     <- 45            # angle of mouse IDs
RENAME_MICE <- FALSE         # TRUE: "Mouse 1-3" within each platform; FALSE: original IDs
PANEL_GAP   <- 4             # gap between platform blocks (mm)
SHOW_LEGEND <- TRUE
## ==================

pmS <- md[, .N, by = .(platform, mouse, ct = as.character(cell_type_h))]
pmS[, pct := 100 * N / sum(N), by = .(platform, mouse)]
if (RENAME_MICE) {
  ids <- unique(pmS[, .(platform, mouse)])[order(platform, mouse)][, new := paste("Mouse", seq_len(.N)), by = platform]
  pmS <- pmS[ids, on = .(platform, mouse)][, mouse := new][, new := NULL]
}
pmS[, ct := factor(ct, levels = rev(CT_HEALTHY))]
fwrite(pmS, file.path(tab_dir, "FigS2A_composition_per_mouse.csv"))
print(dcast(pmS, ct ~ platform + mouse, value.var = "pct", fill = 0), digits = 3)

pS2A <- ggplot(pmS, aes(mouse, pct, fill = ct)) +
  geom_col(width = BAR_WIDTH, colour = BORDER_COL, linewidth = 0.15) +
  facet_grid(~ platform, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = CT_COLS, breaks = CT_HEALTHY, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.01)), labels = function(v) paste0(v, "%")) +
  labs(x = NULL, y = "Cell composition") +
  theme_pub(fs) +
  theme(axis.text.x = element_text(angle = X_ANGLE, hjust = 1),
        panel.spacing = unit(PANEL_GAP, "mm"),
        legend.position = if (SHOW_LEGEND) "right" else "none")

save_panel(pS2A, "FigS2A", W, H)

## =====================================================================
## Figure 2C - Genes detected at 1,000 UMIs (complexity at matched depth)
## Per-mouse medians; Welch ANOVA + Welch t-test vs Flex, BH within panel
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 7, axis_title = 12, axis_text = 12, legend_text = 12, stat = 12, point = 1.4)
W <- 70; H <- 65
SHOW_POINTS  <- TRUE
POINT_STROKE <- 0.4
JITTER       <- 0.04
STAR_POS     <- "group"      # "group": same height within a cell type; "bar": above each bar
STAR_GAP     <- 0.06
SHOW_NS      <- TRUE
SHOW_LEGEND  <- TRUE
LEGEND_ROWS  <- 1
BAR_WIDTH    <- 0.25
YLAB <- "Genes detected at 1,000 UMIs"
## ==================

d2C <- md[cell_type_h %in% MAIN_CT, .(n = .N, val = median(genes_at_1kUMI, na.rm = TRUE)),
          by = .(platform, mouse, group = as.character(cell_type_h))][n >= MIN_CELLS_QC & is.finite(val)]
st2C <- welch_vs_ref(d2C, "val", "group")
fwrite(d2C,  file.path(tab_dir, "Fig2C_per_mouse.csv"))
fwrite(st2C, file.path(tab_dir, "Fig2C_stats.csv"))
print(st2C[, .(group, platform, mean_ref = round(mean_ref), mean = round(mean),
               p = signif(p, 2), p_adj = signif(p_adj, 2), sig)])

p2C <- bar_platform(d2C, "val", "group", MAIN_CT, st2C, YLAB, fs, PF_H_COL,
                    xlabs = CT_SHORT[MAIN_CT], show_points = SHOW_POINTS, bar_width = BAR_WIDTH,
                    point_stroke = POINT_STROKE, jitter = JITTER, star_gap = STAR_GAP,
                    star_pos = STAR_POS, show_ns = SHOW_NS) +
  guides(fill = guide_legend(nrow = LEGEND_ROWS)) +
  theme(legend.position = if (SHOW_LEGEND) "top" else "none")
save_panel(p2C, "Fig2C", W, H)

## =====================================================================
## Figure S2B - Median genes per cell, by cell type (shared gene space)
## Per-mouse medians; Welch ANOVA + Welch t-test vs Flex, BH within panel
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 12,
                  axis_title  = 12,     # y-axis title (pt)
                  axis_text   = 12,   # cell-type labels and axis numbers (pt)
                  legend_text = 12,   # platform legend (pt)
                  stat        = 12,   # stars / "ns" (pt)
                  point       = 1.3)   # individual-mouse dots
W <- 88; H <- 65             # panel size (mm)
SHOW_POINTS  <- TRUE
POINT_STROKE <- 0.4
JITTER       <- 0.04
STAR_POS     <- "bar"        # "bar": above each bar; "group": same height within a cell type
STAR_GAP     <- 0.03
SHOW_NS      <- TRUE
SHOW_LEGEND  <- TRUE
LEGEND_ROWS  <- 1            # 2 if the legend is cut
BAR_WIDTH    <- 0.25
YLAB <- "Median genes per cell"
## ==================

dS2B <- md[cell_type_h %in% MAIN_CT, .(n = .N, val = median(as.numeric(nFeature_RNA))),
           by = .(platform, mouse, group = as.character(cell_type_h))][n >= MIN_CELLS_QC]
stS2B <- welch_vs_ref(dS2B, "val", "group")
fwrite(dS2B,  file.path(tab_dir, "FigS2B_per_mouse.csv"))
fwrite(stS2B, file.path(tab_dir, "FigS2B_stats.csv"))
print(stS2B[, .(group, platform, mean_ref = round(mean_ref), mean = round(mean),
                p = signif(p, 2), p_adj = signif(p_adj, 2), sig)])

pS2B <- bar_platform(dS2B, "val", "group", MAIN_CT, stS2B, YLAB, fs, PF_H_COL,
                     xlabs = CT_SHORT[MAIN_CT], show_points = SHOW_POINTS, bar_width = BAR_WIDTH,
                     point_stroke = POINT_STROKE, jitter = JITTER, star_gap = STAR_GAP,
                     star_pos = STAR_POS, show_ns = SHOW_NS) +
  guides(fill = guide_legend(nrow = LEGEND_ROWS)) +
  theme(legend.position = if (SHOW_LEGEND) "top" else "none")

save_panel(pS2B, "FigS2B", W, H)

## =====================================================================
## Figure S2C - Mitochondrial UMIs (%), full gene set of each dataset
## Per-mouse medians; Welch ANOVA + Welch t-test vs Flex, BH within panel
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 12,
                  axis_title  = 12,     # y-axis title (pt)
                  axis_text   = 12,   # cell-type labels and axis numbers (pt)
                  legend_text = 12,   # platform legend (pt)
                  stat        = 12,   # stars / "ns" (pt)
                  point       = 1.3)   # individual-mouse dots
W <- 88; H <- 65             # panel size (mm)
SHOW_POINTS  <- TRUE
POINT_STROKE <- 0.4
JITTER       <- 0.04
STAR_POS     <- "bar"        # "bar": above each bar; "group": same height within a cell type
STAR_GAP     <- 0.03
SHOW_NS      <- TRUE
SHOW_LEGEND  <- TRUE         # platform legend
LEGEND_POS   <- "top"        # "top", "right", "bottom", or c(x, y) inside the panel, e.g. c(0.02, 0.98)
LEGEND_ROWS  <- 1            # 2 if the legend is cut
BAR_WIDTH    <- 0.25
YLAB <- "Mitochondrial UMIs (%)"
## ==================

dS2C <- md[cell_type_h %in% MAIN_CT, .(n = .N, val = median(pct_mt_full, na.rm = TRUE)),
           by = .(platform, mouse, group = as.character(cell_type_h))][n >= MIN_CELLS_QC & is.finite(val)]
stS2C <- welch_vs_ref(dS2C, "val", "group")
fwrite(dS2C,  file.path(tab_dir, "FigS2C_per_mouse.csv"))
fwrite(stS2C, file.path(tab_dir, "FigS2C_stats.csv"))
print(stS2C[, .(group, platform, mean_ref = round(mean_ref, 2), mean = round(mean, 2),
                p = signif(p, 2), p_adj = signif(p_adj, 2), sig)])

pS2C <- bar_platform(dS2C, "val", "group", MAIN_CT, stS2C, YLAB, fs, PF_H_COL,
                     xlabs = CT_SHORT[MAIN_CT], show_points = SHOW_POINTS, bar_width = BAR_WIDTH,
                     point_stroke = POINT_STROKE, jitter = JITTER, star_gap = STAR_GAP,
                     star_pos = STAR_POS, show_ns = SHOW_NS) +
  guides(fill = guide_legend(nrow = LEGEND_ROWS))
pS2C <- pS2C + if (!SHOW_LEGEND) theme(legend.position = "none") else
  if (is.numeric(LEGEND_POS)) legend_inside(LEGEND_POS, c(0, 1)) else theme(legend.position = LEGEND_POS)

save_panel(pS2C, "FigS2C", W, H)
## =====================================================================
## Figure 2D - Dissociation-stress score (UCell; van den Brink et al. 2017)
## Per-mouse medians; Welch ANOVA + Welch t-test vs Flex, BH within panel
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 12, axis_title = 12, axis_text = 12, legend_text = 12, stat = 12, point = 1.3)
W <- 70; H <- 65
SHOW_POINTS  <- TRUE
POINT_STROKE <- 0.4
JITTER       <- 0.04
STAR_POS     <- "bar"
STAR_GAP     <- 0.03
SHOW_NS      <- TRUE
SHOW_LEGEND  <- TRUE
LEGEND_ROWS  <- 1
BAR_WIDTH    <- 0.25
YLAB <- "Dissociation-stress score (UCell)"
## ==================

d2D <- md[cell_type_h %in% MAIN_CT, .(n = .N, val = median(stress_score, na.rm = TRUE)),
          by = .(platform, mouse, group = as.character(cell_type_h))][n >= MIN_CELLS_QC & is.finite(val)]
st2D <- welch_vs_ref(d2D, "val", "group")
fwrite(d2D,  file.path(tab_dir, "Fig2D_per_mouse.csv"))
fwrite(st2D, file.path(tab_dir, "Fig2D_stats.csv"))
print(st2D[, .(group, platform, mean_ref = round(mean_ref, 3), mean = round(mean, 3),
               p = signif(p, 2), p_adj = signif(p_adj, 2), sig)])

p2D <- bar_platform(d2D, "val", "group", MAIN_CT, st2D, YLAB, fs, PF_H_COL,
                    xlabs = CT_SHORT[MAIN_CT], show_points = SHOW_POINTS, bar_width = BAR_WIDTH,
                    point_stroke = POINT_STROKE, jitter = JITTER, star_gap = STAR_GAP,
                    star_pos = STAR_POS, show_ns = SHOW_NS) +
  guides(fill = guide_legend(nrow = LEGEND_ROWS)) +
  theme(legend.position = if (SHOW_LEGEND) "top" else "none")
save_panel(p2D, "Fig2D", W, H)

## =====================================================================
## Figure S2D - Individual dissociation-stress genes by platform (dot plot)
## Dot size = % of cells expressing; colour = mean expression scaled across platforms
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 12,
                  axis_text    = 12,  # gene names and platform names (pt)
                  legend_title = 12,    # legend titles (pt)
                  legend_text  = 12)  # legend values (pt)
W <- 120; H <- 55            # panel size (mm)
STRESS_DOT <- c("Fos","Fosb","Jun","Junb","Atf3","Egr1","Ier2","Dusp1","Zfp36",
                "Hspa1a","Hspa1b","Hspa8","Hsp90aa1","Dnajb1")    # genes shown
DOT_RANGE  <- c(0, 5)        # smallest / largest dot
COL_LOW    <- "grey85"       # colour for low expression
COL_HIGH   <- "blue"         # colour for high expression
SCALE_CLIP <- 2.5            # scaled values clipped to +/- this (as in Seurat::DotPlot)
GENE_ITALIC <- TRUE
## ==================

genes <- intersect(STRESS_DOT, rownames(obj))
X <- LayerData(obj, assay = "RNA", layer = "data")[genes, md$cell, drop = FALSE]

dS2D <- rbindlist(lapply(levels(md$platform), function(l) {
  cc <- which(md$platform == l)
  data.table(platform = l, gene = genes,
             avg = log1p(Matrix::rowMeans(expm1(X[, cc, drop = FALSE]))),
             pct = 100 * Matrix::rowMeans(X[, cc, drop = FALSE] > 0))
}))
dS2D[, scaled := { s <- sd(avg); if (is.na(s) || s == 0) 0 else (avg - mean(avg)) / s }, by = gene]
dS2D[, scaled := pmin(pmax(scaled, -SCALE_CLIP), SCALE_CLIP)]
dS2D[, `:=`(platform = factor(platform, levels = rev(PF_H_LAB)), gene = factor(gene, levels = genes))]
fwrite(dS2D, file.path(tab_dir, "FigS2D_dotplot_values.csv"))
print(dcast(dS2D, gene ~ platform, value.var = "pct"), digits = 3)

pS2D <- ggplot(dS2D, aes(gene, platform)) +
  geom_point(aes(size = pct, colour = scaled)) +
  scale_size_continuous(range = DOT_RANGE, name = "Percent\nexpressed") +
  scale_colour_gradient(low = COL_LOW, high = COL_HIGH, name = "Average\nexpression") +
  scale_y_discrete(labels = wrap_lab) +
  labs(x = NULL, y = NULL) +
  theme_pub(fs) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = if (GENE_ITALIC) "italic" else "plain"))

save_panel(pS2D, "FigS2D", W, H)
## =====================================================================
## Figure 2E - Distribution of the hepatocyte zonation index, CV/(CV + PN)
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 12, axis_title = 12, axis_text = 12, legend_text = 12)
W <- 75; H <- 55
LINE_WIDTH  <- 1
ADJUST      <- 1             # density bandwidth multiplier
KEY_WIDTH   <- 6             # legend line length (mm)
LEGEND_POS  <- c(0.98, 0.98) # legend position inside the panel (0-1)
SHOW_LEGEND <- TRUE
## ==================

print(h[, .(n_hepatocytes = .N, n_with_index = sum(!is.na(zidx)),
            median_index = round(median(zidx, na.rm = TRUE), 3)), by = platform])

p2E <- ggplot(h[!is.na(zidx)], aes(zidx, colour = platform)) +
  stat_density(geom = "line", position = "identity", linewidth = LINE_WIDTH,
               adjust = ADJUST, lineend = "round") +
  scale_colour_manual(values = PF_H_COL, name = NULL) +
  guides(colour = guide_legend(override.aes = list(linewidth = LINE_WIDTH))) +
  scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0\nPeriportal", "0.5", "1\nPericentral"),
                     expand = expansion(mult = c(0.08, 0.12))) +
  labs(x = "Hepatocyte zonation index", y = "Density") +
  theme_pub(fs) +
  theme(legend.background = element_blank(), legend.key.width = unit(KEY_WIDTH, "mm"),
        plot.margin = margin(4, 10, 4, 4))
p2E <- p2E + if (SHOW_LEGEND) legend_inside(LEGEND_POS) else theme(legend.position = "none")
save_panel(p2E, "Fig2E", W, H)


## =====================================================================
## Figure 2F - Hepatocytes per lobule zone (PN / Mid / PC), stacked bars (mean of 3 mice)
## Per-mouse %; Welch t-test vs Flex, BH within panel
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 12, axis_title = 12, axis_text = 12, legend_text = 12, label = 12)
W <- 65; H <- 60
ZONE_LAB    <- c(Periportal = "PN", Midzonal = "Mid", Pericentral = "PC")
ZONE_COLS   <- c(PN = "#D55E00", Mid = "#0072B2", PC = "#009E73")
TEXT_COLS   <- c(PN = "white", Mid = "white", PC = "white")
SHOW_SD     <- FALSE         # TRUE: "mean ± SD"; FALSE: mean only
SHOW_NS     <- FALSE         # TRUE: also show "ns"; FALSE: stars only when p_adj < 0.05
MIN_PCT     <- 4             # no label in blocks smaller than this
BAR_WIDTH   <- 0.7
LEGEND_POS  <- c(0.99, 0.5)
RIGHT_SPACE <- 1.3           # space on the right for the legend (in bar widths)
## ==================

## % of hepatocytes per zone in each mouse (zones without cells = 0%)
zm   <- h[!is.na(zone), .N, by = .(platform, mouse, group = as.character(zone))]
full <- unique(h[, .(platform, mouse)])[, .(group = names(ZONE_LAB)), by = .(platform, mouse)]
d2F  <- zm[full, on = .(platform, mouse, group)][is.na(N), N := 0L]
d2F[, pct := 100 * N / sum(N), by = .(platform, mouse)]
st2F <- welch_vs_ref(d2F, "pct", "group")
fwrite(d2F,  file.path(tab_dir, "Fig2F_per_mouse.csv"))
fwrite(st2F, file.path(tab_dir, "Fig2F_stats.csv"))
print(st2F[, .(group, platform, mean_ref = round(mean_ref, 1), mean = round(mean, 1),
               p = signif(p, 2), p_adj = signif(p_adj, 2), sig)])

zs <- d2F[, .(mean = mean(pct), sd = sd(pct)), by = .(platform, group)]
zs <- merge(zs, st2F[, .(platform, group, sig)], by = c("platform", "group"), all.x = TRUE)
zs[is.na(sig) | (!SHOW_NS & sig == "ns"), sig := ""]
zs[, `:=`(zone = factor(ZONE_LAB[group], levels = rev(ZONE_LAB)),
          xlab = factor(wrap_lab(as.character(platform)), levels = wrap_lab(PF_H_LAB)))]
zs[, txt := paste0(if (SHOW_SD) sprintf("%.0f ± %.0f", mean, sd) else sprintf("%.0f", mean),
                   fifelse(sig == "", "", paste0(" ", sig)))]
zs[mean < MIN_PCT, txt := ""]
print(zs[order(platform, zone), .(platform, zone, mean = round(mean, 1), sd = round(sd, 1), sig)])

p2F <- ggplot(zs, aes(xlab, mean, fill = zone)) +
  geom_col(width = BAR_WIDTH, colour = "white", linewidth = 0.3) +
  geom_text(aes(label = txt, colour = zone), position = position_stack(vjust = 0.5),
            size = pt(fs$label), show.legend = FALSE) +
  scale_fill_manual(values = ZONE_COLS, breaks = ZONE_LAB, name = NULL) +
  scale_colour_manual(values = TEXT_COLS, guide = "none") +
  scale_x_discrete(expand = expansion(add = c(0.6, RIGHT_SPACE))) +
  scale_y_continuous(expand = c(0, 0), labels = function(v) paste0(v, "%")) +
  labs(x = NULL, y = "Hepatocytes (%, mean of 3 mice)",
       caption = "* BH-adjusted p < 0.05 vs Flex (Welch t-test, n = 3 mice)") +
  theme_pub(fs) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.background = element_blank()) +
  legend_inside(LEGEND_POS, c(1, 0.5))
save_panel(p2F, "Fig2F", W, H)


## =====================================================================
## Figure 2G - Glul-high hepatocytes (>= 3 Glul UMIs)
## Per-mouse %; Welch t-test vs Flex, BH within panel
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 14, axis_title = 14, axis_text = 14, stat = 14, point = 1.3)
W <- 35; H <- 55
GLUL_HIGH    <- 3            # Glul UMI threshold
SHOW_POINTS  <- TRUE
POINT_STROKE <- 0.4
JITTER       <- 0.04
STAR_POS     <- "bar"
STAR_GAP     <- 0.03
SHOW_NS      <- TRUE
BAR_WIDTH    <- 0.25
GROUP_LAB    <- paste0("Glul \u2265 ", GLUL_HIGH, " UMI")
YLAB <- "Glul-high hepatocytes (%)"
## ==================

glul <- LayerData(hep, layer = "counts")["Glul", h$cell]
h[, glul_hi := as.numeric(glul) >= GLUL_HIGH]
d2G  <- h[, .(n = .N, pct = 100 * mean(glul_hi)), by = .(platform, mouse)][, group := GROUP_LAB]
st2G <- welch_vs_ref(d2G, "pct", "group")
fwrite(d2G,  file.path(tab_dir, "Fig2G_per_mouse.csv"))
fwrite(st2G, file.path(tab_dir, "Fig2G_stats.csv"))
print(d2G[, .(pct = sprintf("%.1f ± %.1f", mean(pct), sd(pct))), by = platform])
print(st2G[, .(platform, mean_ref = round(mean_ref, 1), mean = round(mean, 1),
               p = signif(p, 2), p_adj = signif(p_adj, 2), sig)])

p2G <- bar_platform(d2G, "pct", "group", GROUP_LAB, st2G, YLAB, fs, PF_H_COL,
                    show_points = SHOW_POINTS, bar_width = BAR_WIDTH,
                    point_stroke = POINT_STROKE, jitter = JITTER, star_gap = STAR_GAP,
                    star_pos = STAR_POS, show_ns = SHOW_NS) +
  theme(legend.position = "none")
save_panel(p2G, "Fig2G", W, H)

## =====================================================================
## Figure S2E - Hepatocytes expressing Cyp2e1 / Cyp2f2, and hepatocytes with no
## periportal landmark detected (PN score = 0)
## Per-mouse %; Welch ANOVA + Welch t-test vs Flex, BH within panel
## =====================================================================
## ==== SETTINGS ====
fs <- panel_fonts(base = 12,
                  axis_title  = 12,     # y-axis title (pt)
                  axis_text   = 12,   # group labels and axis numbers (pt)
                  legend_text = 12,   # platform legend (pt)
                  stat        = 12,   # stars / "ns" (pt)
                  point       = 1.3)   # individual-mouse dots
W <- 75; H <- 60             # panel size (mm)
GROUP_LAB <- c(Cyp2e1 = "Cyp2e1+", Cyp2f2 = "Cyp2f2+", noPN = "No PN\nlandmark")
SHOW_POINTS  <- TRUE
POINT_STROKE <- 0.4
JITTER       <- 0.04
STAR_POS     <- "bar"        # "bar": above each bar; "group": same height within a group
STAR_GAP     <- 0.03
SHOW_NS      <- TRUE
SHOW_LEGEND  <- TRUE
LEGEND_POS   <- "top"        # "top", "right", or c(x, y) inside the panel
LEGEND_ROWS  <- 1            # 2-3 if the legend is cut
BAR_WIDTH    <- 0.25
YLAB <- "Hepatocytes (%)"
## ==================

cntH <- LayerData(hep, layer = "counts")[c("Cyp2e1", "Cyp2f2"), h$cell, drop = FALSE]
hm <- copy(h)[, `:=`(Cyp2e1 = as.numeric(cntH["Cyp2e1", ]) > 0,
                     Cyp2f2 = as.numeric(cntH["Cyp2f2", ]) > 0,
                     noPN   = PN_score == 0)]
dS2E <- melt(hm[, .(platform, mouse, Cyp2e1, Cyp2f2, noPN)], id.vars = c("platform", "mouse"),
             variable.name = "group", value.name = "pos")
dS2E <- dS2E[, .(pct = 100 * mean(pos, na.rm = TRUE)), by = .(platform, mouse, group = as.character(group))]
stS2E <- welch_vs_ref(dS2E, "pct", "group")
fwrite(dS2E,  file.path(tab_dir, "FigS2E_per_mouse.csv"))
fwrite(stS2E, file.path(tab_dir, "FigS2E_stats.csv"))
print(dcast(dS2E[, .(pct = sprintf("%.1f ± %.1f", mean(pct), sd(pct))), by = .(platform, group)],
            group ~ platform, value.var = "pct"))
print(stS2E[, .(group, platform, mean_ref = round(mean_ref, 1), mean = round(mean, 1),
                p = signif(p, 2), p_adj = signif(p_adj, 2), sig)])

pS2E <- bar_platform(dS2E, "pct", "group", names(GROUP_LAB), stS2E, YLAB, fs, PF_H_COL,
                     xlabs = GROUP_LAB, show_points = SHOW_POINTS, bar_width = BAR_WIDTH,
                     point_stroke = POINT_STROKE, jitter = JITTER, star_gap = STAR_GAP,
                     star_pos = STAR_POS, show_ns = SHOW_NS) +
  guides(fill = guide_legend(nrow = LEGEND_ROWS))
pS2E <- pS2E + if (!SHOW_LEGEND) theme(legend.position = "none") else
  if (is.numeric(LEGEND_POS)) legend_inside(LEGEND_POS, c(1, 1)) else theme(legend.position = LEGEND_POS)

save_panel(pS2E, "FigS2E", W, H)