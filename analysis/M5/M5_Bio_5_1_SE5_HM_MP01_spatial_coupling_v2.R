#!/usr/bin/env Rscript
# =============================================================================
# M5_Bio_5_1 | Targeted SE5–HM_MP01 spatial coupling | SCRIPT v2
# ANALYSIS v1 (new script versions do not imply changed biological analyses)
# =============================================================================
# Scientific question
#   Does the already-frozen, independently discovered myCAF/ECM metaprogram
#   HM_MP01 spatially accompany SE5 along the PDAC liver-metastasis boundary?
#   Is their spot-level association retained after accounting for the
#   independently constructed host-to-lesion spatial position?
#
# This is a targeted EXPLORATORY analysis, not a new MP discovery or mechanism.
# HM_MP01 is never redefined, reselected, or renumbered. All inferences use
# SECTION/PATIENT units; spots only describe within-section spatial relations.
#
# Required existing inputs in SE_metastasis:
#   results/.../M5_2_3_4_SE_host_lesion_spatial_organization/tables/
#       GSE272362_HM_principal_axis_SE_spots.tsv.gz
#   results/.../M5_Bio_2_2B_GSE272362_final_T12_MP_v1/tables/
#       T12_final_MP_top50_genes.tsv
#   data/standardized/01_panCancer_LM/spatial/GSE272362/PDAC_Updated.rds
#
# Original functional-annotation code's HM_MP01 scoring is reproduced:
#  1) Spatial assay, normalized `data` layer
#  2) gene-wise mean and SD over ALL spots in PDAC_Updated (before HM filter)
#  3) for each spot, mean of z-scored genes in frozen top-50 HM_MP01 set.
# Do not substitute a different module-scoring method: it would not reproduce
# the already-used M5_Bio_3_3 MP scoring definition.
#
# Dependencies: data.table, Matrix, SeuratObject, ggplot2; optional ragg, svglite
# Output: focused plotdata TSVs, QC, TXT report, PDF/PNG/SVG exploratory figure.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(SeuratObject)
  library(ggplot2)
})

# ---- Paths ----
ROOT_CANDIDATES <- c(
  "/Users/kai/BaiduSyncdisk/SE_metastasis",
  file.path(getwd(), "SE_metastasis"),
  getwd()
)
PROJECT_ROOT <- ROOT_CANDIDATES[
  file.exists(file.path(ROOT_CANDIDATES, "data", "standardized")) &
  dir.exists(file.path(ROOT_CANDIDATES, "results"))
]
if (!length(PROJECT_ROOT)) {
  stop("Could not find SE_metastasis project root. Set PROJECT_ROOT manually.")
}
PROJECT_ROOT <- PROJECT_ROOT[1L]

M5_ROOT <- file.path(PROJECT_ROOT, "results", "01_panCancer_LM",
                     "M5_liver_associated_common_SE")
AXIS_FILE <- file.path(M5_ROOT, "M5_2_spatial", "GSE272362",
                       "M5_2_3_4_SE_host_lesion_spatial_organization", "tables",
                       "GSE272362_HM_principal_axis_SE_spots.tsv.gz")
MP_GENE_FILE <- file.path(M5_ROOT, "M5_3_biological_anchoring",
                          "M5_Bio_2_2B_GSE272362_final_T12_MP_v1", "tables",
                          "T12_final_MP_top50_genes.tsv")
SPATIAL_RDS <- file.path(PROJECT_ROOT, "data", "standardized",
                         "01_panCancer_LM", "spatial", "GSE272362",
                         "PDAC_Updated.rds")
OUT_DIR <- file.path(M5_ROOT, "M5_3_biological_anchoring",
                     "M5_Bio_5_1_SE5_HM_MP01_spatial_coupling_v1")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Explicit overrides, only if the user's local project stores a frozen file
# elsewhere. No file is selected by loose basename similarity automatically.
# AXIS_FILE <- "/absolute/path/GSE272362_HM_principal_axis_SE_spots.tsv.gz"
# MP_GENE_FILE <- "/absolute/path/T12_final_MP_top50_genes.tsv"
# SPATIAL_RDS <- "/absolute/path/PDAC_Updated.rds"

N_EXPECTED_SECTIONS <- 6L
MIN_SECTION_SPOTS <- 80L
MIN_MP_GENES <- 40L
MIN_EXACT_BARCODE_MATCH <- 0.98
SET_SEED <- 20261017L
set.seed(SET_SEED)

for (f in c(AXIS_FILE, MP_GENE_FILE, SPATIAL_RDS)) {
  if (!file.exists(f)) stop("Missing frozen input: ", f)
}

note <- function(...) message(sprintf(...))
fmt <- function(x, d = 3L) ifelse(is.finite(x), sprintf(paste0("%.",d,"f"),x), "NA")

# ---- Audit frozen spatial axis ----
a <- data.table::fread(AXIS_FILE)
required <- c("ImageName", "PatientID", "Barcode", "SignedHostLesionDistance",
              "SEonly_SE5", "BoundaryEligible", "AxisUsableSpot")
if (length(missing <- setdiff(required, names(a)))) {
  stop("Axis input missing mandatory columns: ", paste(missing, collapse = ", "))
}

# Preserve the *preselected* principal-axis membership. Do not reselect by
# SE5 or MP values. The uploaded file contains 6 eligible sections.
a <- a[as.logical(BoundaryEligible) & as.logical(AxisUsableSpot)]
a[, `:=`(ImageName = as.character(ImageName),
         PatientID = as.character(PatientID),
         Barcode = as.character(Barcode),
         SE5 = as.numeric(SEonly_SE5),
         Distance = as.numeric(SignedHostLesionDistance))]
a <- a[is.finite(SE5) & is.finite(Distance)]
if (anyDuplicated(a[, .(ImageName, Barcode)]) > 0L) {
  stop("Duplicate ImageName + Barcode in axis input")
}
if (uniqueN(a$ImageName) != N_EXPECTED_SECTIONS) {
  stop("Expected exactly six PRE-FROZEN eligible HM sections, got ",
       uniqueN(a$ImageName), ". Found: ", paste(unique(a$ImageName),collapse=", "))
}
if (uniqueN(a$PatientID) != N_EXPECTED_SECTIONS) {
  stop("Expected six independently represented patients; found ",
       uniqueN(a$PatientID), ". Review section and patient IDs.")
}
if (any(a$SE5 < -1e-8 | a$SE5 > 1 + 1e-8)) {
  stop("SEonly_SE5 contains values outside [0,1].")
}
if (any(a[, .N, by = ImageName]$N < MIN_SECTION_SPOTS)) {
  stop("A frozen HM section has fewer than ", MIN_SECTION_SPOTS, " eligible spots")
}

# ---- Frozen HM_MP01 genes ----
genes_dt <- data.table::fread(MP_GENE_FILE)
if (!all(c("MP_ID", "DiseaseStatus", "GeneRank", "Gene") %in% names(genes_dt))) {
  stop("MP gene table must have MP_ID, DiseaseStatus, GeneRank, Gene")
}
g <- genes_dt[MP_ID == "HM_MP01" & DiseaseStatus == "HM"][order(GeneRank)]
if (nrow(g) != 50L || uniqueN(g$Gene) != 50L) {
  stop("Expected exactly 50 unique frozen HM_MP01 genes; got ", nrow(g))
}
mp_genes <- as.character(g$Gene)

# ---- Read frozen spatial expression and reproduce original MP score ----
note("Reading frozen spatial RDS: %s", SPATIAL_RDS)
obj <- readRDS(SPATIAL_RDS)
if (!inherits(obj, "Seurat")) stop("Spatial RDS is not a Seurat object")
assay_name <- "Spatial"
if (!(assay_name %in% SeuratObject::Assays(obj))) {
  stop("'Spatial' assay missing. Original M5_Bio_3_3 scoring requires Spatial/data")
}
all_genes <- rownames(obj[[assay_name]])
present <- intersect(mp_genes, all_genes)
if (length(present) < MIN_MP_GENES) {
  stop("Only ",length(present),"/50 frozen MP genes found in Spatial assay")
}

# Request only the 50 genes, not the entire assay, to minimize temporary memory.
expr <- tryCatch(
  SeuratObject::LayerData(object = obj, assay = assay_name, layer = "data",
                          features = present),
  error = function(e) {
    note("Feature-restricted LayerData failed (%s); trying assay object method.",
         conditionMessage(e))
    tryCatch(SeuratObject::LayerData(object = obj[[assay_name]],
                                      layer = "data", features = present),
             error = function(e2) stop("Cannot read Spatial data layer: ",
                                       conditionMessage(e2)))
  }
)
if (is.null(rownames(expr)) || is.null(colnames(expr))) {
  stop("Spatial/data gene and spot names are required")
}
if (!inherits(expr, "Matrix")) expr <- Matrix::Matrix(expr, sparse = TRUE)
expr <- expr[intersect(mp_genes, rownames(expr)), , drop = FALSE]
if (nrow(expr) < MIN_MP_GENES) stop("Insufficient genes retrieved from data layer")

# ORIGINAL M5_Bio_3_3 formula: mean of per-gene z-scores across the *whole*
# object. Gene standardization occurs before restricting to the six HM sections.
gene_mean <- Matrix::rowMeans(expr)
gene_sd <- sqrt(pmax(Matrix::rowMeans(expr ^ 2) - gene_mean ^ 2, 0))
names(gene_mean) <- rownames(expr)
names(gene_sd) <- rownames(expr)
valid_genes <- names(gene_sd)[is.finite(gene_sd) & gene_sd > 0]
if (length(valid_genes) < MIN_MP_GENES) {
  stop("Fewer than ",MIN_MP_GENES," expressed non-constant HM_MP01 genes")
}
x <- expr[valid_genes, , drop = FALSE]
weighted <- Matrix::Diagonal(x = 1 / gene_sd[valid_genes]) %*% x
mp_score <- as.numeric(Matrix::colMeans(weighted) -
                         mean(gene_mean[valid_genes] / gene_sd[valid_genes]))
names(mp_score) <- colnames(x)
rm(weighted, expr, x)
gc(verbose = FALSE)

# Exact barcode matching only. No silently stripped suffixes or row-order joins.
if (anyDuplicated(names(mp_score))) stop("Duplicate barcode names in Spatial assay")
a[, MP_match := match(Barcode, names(mp_score))]
match_fraction <- mean(!is.na(a$MP_match))
if (match_fraction < MIN_EXACT_BARCODE_MATCH) {
  # Write failed-match example for targeted correction instead of guessing.
  miss <- a[is.na(MP_match), .(ImageName, PatientID, Barcode)]
  data.table::fwrite(head(miss, 30L),
                     file.path(OUT_DIR,"M5_Bio_5_1_unmatched_barcodes_v1.tsv"), sep="\t")
  stop(sprintf("Only %.1f%% barcodes matched Spatial data; need >=%.1f%%.\n",
               100*match_fraction, 100*MIN_EXACT_BARCODE_MATCH),
       "Inspect unmatched barcode report and object column names; do not force join")
}
a[, HM_MP01 := mp_score[MP_match]]
a <- a[is.finite(HM_MP01)]
if (uniqueN(a$ImageName) != N_EXPECTED_SECTIONS) stop("Section lost after joining MP score")

# Validate sample identity IF metadata ImageName is present, not just barcode.
meta <- obj[[]]
if ("ImageName" %in% names(meta)) {
  key <- match(a$Barcode, rownames(meta))
  if (all(!is.na(key))) {
    original_sec <- as.character(meta$ImageName[key])
    if (any(original_sec != a$ImageName)) {
      example <- which(original_sec != a$ImageName)[1]
      stop("Section-ID mismatch after barcode join. Example axis section: ",
           a$ImageName[example]," Spatial metadata section: ",original_sec[example])
    }
  }
}
rm(obj, meta, mp_score)
gc(verbose = FALSE)

# ---- Association calculations: each section / patient is one replicate ----
rank_partial <- function(se5, mp, distance) {
  ok <- is.finite(se5) & is.finite(mp) & is.finite(distance)
  se5 <- se5[ok]; mp <- mp[ok]; distance <- distance[ok]
  if (length(se5) < MIN_SECTION_SPOTS || uniqueN(distance) < 6L ||
      sd(se5) <= 0 || sd(mp) <= 0) return(NA_real_)
  spline_basis <- splines::ns(distance, df = 3L)
  rs <- residuals(stats::lm(rank(se5, ties.method="average") ~ spline_basis))
  rm <- residuals(stats::lm(rank(mp, ties.method="average") ~ spline_basis))
  if (sd(rs) <= 1e-12 || sd(rm) <= 1e-12) return(NA_real_)
  unname(cor(rs, rm))
}
safe_spearman <- function(x,y,min_n=MIN_SECTION_SPOTS) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < min_n || sd(x[ok]) <= 0 || sd(y[ok]) <= 0) return(NA_real_)
  unname(cor(x[ok], y[ok], method="spearman"))
}

cor_rows <- lapply(split(a, by="ImageName", keep.by=TRUE), function(z) {
  data.table(
    ImageName = z$ImageName[1], PatientID = z$PatientID[1], n_spots = nrow(z),
    rho_SE5_MP01 = safe_spearman(z$SE5,z$HM_MP01),
    rho_SE5_MP01_adjusted = rank_partial(z$SE5,z$HM_MP01,z$Distance),
    rho_SE5_distance = safe_spearman(z$SE5,z$Distance),
    rho_MP01_distance = safe_spearman(z$HM_MP01,z$Distance),
    rho_within_host = safe_spearman(z$SE5[z$Distance < 0],
                                    z$HM_MP01[z$Distance < 0],50L),
    rho_within_lesion = safe_spearman(z$SE5[z$Distance > 0],
                                      z$HM_MP01[z$Distance > 0],50L)
  )
})
sec <- rbindlist(cor_rows)
setorder(sec, ImageName)
if (any(!is.finite(sec$rho_SE5_MP01))) {
  stop("One or more sections have non-evaluable unadjusted correlation")
}

# Patient aggregation is explicit even though frozen axis contains one
# eligible section per patient. Prevent repeated-section pseudoreplication.
pat <- sec[, .(
  n_sections=.N,
  rho_raw=median(rho_SE5_MP01, na.rm=TRUE),
  rho_adjusted=if(all(is.na(rho_SE5_MP01_adjusted))) NA_real_ else
    median(rho_SE5_MP01_adjusted, na.rm=TRUE)), by=PatientID]

signflip_p <- function(v) {
  v <- v[is.finite(v)]
  n <- length(v)
  if (n < 4L || n > 16L) return(NA_real_)
  grid <- as.matrix(expand.grid(rep(list(c(-1,1)),n)))
  xnull <- as.numeric(grid %*% v)/n
  mean(abs(xnull) >= abs(mean(v)) - 1e-12)
}

summ <- data.table(
  n_sections=nrow(sec), n_patients=nrow(pat), n_eligible_spots=nrow(a),
  n_MP_genes_requested=length(mp_genes), n_MP_genes_used=length(valid_genes),
  fraction_exact_barcode_matched=match_fraction,
  median_rho_raw=median(sec$rho_SE5_MP01),
  n_positive_raw=sum(sec$rho_SE5_MP01 > 0),
  median_rho_distance_adjusted=median(sec$rho_SE5_MP01_adjusted, na.rm=TRUE),
  n_positive_distance_adjusted=sum(sec$rho_SE5_MP01_adjusted > 0, na.rm=TRUE),
  exact_signflip_P_raw=signflip_p(pat$rho_raw),
  exact_signflip_P_distance_adjusted=signflip_p(pat$rho_adjusted)
)

# Within-section rank quintiles, host to lesion. MP scores z-standardized
# within section for DISPLAY ONLY; correlations use the exact original score.
a[, distance_band := as.integer(pmin(5L, 1L + floor((frank(Distance,
              ties.method="average") - 1L) / .N * 5L))), by=ImageName]
a[, HM_MP01_z := if(sd(HM_MP01) > 0) as.numeric(scale(HM_MP01)) else NA_real_,
  by=ImageName]
bands <- a[, .(n_spots=.N, SE5_median=median(SE5),
               MP01_z_median=median(HM_MP01_z)), by=.(ImageName, PatientID,
                                                     distance_band)]

# ---- Fixed outputs and QA ----
write_tsv <- function(x, name) {
  data.table::fwrite(x, file.path(OUT_DIR, name), sep="\t", na="NA")
}
write_tsv(a[, .(ImageName, PatientID, Barcode, Distance, SE5, HM_MP01,
                HM_MP01_z, distance_band)],
          "M5_Bio_5_1_spot_plotdata_v1.tsv.gz")
write_tsv(sec, "M5_Bio_5_1_section_correlations_v1.tsv")
write_tsv(pat, "M5_Bio_5_1_patient_correlations_v1.tsv")
write_tsv(bands, "M5_Bio_5_1_distance_profiles_v1.tsv")
write_tsv(summ, "M5_Bio_5_1_summary_v1.tsv")
write_tsv(data.table(Gene=mp_genes, InSpatialAssay=mp_genes %in% all_genes,
                     UsedForScoring=mp_genes %in% valid_genes),
          "M5_Bio_5_1_MP01_gene_coverage_v1.tsv")
write_tsv(a[, .(n_spots=.N, patient=unique(PatientID),
                 min_Distance=min(Distance), max_Distance=max(Distance),
                 min_SE5=min(SE5), max_SE5=max(SE5)),by=ImageName],
          "M5_Bio_5_1_axis_QA_v1.tsv")

# ---- Exploratory plots; not automatically promoted to the main figure ----
plotdat <- rbindlist(list(
  sec[, .(ImageName, PatientID, Correlation=rho_SE5_MP01,
          Model="Unadjusted")],
  sec[, .(ImageName, PatientID, Correlation=rho_SE5_MP01_adjusted,
          Model="Adjusted for spatial position")]
))
plotdat[, Model := factor(Model, levels=c("Unadjusted",
                          "Adjusted for spatial position"))]
p_left <- ggplot(plotdat, aes(Model, Correlation, group=PatientID)) +
  geom_hline(yintercept=0, colour="grey65", linetype="dashed", linewidth=.30) +
  geom_line(colour="grey75", linewidth=.35) +
  geom_point(aes(colour=Model), size=1.8) +
  scale_colour_manual(values=c("Unadjusted"="#C87A32",
    "Adjusted for spatial position"="#3676AC"),guide="none") +
  labs(x=NULL, y="Within-section correlation (rho)",
       title="SE5 – HM_MP01 association") +
  theme_classic(base_size=8,base_family="sans") +
  theme(plot.title=element_text(face="bold",size=8),
        axis.text.x=element_text(size=7),
        plot.margin=margin(4,4,4,4))

bm <- bands[, .(SE5=median(SE5_median), HM_MP01=median(MP01_z_median)),
            by=distance_band]
bml <- melt(bm, id.vars="distance_band",variable.name="Measure",
            value.name="Median")
bml[, Measure := factor(Measure, levels=c("SE5","HM_MP01"),
          labels=c("SE5 proportion","HM_MP01 score (z)"))]
p_right <- ggplot(bml,aes(distance_band,Median,colour=Measure)) +
  geom_line(linewidth=.50) + geom_point(size=1.5) +
  facet_grid(Measure~.,scales="free_y") +
  scale_x_continuous(breaks=1:5,labels=c("Host","2","3","4","Lesion")) +
  scale_colour_manual(values=c("SE5 proportion"="#C87A32",
          "HM_MP01 score (z)"="#3676AC"),guide="none") +
  labs(x="Host-to-lesion quintile",y="Section-equal median",
       title="Spatial gradients") +
  theme_classic(base_size=8,base_family="sans") +
  theme(plot.title=element_text(face="bold",size=8),
        strip.text=element_text(size=7),
        plot.margin=margin(4,4,4,4))

write_figure <- function(path,devopen) {
  devopen(path)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout=grid::grid.layout(1,2,
    widths=grid::unit(c(1.08,1),"null"))))
  print(p_left, vp=grid::viewport(layout.pos.row=1,layout.pos.col=1),newpage=FALSE)
  print(p_right,vp=grid::viewport(layout.pos.row=1,layout.pos.col=2),newpage=FALSE)
  grid::popViewport()
  grDevices::dev.off()
}
figstem <- file.path(OUT_DIR,"M5_Bio_5_1_SE5_HM_MP01_exploratory_v1")
if (capabilities("cairo")) {
  write_figure(paste0(figstem,".pdf"), function(file)
    grDevices::cairo_pdf(file=file,width=7.0,height=3.4,family="Arial"))
} else {
  write_figure(paste0(figstem,".pdf"), function(file)
    grDevices::pdf(file=file,width=7.0,height=3.4,family="sans"))
}
if(requireNamespace("ragg",quietly=TRUE)) {
  write_figure(paste0(figstem,".png"), function(file)
    ragg::agg_png(filename=file,width=178,height=86,units="mm",res=600))
} else {
  write_figure(paste0(figstem,".png"), function(file)
    grDevices::png(filename=file,width=178,height=86,units="mm",res=600))
}
if(requireNamespace("svglite",quietly=TRUE)) {
  write_figure(paste0(figstem,".svg"), function(file)
    svglite::svglite(file=file,width=7.0,height=3.4))
}

report <- c(
  "M5_Bio_5_1 SE5–HM_MP01 TARGETED SPATIAL COUPLING | ANALYSIS v1",
  paste0("Script version: v2. Seed: ", SET_SEED),
  "Exploratory; no NMF refitting or all-MP/all-SE screening.",
  paste0("Axis: ",AXIS_FILE),
  paste0("Frozen MP top-50: ",MP_GENE_FILE),
  paste0("Spatial expression: ",SPATIAL_RDS),
  paste0("HM_MP01 coverage: ",length(valid_genes),"/50 genes"),
  paste0("Exact spot-barcode join: ",fmt(100*match_fraction,1),"%"),
  paste0("Independent patients: ",nrow(pat),"; sections: ",nrow(sec),
         "; spots: ",nrow(a)),
  paste0("Raw rho median: ",fmt(summ$median_rho_raw),"; positive ",
         summ$n_positive_raw,"/",nrow(sec),"; two-sided exact patient signflip P=",
         fmt(summ$exact_signflip_P_raw,5)),
  paste0("Spatial-position adjusted rho median: ",
         fmt(summ$median_rho_distance_adjusted),"; positive ",
         summ$n_positive_distance_adjusted,"/",nrow(sec),
         "; two-sided exact patient signflip P=",
         fmt(summ$exact_signflip_P_distance_adjusted,5)),
  "Adjustment is a within-section partial rank correlation using ns(distance,df=3).",
  "MP score uses gene-wide z-normalization across all original sections,",
  "rather than re-normalizing only these six HM sections.",
  "Interpretation: same-assay correlation; shared lineage and spatial",
  "autocorrelation may contribute. Does NOT prove CAF drives SE5 formation.",
  "Statistical replication is at patient level; spot-level P values are not used."
)
writeLines(report,file.path(OUT_DIR,"M5_Bio_5_1_report_v1.txt"))
cat(paste(report,collapse="\n"),"\n")
cat("Done. All results:",OUT_DIR,"\n")
