#!/usr/bin/env Rscript
# M5_Bio_5_1_SE5_HM_MP01_spatial_coupling_v1.R
# Targeted exploratory cross-branch anchoring, not an SE-by-MP screen.
# Frozen analysis objects only: SE5 (SE-only spot fraction), frozen HM_MP01
# spot score, and independently constructed GSE272362 host-to-lesion axis.
# NO NMF, no refitting or selection of metaprograms.
# Primary biological units: unique patients, if patient labels are available;
# otherwise section-level descriptive results without inferential P-values.
#
# Prepare three existing spot-level tables (TSV/TSV.GZ/CSV) whose join keys
# are section+barcode (or spot_key). They can reside in different folders.
#   SE5_FILE: SE5 spot-level SE-only proportion.
#   MP_FILE:  frozen HM_MP01 *spot-level* score, not MP-ORA/fGES summary.
#   AXIS_FILE: independently defined SignedHostLesionDistance; optional CC.
# All tables must refer to the SAME GSE272362 Visium spots.
# Modify the paths in this block, then source() this script in local R.
# If paths are left blank, the script writes an inventory of candidate files
# and exits before any analysis, avoiding incorrect automatic matches.

PROJECT_ROOT <- "/Users/kai/BaiduSyncdisk/SE_metastasis"
SE5_FILE  <- ""  # e.g. '/.../existing_SE_only_spot_scores.tsv.gz'
MP_FILE   <- ""  # e.g. '/.../existing_HM_MP01_spot_scores.tsv.gz'
AXIS_FILE <- ""  # e.g. '/.../existing_host_lesion_spot_axis.tsv.gz'
OUT_DIR <- file.path(PROJECT_ROOT, "results", "01_panCancer_LM",
                     "M5_Bio_5_1_SE5_HM_MP01_spatial_coupling_v1")
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)

# Assay design. No spot-level significance tests. Within-section descriptive
# correlations, and a sign-flip test across independent PATIENTS if known.
MIN_JOINED_SPOTS <- 80L
MIN_SECTION_RECOVERY <- 0.60
MIN_CC_SPOTS <- 25L
EXPECTED_ELIGIBLE_SECTIONS <- 6L

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(readr)
  library(tidyr)
})

log_lines <- character()
note <- function(...) {
  s <- paste0(...)
  message(s)
  log_lines <<- c(log_lines, s)
}

# ---------------------------------------------------------------
# Discovery-only mode (never infer the identity of crucial input tables).
# ---------------------------------------------------------------
run_analysis <- function() {

if (any(!nzchar(c(SE5_FILE, MP_FILE, AXIS_FILE)))) {
  search_roots <- c(file.path(PROJECT_ROOT, "results"),
                    file.path(PROJECT_ROOT, "data", "standardized"),
                    file.path(PROJECT_ROOT, "scripts"))
  search_roots <- search_roots[dir.exists(search_roots)]
  hits <- unlist(lapply(search_roots, function(root) {
    list.files(root, recursive=TRUE, full.names=TRUE,
               pattern="(\\.tsv(\\.gz)?$|\\.csv(\\.gz)?$|\\.rds$|\\.R$)",
               ignore.case=TRUE)
  }), use.names=FALSE)
  hits <- hits[grepl("GSE272362|M5_2_3|M5_Bio|MP_fGES|T12_final_MP|SE_host_lesion|host_lesion",
                     hits, ignore.case=TRUE)]
  inv <- data.frame(file=hits, basename=basename(hits),
                    size_MB=round(file.info(hits)$size/1024^2, 2))
  write_tsv(inv, file.path(OUT_DIR, "M5_Bio_5_1_candidate_input_inventory_v1.tsv"))
  note("AUDIT ONLY: supply SE5_FILE, MP_FILE, AXIS_FILE using frozen files.")
  note("Candidate inventory: ", file.path(OUT_DIR, "M5_Bio_5_1_candidate_input_inventory_v1.tsv"))
  note("Use the M5_2_3 host-to-lesion SPOT table and the spot-level MP score from M5_Bio_3_3B; ",
       "a section-level MP-fGES association table is NOT suitable.")
  writeLines(log_lines, file.path(OUT_DIR, "M5_Bio_5_1_input_status_v1.txt"))
  return(invisible(NULL))
}

for (f in c(SE5_FILE, MP_FILE, AXIS_FILE)) {
  if (!file.exists(f)) stop("Missing input: ", f)
}

read_tab <- function(f) {
  if (grepl("\\.csv(\\.gz)?$", f, ignore.case=TRUE))
    return(as.data.frame(readr::read_csv(f, show_col_types=FALSE,
                                         name_repair="minimal")))
  if (grepl("\\.tsv(\\.gz)?$", f, ignore.case=TRUE))
    return(as.data.frame(readr::read_tsv(f, show_col_types=FALSE,
                                         name_repair="minimal")))
  stop("Input tables must be TSV[.gz] or CSV[.gz]: ", f)
}

# Explicit aliases are limited to common conventions. Missing/ambiguous
# columns cause a stop, not guessing from positional numeric columns.
get_col <- function(d, aliases, label, optional=FALSE) {
  idx <- which(tolower(names(d)) %in% tolower(aliases))
  if (!length(idx)) {
    if (optional) return(NULL)
    stop(label, ": expected one of {", paste(aliases, collapse=", "), "}; found {",
         paste(names(d), collapse=", "), "}")
  }
  if (length(idx) > 1L) stop("Ambiguous ",label,": ",paste(names(d)[idx],collapse=", "))
  names(d)[idx]
}

standardize_keys <- function(d, label) {
  spot_col <- get_col(d, c("barcode", "spot_barcode", "local_barcode",
                           "spot", "cell_id", "spot_id"), paste0(label," barcode"),TRUE)
  sect_col <- get_col(d, c("section", "section_id", "sample", "sample_id",
                           "sampleid", "orig.ident", "orig_ident", "slide_id",
                           "slice", "slice_id"), paste0(label," section"),TRUE)
  composite_col <- get_col(d, c("compositebarcode","composite_barcode",
                                "spot_key", "section_spot"),
                           paste0(label," composite ID"), TRUE)
  if (is.null(spot_col) && is.null(composite_col))
    stop(label, ": cannot identify spot barcode key")
  if (is.null(sect_col) && is.null(composite_col))
    stop(label, ": cannot identify section key")
  if (!is.null(spot_col) && !is.null(sect_col)) {
    d$section <- as.character(d[[sect_col]])
    d$barcode <- as.character(d[[spot_col]])
  } else {
    key <- as.character(d[[composite_col]])
    delim <- if (all(grepl("~", key, fixed=TRUE))) "~" else
      if (all(grepl("\\|", key))) "|" else NULL
    if (is.null(delim)) stop(label, ": composite key must use ~ or |")
    d$section <- sub(paste0("\\",delim,".*$"), "", key)
    d$barcode <- sub(paste0("^.*\\",delim), "", key)
  }
  if (anyNA(d$section) || anyNA(d$barcode) ||
      any(!nzchar(d$section)) || any(!nzchar(d$barcode)))
    stop(label, ": missing section/barcode")
  d$join_key <- paste(d$section, d$barcode, sep="~")
  if (anyDuplicated(d$join_key))
    stop(label, ": duplicate section+barcode keys; first: ",
         d$join_key[anyDuplicated(d$join_key)])
  d
}

se <- standardize_keys(read_tab(SE5_FILE), "SE5")
mp <- standardize_keys(read_tab(MP_FILE), "MP")
ax <- standardize_keys(read_tab(AXIS_FILE), "Axis")

se_val <- get_col(se, c("SE5_SEonly", "SE5_se_only", "SE5_SE_only",
                        "SE5_fraction_SEonly", "SE5_prop", "SE5_proportion",
                        "SE5", "SE5_abundance"), "SE5 SE-only fraction")
mp_val <- get_col(mp, c("HM_MP01_score", "HM_MP01", "MP_HM01",
                        "HM_MP01_mp_score", "score_HM_MP01"), "Frozen HM_MP01 score")
ax_val <- get_col(ax, c("SignedHostLesionDistance", "signed_host_lesion_distance",
                        "signed_distance", "host_lesion_signed_distance",
                        "d_host_minus_d_tumor"), "Independent spatial distance")
patient_cols <- c("patient_id", "PatientID", "patient", "Patient", "pt_id", "Pt")
cc_cols <- c("CompositionCluster", "composition_cluster", "CC", "CC_label",
             "published_CC", "K10_cluster", "K10_context")
patient_val <- get_col(ax, patient_cols, "patient", TRUE)
if (is.null(patient_val)) patient_val_se <- get_col(se, patient_cols, "patient", TRUE)
cc_val <- get_col(ax, cc_cols, "CC", TRUE)
if (is.null(cc_val)) cc_val_se <- get_col(se, cc_cols, "CC", TRUE)

clean_numeric <- function(x, label) {
  z <- suppressWarnings(as.numeric(x))
  if (!any(is.finite(z))) stop("No numeric finite values in ", label)
  z
}
se2 <- data.frame(join_key=se$join_key, section=se$section,
                  barcode=se$barcode,
                  SE5=clean_numeric(se[[se_val]], "SE5"))
mp2 <- data.frame(join_key=mp$join_key,
                  HM_MP01=clean_numeric(mp[[mp_val]], "HM_MP01"))
ax2 <- data.frame(join_key=ax$join_key,
                  distance=clean_numeric(ax[[ax_val]], "distance"))
if (!is.null(patient_val)) ax2$patient <- as.character(ax[[patient_val]])
else if (exists("patient_val_se") && !is.null(patient_val_se))
  se2$patient <- as.character(se[[patient_val_se]])
if (!is.null(cc_val)) ax2$CC <- as.character(ax[[cc_val]])
else if (exists("cc_val_se") && !is.null(cc_val_se))
  se2$CC <- as.character(se[[cc_val_se]])

spot <- se2 %>% inner_join(mp2, by="join_key", relationship="one-to-one") %>%
  inner_join(ax2, by="join_key", relationship="one-to-one")
spot <- spot[is.finite(spot$SE5) & is.finite(spot$HM_MP01) &
               is.finite(spot$distance), , drop=FALSE]
if (!nrow(spot)) stop("Zero matched finite spots. Check IDs and sample naming.")
if (any(spot$SE5 < -1e-8 | spot$SE5 > 1 + 1e-8))
  stop("SE5 is not a valid [0,1] fraction. Confirm SE-only composition.")
if (any(grepl("^PT|_PT", spot$section, ignore.case=TRUE)))
  note("WARNING: some section labels look like primary samples. Confirm HM-only input.")

qa_input <- data.frame(table=c("SE5", "HM_MP01", "AXIS", "JOINED"),
                       n_spots=c(nrow(se),nrow(mp),nrow(ax),nrow(spot)),
                       n_sections=c(length(unique(se$section)),length(unique(mp$section)),
                                    length(unique(ax$section)),length(unique(spot$section))))
readr::write_tsv(qa_input, file.path(OUT_DIR,"M5_Bio_5_1_input_QA_v1.tsv"))
recovery <- nrow(spot)/min(nrow(se),nrow(mp),nrow(ax))
if (recovery < MIN_SECTION_RECOVERY)
  stop("Low joined-spot coverage relative to smallest input: ", round(recovery,3),
       "; inspect ID keys before interpreting results.")

# No unselected HM sections are silently included: the independent axis must
# be the frozen 6-section boundary-eligible output.
sections <- unique(spot$section)
if (length(sections) != EXPECTED_ELIGIBLE_SECTIONS)
  stop("Expected exactly ",EXPECTED_ELIGIBLE_SECTIONS,
       " M5 boundary-eligible HM sections, got ",length(sections),": ",
       paste(sections,collapse=", "),
       ". Restrict AXIS_FILE to the frozen eligible sections; do not select by SE/MP values.")
if (any(table(spot$section) < MIN_JOINED_SPOTS))
  stop("Some sections have <",MIN_JOINED_SPOTS," matched spots: ",
       paste(names(which(table(spot$section)<MIN_JOINED_SPOTS)),collapse=", "))

# Approximate rank partial correlation conditional on a non-linear coordinate.
# We rank each response within a section, residualize with natural cubic
# splines of the independent coordinate, then Pearson-correlate residuals.
# This is a PARTIAL RANK correlation, not a causal effect estimate.
partial_rank_rho <- function(x,y,d) {
  ok <- is.finite(x)&is.finite(y)&is.finite(d)
  x<-x[ok]; y<-y[ok]; d<-d[ok]
  if (length(x)<80L || length(unique(d))<5L || sd(x)==0 || sd(y)==0)
    return(NA_real_)
  f <- splines::ns(d, df=min(3L,length(unique(d))-2L))
  a <- residuals(lm(rank(x,ties.method="average") ~ f))
  b <- residuals(lm(rank(y,ties.method="average") ~ f))
  if (sd(a)<1e-12||sd(b)<1e-12) return(NA_real_)
  unname(stats::cor(a,b,method="pearson"))
}

one_sec <- function(d) {
  if (sd(d$SE5)==0||sd(d$HM_MP01)==0)
    return(data.frame(n_spots=nrow(d),rho_raw=NA_real_,
                      rho_distance_adjusted=NA_real_,
                      rho_SE5_distance=NA_real_,rho_MP_distance=NA_real_))
  data.frame(
    n_spots=nrow(d),
    rho_raw=unname(cor(d$SE5,d$HM_MP01,method="spearman")),
    rho_distance_adjusted=partial_rank_rho(d$SE5,d$HM_MP01,d$distance),
    rho_SE5_distance=unname(cor(d$SE5,d$distance,method="spearman")),
    rho_MP_distance=unname(cor(d$HM_MP01,d$distance,method="spearman"))
  )
}
sec <- bind_rows(lapply(split(spot,spot$section),function(z) {
  cbind(section=z$section[1], one_sec(z))
}))
if ("patient"%in%names(spot)) {
  pat_by_sec <- spot %>% group_by(section) %>%
    summarise(patient_count=n_distinct(patient),
              patient=first(patient),.groups="drop")
  if (any(pat_by_sec$patient_count!=1))
    stop("A section maps to multiple patient labels")
  sec <- left_join(sec,pat_by_sec[,c("section","patient")],by="section")
}

# Descriptive spatial bands (quantiles within each section to balance spot n).
spot <- spot %>% group_by(section) %>% mutate(
  distance_band=pmin(5L,as.integer(floor((rank(distance,ties.method="average")-1)/n()*5)+1L)),
  MP_z=ifelse(sd(HM_MP01)>0,as.numeric(scale(HM_MP01)),NA_real_)
) %>% ungroup()
bands <- spot %>% group_by(section,distance_band) %>% summarise(
  n_spots=n(), SE5_median=median(SE5,na.rm=TRUE),
  HM_MP01_z_median=median(MP_z,na.rm=TRUE),.groups="drop")
# Compute within-CC association only if verified published CC labels exist.
cc_summary <- data.frame()
if ("CC"%in%names(spot)) {
  spot$CC_clean <- toupper(gsub("[^A-Za-z0-9]", "", spot$CC))
  target <- c("CC6","CC8","CC7")
  cc_summary <- spot %>% filter(CC_clean%in%target) %>%
    group_by(section,CC=CC_clean) %>% group_modify(function(z,key) {
      data.frame(n_spots=nrow(z),
        rho_within_CC=if(nrow(z)>=MIN_CC_SPOTS && sd(z$SE5)>0 && sd(z$HM_MP01)>0)
          unname(cor(z$SE5,z$HM_MP01,method="spearman")) else NA_real_,
        SE5_median=median(z$SE5,na.rm=TRUE),
        HM_MP01_z_median=median(z$MP_z,na.rm=TRUE))
    }) %>% ungroup()
}

# Sign-flip test across independent patients; statistic is mean of paired
# observed patient-level correlations. Use descriptive-only if no IDs.
exact_signflip <- function(v) {
  v <- v[is.finite(v)]; n<-length(v)
  if(n<4L||n>16L) return(NA_real_)
  # deterministic all 2^n sign configurations
  perms <- expand.grid(rep(list(c(-1,1)),n))
  perm_means <- as.vector(as.matrix(perms)%*%v)/n
  mean(abs(perm_means)>=abs(mean(v))-1e-12)
}

if ("patient"%in%names(sec) && all(!is.na(sec$patient)) &&
    all(nzchar(sec$patient)) && !any(grepl("UNKNOWN",sec$patient,ignore.case=TRUE))) {
  patient <- sec %>% group_by(patient) %>% summarise(
    n_sections=n(),rho_raw=median(rho_raw,na.rm=TRUE),
    rho_distance_adjusted=median(rho_distance_adjusted,na.rm=TRUE),
    .groups="drop")
  inference_unit <- "patient"
} else {
  patient <- data.frame()
  inference_unit <- "section (descriptive only; patient metadata missing)"
}

p_raw <- if(nrow(patient)) exact_signflip(patient$rho_raw) else NA_real_
p_adj <- if(nrow(patient)) exact_signflip(patient$rho_distance_adjusted) else NA_real_
analysis_summary <- data.frame(
  inference_unit=inference_unit,
  n_sections=nrow(sec),
  n_patients=if(nrow(patient))nrow(patient) else NA_integer_,
  median_section_rho_raw=median(sec$rho_raw,na.rm=TRUE),
  n_positive_raw=sum(sec$rho_raw>0,na.rm=TRUE),
  median_section_rho_adjusted=median(sec$rho_distance_adjusted,na.rm=TRUE),
  n_positive_adjusted=sum(sec$rho_distance_adjusted>0,na.rm=TRUE),
  patient_signflip_P_raw=p_raw,
  patient_signflip_P_adjusted=p_adj
)
readr::write_tsv(spot, file.path(OUT_DIR,"M5_Bio_5_1_merged_spot_plotdata_v1.tsv.gz"))
readr::write_tsv(sec, file.path(OUT_DIR,"M5_Bio_5_1_section_correlations_v1.tsv"))
readr::write_tsv(bands, file.path(OUT_DIR,"M5_Bio_5_1_host_lesion_profiles_v1.tsv"))
readr::write_tsv(analysis_summary, file.path(OUT_DIR,"M5_Bio_5_1_summary_v1.tsv"))
if(nrow(patient)) readr::write_tsv(patient,file.path(OUT_DIR,"M5_Bio_5_1_patient_correlations_v1.tsv"))
if(nrow(cc_summary)) readr::write_tsv(cc_summary,file.path(OUT_DIR,"M5_Bio_5_1_published_CC_v1.tsv"))

pA <- sec %>% select(section,rho_raw,rho_distance_adjusted) %>%
  pivot_longer(cols=c(rho_raw,rho_distance_adjusted),
               names_to="metric",values_to="rho") %>%
  mutate(metric=factor(metric,c("rho_raw","rho_distance_adjusted"),
                       c("Unadjusted", "Distance-adjusted"))) %>%
  ggplot(aes(metric,rho,group=section))+
  geom_hline(yintercept=0, linetype="dashed",colour="grey60")+
  geom_line(colour="grey65",linewidth=.30,na.rm=TRUE)+
  geom_point(aes(color=metric),size=2.15,na.rm=TRUE)+
  scale_color_manual(values=c("Unadjusted"="#C87A32","Distance-adjusted"="#3676AC"),guide="none")+
  labs(x=NULL,y="Within-section rank correlation",title="SE5–HM_MP01 spatial association")+
  theme_classic(base_family="Arial",base_size=8)+
  theme(plot.title=element_text(face="bold",size=8),axis.text.x=element_text(size=7))

pB <- bands %>% group_by(distance_band) %>% summarise(
  SE5=median(SE5_median,na.rm=TRUE),
  MP=median(HM_MP01_z_median,na.rm=TRUE),.groups="drop") %>%
  pivot_longer(cols=c("SE5","MP"),names_to="measure",values_to="value") %>%
  ggplot(aes(distance_band,value,group=measure,color=measure))+
  geom_line(linewidth=.45)+geom_point(size=1.6)+
  facet_wrap(~measure,ncol=1,scales="free_y")+
  scale_x_continuous(breaks=1:5,labels=c("Host","2","3","4","Lesion"))+
  scale_color_manual(values=c("SE5"="#C87A32","MP"="#3676AC"),guide="none")+
  labs(title="Host-to-lesion spatial profiles",x=NULL,y="Median across sections")+
  theme_classic(base_family="Arial",base_size=8)+
  theme(plot.title=element_text(face="bold",size=8))

# One-page two-panel visualization. PDF supports native vector text.
# Base grid layout keeps script dependencies small.
save_pair <- function(file, dev_fun) {
  dev_fun(file)
  grid::grid.newpage()
  lay <- grid::grid.layout(nrow=1,ncol=2,widths=grid::unit(c(.52,.48),"null"))
  grid::pushViewport(grid::viewport(layout=lay))
  print(pA,vp=grid::viewport(layout.pos.row=1,layout.pos.col=1),newpage=FALSE)
  print(pB,vp=grid::viewport(layout.pos.row=1,layout.pos.col=2),newpage=FALSE)
  grid::popViewport()
  grDevices::dev.off()
}
fig <- file.path(OUT_DIR,"M5_Bio_5_1_SE5_HM_MP01_coupling_v1")
if(capabilities("cairo")) {
  save_pair(paste0(fig,".pdf"),function(file)
    grDevices::cairo_pdf(file=file,width=6.3,height=2.8,family="Arial"))
} else {
  save_pair(paste0(fig,".pdf"),function(file)
    grDevices::pdf(file=file,width=6.3,height=2.8,family="sans"))
}
if(requireNamespace("ragg",quietly=TRUE)) {
  save_pair(paste0(fig,".png"),function(file)
    ragg::agg_png(filename=file,width=160,height=71,units="mm",res=600))
} else {
  save_pair(paste0(fig,".png"),function(file)
    grDevices::png(filename=file,width=160,height=71,units="mm",res=600))
}
if(requireNamespace("svglite",quietly=TRUE)) {
  save_pair(paste0(fig,".svg"),function(file)
    svglite::svglite(file=file,width=6.3,height=2.8))
} else if(capabilities("cairo")) {
  save_pair(paste0(fig,".svg"),function(file)
    grDevices::svg(filename=file,width=6.3,height=2.8))
} else note("SVG skipped: install svglite")

note("EXPLORATORY RESULT | M5 SE5–HM_MP01 | six HM boundary sections")
note("Sections: ",paste(sec$section,collapse=", "))
note("SE5 input: ",SE5_FILE)
note("MP input: ",MP_FILE)
note("Independent axis: ",AXIS_FILE)
note("Joint spot recovery: ",round(recovery*100,1),"% relative to smallest input table")
note("Median section rho raw: ",round(analysis_summary$median_section_rho_raw,3),
     " (positive ",analysis_summary$n_positive_raw,"/",nrow(sec),")")
note("Median section rho distance-adjusted: ",
     round(analysis_summary$median_section_rho_adjusted,3),
     " (positive ",analysis_summary$n_positive_adjusted,"/",nrow(sec),")")
note("Patient-level exact sign-flip P raw/adjusted: ",
     signif(p_raw,3)," / ",signif(p_adj,3),
     " (NA if patient IDs unavailable/insufficient)")
note("CAUTION: spot correlations are descriptive; correlated measurements",
     " and shared expression do not establish causality or independent validation.")
note("CAUTION: HM_MP01 score is derived from the same ST assay as SE5;")
note(" distance adjustment addresses one geometry confounder only.")
writeLines(log_lines,file.path(OUT_DIR,"M5_Bio_5_1_report_v1.txt"))
message("Done. Outputs in: ",OUT_DIR)

}

run_analysis()
