# ==============================================================================
# M7_3A_PDAC_tumour_boundary_reconstruction_pilot_v1.R
# VERSION: v1.0
# Pilot: Pt-4A Primary / Pt-4B LiM / Pt-4C LuM / Pt-4D PerM
#
# Goal:
#   computationally reconstruct tumour bed -> tumour edge/intermediate/core and
#   juxta/peri bands before any SE5/SE7 spatial analysis.
#
# Important:
#   Pei et al. Nature 2025 used expert H&E pathology annotation to define
#   neoplastic/non-neoplastic spots, then defined:
#     tumour edge = tumour layers 1-2
#     tumour intermediate = tumour layers 3-4
#     tumour core = >4 layers
#     juxta = outside layers 1-2
#     peri = distal to juxta
#
#   Full barcode-level pathology labels are not public. This script therefore
#   builds a COMPUTATIONAL SURROGATE tumour mask from PDAC malignant-lineage
#   markers plus Visium spatial continuity. It MUST be reviewed on H&E before
#   batch use and must not be called the original pathology annotation.
#
# Version rule:
#   only the R script carries _v1/_v2...; output names do not.
# ==============================================================================

VERSION <- "M7_3A_PDAC_tumour_boundary_reconstruction_pilot_v1.0"
cat("Running", VERSION, "\n")

args_all <- commandArgs(trailingOnly = FALSE)
fa <- grep("^--file=", args_all, value = TRUE)
if (length(fa) == 1L) {
  this_file <- sub("^--file=", "", fa)
  tryCatch(parse(file = this_file),
           error = function(e) stop("Self-parse failed: ", conditionMessage(e)))
}

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 0. Paths / settings
# ------------------------------------------------------------------------------

PILOT_PATIENT <- "Pt-4"
PILOT_SAMPLES <- c("Pt-4A", "Pt-4B", "Pt-4C", "Pt-4D")

source_root <- "./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025"
raw_dir <- file.path(source_root, "GSE274557_RAW")

std_dir <- "./SE_metastasis/data/standardized/03_MultiOrgan/PDAC_Nature2025"
manifest_file <- file.path(std_dir, "M7_0b_sample_design_annotation.tsv")

results_root <- "./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025"
out_dir <- file.path(results_root, "M7_3A_tumour_boundary_pilot")
extract_root <- file.path(out_dir, "spatial_extracted")
plot_dir <- file.path(out_dir, "plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(extract_root, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# Nature-anchored malignant marker union.
# Seven genes below are from the eight cross-site core basal genes reported by
# Pei et al.; SLC2A1 is intentionally omitted because it is broadly hypoxia
# responsive. Classical/epithelial PDAC markers are added so that the tumour
# mask does not preferentially detect basal tumour only.
PDAC_TUMOUR_MARKERS <- unique(c(
  "S100A2","FSCN1","FAM83A","KRT6A","C16orf74","KRT17","KRT16",
  "GATA6","TFF1","TFF2","CLDN18","MUC1","KRT19","KRT7",
  "MSLN","CEACAM6","EPCAM"
))

MIN_DETECTED_MARKERS <- 2L
MIN_TUMOUR_COMPONENT_SPOTS <- 12L
FILL_IF_TUMOUR_NEIGHBOURS_GE <- 4L
N_HOLE_FILL_ITER <- 2L

TUMOUR_EDGE_MAX_LAYER <- 2L
TUMOUR_INTERMEDIATE_MAX_LAYER <- 4L
JUXTA_MAX_OUTSIDE_LAYER <- 2L
PERI_MAX_OUTSIDE_LAYER <- 4L

# ------------------------------------------------------------------------------
# 1. Packages
# ------------------------------------------------------------------------------

required <- c("data.table","Matrix","Seurat","ggplot2","jsonlite","png")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) stop("Missing package(s): ", paste(missing, collapse=", "))

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------------------------

safe_write <- function(x, path) {
  dt <- copy(as.data.table(x))
  cc <- names(dt)[vapply(dt, is.character, logical(1))]
  for (z in cc) set(dt, j=z, value=gsub("[\t\r\n]+"," ",dt[[z]], perl=TRUE))
  fwrite(dt, path, sep="\t", quote=FALSE, na="NA")
}

norm_key <- function(x) toupper(gsub("[^A-Z0-9]","",as.character(x)))

locate_file <- function(candidates, gsm, sample_label, suffix) {
  target <- paste0(gsm, "_", sample_label, suffix)
  hit <- candidates[basename(candidates) == target]
  if (length(hit) == 1L) return(hit)
  hit <- candidates[norm_key(basename(candidates)) == norm_key(target)]
  if (length(hit) != 1L) stop("Cannot uniquely locate ", target)
  hit
}

read_positions <- function(path) {
  if (basename(path) == "tissue_positions_list.csv") {
    x <- fread(path, header=FALSE)
    if (ncol(x) < 6L) stop("Bad legacy tissue_positions file")
    x <- x[,1:6]
    setnames(x,c("Barcode","InTissue","ArrayRow","ArrayCol","PixelRow","PixelCol"))
  } else {
    x <- fread(path)
    req <- c("barcode","in_tissue","array_row","array_col",
             "pxl_row_in_fullres","pxl_col_in_fullres")
    if (!all(req %in% names(x))) stop("Bad tissue_positions.csv")
    x <- x[,..req]
    setnames(x,req,c("Barcode","InTissue","ArrayRow","ArrayCol","PixelRow","PixelCol"))
  }
  x
}

# Exact six-neighbour 10x Visium hex-grid adjacency.
build_neighbors <- function(r, c) {
  n <- length(r)
  keys <- paste(r,c,sep="_")
  lookup <- seq_len(n); names(lookup) <- keys
  off <- rbind(c(0,-2),c(0,2),c(-1,-1),c(-1,1),c(1,-1),c(1,1))
  lapply(seq_len(n), function(i) {
    kk <- paste(r[i]+off[,1], c[i]+off[,2], sep="_")
    z <- unname(lookup[kk])
    as.integer(z[!is.na(z)])
  })
}

neighbor_mean <- function(x, nb) {
  vapply(seq_along(x), function(i) mean(c(x[i],x[nb[[i]]]),na.rm=TRUE), numeric(1))
}

count_true_neighbors <- function(mask, nb) {
  vapply(nb, function(z) if(length(z)) sum(mask[z],na.rm=TRUE) else 0L, integer(1))
}

component_ids <- function(mask, nb) {
  n <- length(mask); cid <- rep(NA_integer_,n); visited <- rep(FALSE,n); k <- 0L
  for (s in which(mask)) {
    if (visited[s]) next
    k <- k+1L; q <- integer(n); head <- 1L; tail <- 1L; q[1] <- s
    visited[s] <- TRUE; cid[s] <- k
    while(head <= tail) {
      v <- q[head]; head <- head+1L
      zz <- nb[[v]]
      zz <- zz[mask[zz] & !visited[zz]]
      if(length(zz)) for(u in zz) {
        visited[u] <- TRUE; cid[u] <- k
        tail <- tail+1L; q[tail] <- u
      }
    }
  }
  cid
}

remove_small <- function(mask, nb, min_n) {
  cid <- component_ids(mask,nb)
  tb <- table(cid,useNA="no")
  keep <- as.integer(names(tb[tb >= min_n]))
  if (!length(keep)) return(rep(FALSE,length(mask)))
  mask & !is.na(cid) & cid %in% keep
}

graph_distance <- function(sources, nb) {
  n <- length(nb); d <- rep(Inf,n)
  sources <- unique(sources)
  if (!length(sources)) return(d)
  q <- integer(n); q[seq_along(sources)] <- sources
  head <- 1L; tail <- length(sources); d[sources] <- 0
  while(head <= tail) {
    v <- q[head]; head <- head+1L
    for(u in nb[[v]]) if(d[v]+1 < d[u]) {
      d[u] <- d[v]+1
      tail <- tail+1L; q[tail] <- u
    }
  }
  d
}

marker_score <- function(normdata, markers) {
  present <- intersect(markers,rownames(normdata))
  if(length(present) < 8L) stop("Too few tumour markers present: ",length(present))
  x <- as.matrix(normdata[present,,drop=FALSE])
  z <- t(apply(x,1,function(v) {
    s <- sd(v)
    if(!is.finite(s) || s==0) return(rep(0,length(v)))
    pmax(-3,pmin(3,(v-mean(v))/s))
  }))
  list(score=colMeans(z), markers=present)
}

read_hires <- function(files) {
  imf <- files[basename(files)=="tissue_hires_image.png"]
  jsf <- files[basename(files)=="scalefactors_json.json"]
  if(length(imf)!=1L || length(jsf)!=1L) return(NULL)
  list(
    image=png::readPNG(imf),
    scale=as.numeric(jsonlite::fromJSON(jsf)$tissue_hires_scalef)
  )
}

# ------------------------------------------------------------------------------
# 3. Pilot manifest
# ------------------------------------------------------------------------------

manifest <- fread(manifest_file,na.strings=c("NA",""))
pm <- manifest[SampleLabel %in% PILOT_SAMPLES]
if(nrow(pm)!=4L) stop("Expected four Pt-4 pilot sections")
if(uniqueN(pm$PatientID)!=1L || unique(pm$PatientID)!=PILOT_PATIENT)
  stop("Pilot samples are not all Pt-4")
if(!setequal(pm$Site,c("Primary","LiM","LuM","PerM")))
  stop("Pt-4 pilot does not cover four required sites")
pm[, ord:=match(SampleLabel,PILOT_SAMPLES)]
setorder(pm,ord)

h5s <- list.files(raw_dir,pattern="_filtered_feature_bc_matrix\\.h5$",
                  full.names=TRUE,recursive=FALSE)
sps <- list.files(raw_dir,pattern="_spatial\\.tar\\.gz$",
                  full.names=TRUE,recursive=FALSE)

all_ann <- list(); all_qc <- list(); all_markers <- list(); all_plots <- list()

# ------------------------------------------------------------------------------
# 4. Four matched sections
# ------------------------------------------------------------------------------

for(i in seq_len(nrow(pm))) {
  info <- pm[i]
  smp <- as.character(info$SampleLabel)
  gsm <- as.character(info$GSM)
  site <- as.character(info$Site)
  cat("\n[",i,"/4] ",smp," | ",site,"\n",sep="")

  h5 <- locate_file(h5s,gsm,smp,"_filtered_feature_bc_matrix.h5")
  spa <- locate_file(sps,gsm,smp,"_spatial.tar.gz")

  exdir <- file.path(extract_root,smp)
  dir.create(exdir,recursive=TRUE,showWarnings=FALSE)
  if(!length(list.files(exdir,recursive=TRUE)))
    utils::untar(spa,exdir=exdir)

  files <- list.files(exdir,recursive=TRUE,full.names=TRUE,include.dirs=FALSE)
  posf <- files[basename(files) %in% c("tissue_positions_list.csv","tissue_positions.csv")]
  if(length(posf)!=1L) stop("Expected one positions file for ",smp)
  ca <- read_positions(posf)

  counts <- Seurat::Read10X_h5(h5,use.names=TRUE,unique.features=TRUE)
  if(is.list(counts) && !inherits(counts,"Matrix")) {
    if("Gene Expression" %in% names(counts)) counts <- counts[["Gene Expression"]]
    else if(length(counts)==1L) counts <- counts[[1]]
    else stop("Multiple assays in ",smp)
  }
  if(!inherits(counts,"Matrix")) counts <- Matrix::Matrix(counts,sparse=TRUE)

  if(length(setdiff(colnames(counts),ca$Barcode))) stop("Missing coordinates in ",smp)
  ca <- ca[match(colnames(counts),Barcode)]
  if(!identical(ca$Barcode,colnames(counts))) stop("Coordinate mismatch in ",smp)

  keep <- ca$InTissue==1
  counts <- counts[,keep,drop=FALSE]
  ca <- ca[keep]

  norm <- Seurat::NormalizeData(
    counts,normalization.method="LogNormalize",scale.factor=10000,verbose=FALSE
  )

  ms <- marker_score(norm,PDAC_TUMOUR_MARKERS)
  score_raw <- ms$score
  markers_present <- ms$markers
  ndet <- Matrix::colSums(counts[markers_present,,drop=FALSE] > 0)

  nb <- build_neighbors(ca$ArrayRow,ca$ArrayCol)
  degree <- lengths(nb)
  score_sm <- neighbor_mean(score_raw,nb)

  set.seed(20260909)
  km <- kmeans(score_sm,centers=2,nstart=50,iter.max=100)
  cen <- as.numeric(km$centers)
  hi <- which.max(cen); lo <- which.min(cen)
  threshold <- mean(c(cen[lo],cen[hi]))

  seed <- (km$cluster==hi) & (ndet >= MIN_DETECTED_MARKERS)
  tumour <- remove_small(seed,nb,MIN_TUMOUR_COMPONENT_SPOTS)

  for(iter in seq_len(N_HOLE_FILL_ITER)) {
    nt <- count_true_neighbors(tumour,nb)
    add <- !tumour & nt>=FILL_IF_TUMOUR_NEIGHBOURS_GE & score_sm>=threshold
    if(!any(add)) break
    tumour[add] <- TRUE
  }
  tumour <- remove_small(tumour,nb,MIN_TUMOUR_COMPONENT_SPOTS)

  nt <- count_true_neighbors(tumour,nb)
  boundary <- tumour & nt < degree
  d <- graph_distance(which(boundary),nb)

  tin <- rep(NA_integer_,nrow(ca))
  tout <- rep(NA_integer_,nrow(ca))
  tin[tumour] <- as.integer(d[tumour]+1L)
  tout[!tumour] <- as.integer(d[!tumour])

  region <- rep("Distal_non_tumour",nrow(ca))
  region[tumour & tin<=2] <- "Tumour_edge"
  region[tumour & tin>2 & tin<=4] <- "Tumour_intermediate"
  region[tumour & tin>4] <- "Tumour_core"
  region[!tumour & tout>=1 & tout<=2] <- "Juxta"
  region[!tumour & tout>2 & tout<=4] <- "Peri"

  ann <- copy(ca)
  ann[,`:=`(
    GSM=gsm, SampleLabel=smp, PatientID=PILOT_PATIENT, Site=site,
    CompositeSpotID=paste0(smp,"~",Barcode),
    TumourMarkerScoreRaw=as.numeric(score_raw[Barcode]),
    TumourMarkerScoreSmooth=as.numeric(score_sm),
    nDetectedTumourMarkers=as.integer(ndet[Barcode]),
    TumourSeed=as.logical(seed),
    TumourBed=as.logical(tumour),
    TumourBoundary=as.logical(boundary),
    TumourLayer=tin, OutsideLayer=tout, Region=region,
    NeighbourDegree=degree
  )]

  cid <- component_ids(tumour,nb)
  qc <- data.table(
    GSM=gsm, SampleLabel=smp, PatientID=PILOT_PATIENT, Site=site,
    nSpots=nrow(ann),
    nMarkersRequested=length(PDAC_TUMOUR_MARKERS),
    nMarkersPresent=length(markers_present),
    MarkerGenesPresent=paste(markers_present,collapse=";"),
    KmeansLowCenter=cen[lo], KmeansHighCenter=cen[hi],
    KmeansMidThreshold=threshold,
    nTumourSeeds=sum(seed), nTumourBed=sum(tumour),
    TumourBedFraction=mean(tumour),
    nFinalTumourComponents=uniqueN(na.omit(cid)),
    nTumourEdge=sum(region=="Tumour_edge"),
    nTumourIntermediate=sum(region=="Tumour_intermediate"),
    nTumourCore=sum(region=="Tumour_core"),
    nJuxta=sum(region=="Juxta"),
    nPeri=sum(region=="Peri"),
    nDistalNonTumour=sum(region=="Distal_non_tumour")
  )

  ma <- data.table(
    GSM=gsm,SampleLabel=smp,Site=site,Marker=PDAC_TUMOUR_MARKERS,
    PresentInMatrix=PDAC_TUMOUR_MARKERS %in% rownames(counts),
    MarkerSource=ifelse(
      PDAC_TUMOUR_MARKERS %in% c("S100A2","FSCN1","FAM83A","KRT6A","C16orf74","KRT17","KRT16"),
      "Pei2025_core_basal",
      "Canonical_PDAC_classical_epithelial"
    )
  )

  # H&E overlay
  hiimg <- read_hires(files)
  if(!is.null(hiimg)) {
    ann[,`:=`(PlotX=PixelCol*hiimg$scale,PlotY=-PixelRow*hiimg$scale)]
    img <- hiimg$image; ih <- dim(img)[1]; iw <- dim(img)[2]
    p <- ggplot() +
      annotation_raster(img,xmin=0,xmax=iw,ymin=-ih,ymax=0) +
      geom_point(data=ann,aes(PlotX,PlotY,color=Region),size=1.05,alpha=.82) +
      coord_fixed(xlim=c(0,iw),ylim=c(-ih,0),expand=FALSE) +
      labs(
        title=paste0(smp," | ",site," | computational tumour-boundary reconstruction"),
        subtitle=paste0("Tumour bed ",sum(tumour),"/",nrow(ann)," spots (",
                        round(100*mean(tumour),1),"%)"),
        x=NULL,y=NULL,color="Region"
      ) +
      theme_void() +
      theme(plot.title=element_text(hjust=.5),
            plot.subtitle=element_text(hjust=.5),
            legend.position="right")
  } else {
    ann[,`:=`(PlotX=PixelCol,PlotY=-PixelRow)]
    p <- ggplot(ann,aes(PlotX,PlotY,color=Region)) +
      geom_point(size=1.05,alpha=.85) + coord_equal() +
      labs(title=paste0(smp," | ",site),subtitle="H&E hires image unavailable",
           x=NULL,y=NULL,color="Region") +
      theme_void()
  }

  ggsave(file.path(plot_dir,paste0("M7_3A_",smp,"_boundary_reconstruction.png")),
         p,width=9,height=7,dpi=220,bg="white")

  all_ann[[smp]] <- ann
  all_qc[[smp]] <- qc
  all_markers[[smp]] <- ma
  all_plots[[smp]] <- p

  cat("  tumour=",sum(tumour),
      " | edge=",sum(region=="Tumour_edge"),
      " | juxta=",sum(region=="Juxta"),
      " | peri=",sum(region=="Peri"),"\n",sep="")

  rm(counts,norm)
  gc(verbose=FALSE)
}

# ------------------------------------------------------------------------------
# 5. Outputs
# ------------------------------------------------------------------------------

ann_all <- rbindlist(all_ann,fill=TRUE,use.names=TRUE)
qc_all <- rbindlist(all_qc,fill=TRUE,use.names=TRUE)
marker_all <- rbindlist(all_markers,fill=TRUE,use.names=TRUE)

qc_all[,ord:=match(SampleLabel,PILOT_SAMPLES)]
setorder(qc_all,ord); qc_all[,ord:=NULL]

safe_write(ann_all,file.path(out_dir,"M7_3A_pilot_spot_annotations.tsv.gz"))
safe_write(qc_all,file.path(out_dir,"M7_3A_pilot_sample_QC.tsv"))
safe_write(marker_all,file.path(out_dir,"M7_3A_marker_gene_audit.tsv"))

pdf(file.path(plot_dir,"M7_3A_boundary_reconstruction_all_samples.pdf"),
    width=9,height=7,onefile=TRUE)
for(s in PILOT_SAMPLES) print(all_plots[[s]])
dev.off()

region_counts <- ann_all[, .N, by=.(SampleLabel,Site,Region)]

report <- c(
  paste0("SCRIPT VERSION: ",VERSION),
  "",
  "M7.3A PDAC tumour-boundary reconstruction pilot",
  "================================================",
  "",
  "[PILOT]",
  "Pt-4 matched four-site series: Pt-4A Primary / Pt-4B LiM / Pt-4C LuM / Pt-4D PerM",
  "",
  "[METHOD DISTINCTION]",
  "Pei et al. Nature 2025 used expert H&E pathology annotation for the tumour bed.",
  "The complete barcode-level pathology labels are not public. This pilot therefore",
  "uses a computational surrogate based on PDAC malignant-marker expression plus",
  "Visium spatial continuity. Visual H&E review is mandatory before batch use.",
  "",
  "[REGION DEFINITIONS]",
  "Tumour edge: tumour layers 1-2 from the tumour/non-tumour boundary",
  "Tumour intermediate: tumour layers 3-4",
  "Tumour core: tumour layers >4",
  "Juxta: outside layers 1-2",
  "Peri: outside layers 3-4 (operational reconstruction)",
  "Distal non-tumour: outside layer >4",
  "",
  "[MARKER SET]",
  paste(PDAC_TUMOUR_MARKERS,collapse=", "),
  "",
  "[SAMPLE QC]",
  paste(capture.output(print(qc_all)),collapse="\n"),
  "",
  "[REGION COUNTS]",
  paste(capture.output(print(region_counts)),collapse="\n"),
  "",
  "[VISUAL ACCEPTANCE CRITERIA]",
  "1. Tumour bed should form coherent nests on H&E, not salt-and-pepper islands.",
  "2. Tumour edge should trace the inner tumour margin.",
  "3. Juxta should form an immediately external band.",
  "4. Peri should lie outside juxta.",
  "5. Liver/lung host parenchyma should not be broadly misclassified as tumour.",
  "6. Tumour fractions do not need to be similar across the four sites.",
  "",
  "[NEXT]",
  "Do not batch-run M7.3 until all four H&E overlays are reviewed."
)

writeLines(report,file.path(out_dir,"M7_3A_pilot_report.txt"))
writeLines(capture.output(sessionInfo()),file.path(out_dir,"M7_3A_sessionInfo.txt"))

cat("\nCompleted:",VERSION,"\n")
cat("Output:",out_dir,"\n")
