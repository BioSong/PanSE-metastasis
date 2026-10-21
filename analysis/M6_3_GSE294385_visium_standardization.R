#!/usr/bin/env Rscript

# ============================================================
# M6.3 — GSE294385 Visium expression + spatial standardization
#
# Frozen upstream:
#   M6.0 = data structure audit
#   M6.1 = SampleID / spot identity reconstruction
#   M6.2 = patient / sample / pathology hierarchy
#
# PURPOSE
#   Convert the 37 GEO sample archives into compact downstream-ready
#   standardized Visium data without duplicating source images/files.
#
# INPUTS
#   source/GSE294385_RAW/*.tar.gz
#   metadata/M6_0_sample_archive_manifest.tsv
#   metadata/M6_1_spot_metadata_after_qc.tsv.gz
#   metadata/M6_2_sample_hierarchy.tsv
#
# OUTPUTS
#   expression/<SampleID>.rds                        (37 sparse matrices)
#   metadata/M6_3_spatial_coordinates.tsv.gz
#   metadata/M6_3_sample_processing_manifest.tsv
#   metadata/M6_3_gene_manifest.tsv
#   reports/M6_3_visium_standardization_report.txt
#
# STORAGE PRINCIPLE
#   - Only QC spots are retained.
#   - Images/scalefactors are NOT duplicated into standardized/.
#   - Raw spot metadata are NOT duplicated.
#   - Each sample is processed sequentially through a temporary folder.
#   - Temporary extracted files are deleted immediately after each sample.
#
# NO Spatial EcoTyper / biological testing is performed here.
# ============================================================

options(stringsAsFactors = FALSE, width = 220)

if (!requireNamespace("Matrix", quietly = TRUE)) {
  stop("Package 'Matrix' is required.")
}

source_dir <- "./SE_metastasis/data/source/02_MicroMacro/GSE294385"
raw_dir    <- file.path(source_dir, "GSE294385_RAW")

std_root <- "./SE_metastasis/data/standardized/02_MicroMacro/GSE294385_CRC_MicroMacro_Visium"
metadata_dir <- file.path(std_root, "metadata")
reports_dir  <- file.path(std_root, "reports")
expr_dir     <- file.path(std_root, "expression")

dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(reports_dir, recursive = TRUE, showWarnings = FALSE)

# Keep expression/ as a flat folder.
# Remove only M6.3-generated sample RDS files, not the whole expression directory.
dir.create(expr_dir, recursive = TRUE, showWarnings = FALSE)

old_rds <- list.files(
  expr_dir,
  pattern = "^(IX_[0-9]+|M-ST-[0-9]+)\\.rds$",
  full.names = TRUE
)
if (length(old_rds)) {
  unlink(old_rds, force = TRUE)
}

manifest0_path <- file.path(metadata_dir, "M6_0_sample_archive_manifest.tsv")
spot1_path     <- file.path(metadata_dir, "M6_1_spot_metadata_after_qc.tsv.gz")
hier2_path     <- file.path(metadata_dir, "M6_2_sample_hierarchy.tsv")

out_coords <- file.path(metadata_dir, "M6_3_spatial_coordinates.tsv.gz")
out_sample <- file.path(metadata_dir, "M6_3_sample_processing_manifest.tsv")
out_genes  <- file.path(metadata_dir, "M6_3_gene_manifest.tsv")
out_report <- file.path(reports_dir, "M6_3_visium_standardization_report.txt")

write_tsv <- function(x, path) {
  utils::write.table(
    x, file = path, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = TRUE, na = "NA"
  )
}

write_tsvgz <- function(x, path) {
  con <- gzfile(path, open = "wt")
  on.exit(close(con), add = TRUE)
  utils::write.table(
    x, file = con, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = TRUE, na = "NA"
  )
}

trim_chr <- function(x) {
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  x
}

read_table_auto <- function(path, header = FALSE) {
  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    con <- gzfile(path, open = "rt")
    on.exit(close(con), add = TRUE)
    utils::read.delim(
      con, header = header, stringsAsFactors = FALSE,
      check.names = FALSE
    )
  } else {
    utils::read.delim(
      path, header = header, stringsAsFactors = FALSE,
      check.names = FALSE
    )
  }
}

read_mtx_auto <- function(path) {
  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    con <- gzfile(path, open = "rt")
    on.exit(close(con), add = TRUE)
    Matrix::readMM(con)
  } else {
    Matrix::readMM(path)
  }
}

file_inside_temp <- function(tmp, member) {
  member2 <- sub("^\\./", "", member)
  file.path(tmp, member2)
}

# ------------------------------------------------------------
# 0. Load frozen upstream metadata
# ------------------------------------------------------------
for (p in c(manifest0_path, spot1_path, hier2_path)) {
  if (!file.exists(p)) stop("Missing upstream file: ", p)
}
if (!dir.exists(raw_dir)) stop("Missing raw archive directory: ", raw_dir)

m0 <- utils::read.delim(
  manifest0_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

m1 <- utils::read.delim(
  gzfile(spot1_path),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

m2 <- utils::read.delim(
  hier2_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_m0 <- c("GSM","SampleID","archive_file","archive_path")
required_m1 <- c("CompositeBarcode","SampleID","LocalBarcode")
required_m2 <- c("GSM","SampleID","PatientID","Organ","SectionMicroMacroClass","n_spots_after_qc")

for (z in list(
  list(obj=m0, req=required_m0, name="M6_0_sample_archive_manifest"),
  list(obj=m1, req=required_m1, name="M6_1_spot_metadata_after_qc"),
  list(obj=m2, req=required_m2, name="M6_2_sample_hierarchy")
)) {
  miss <- setdiff(z$req, names(z$obj))
  if (length(miss)) {
    stop(z$name, " missing columns: ", paste(miss, collapse=", "))
  }
}

m0$SampleID <- trim_chr(m0$SampleID)
m1$SampleID <- trim_chr(m1$SampleID)
m1$LocalBarcode <- trim_chr(m1$LocalBarcode)
m2$SampleID <- trim_chr(m2$SampleID)

# M6.2 is frozen only when all 37 samples have explicit PatientID.
if (any(is.na(m2$PatientID) | trimws(as.character(m2$PatientID)) == "")) {
  bad <- m2$SampleID[is.na(m2$PatientID) | trimws(as.character(m2$PatientID)) == ""]
  stop(
    "M6.2 hierarchy still contains unresolved PatientID for: ",
    paste(bad, collapse = ", "),
    ". Re-run the final M6.2 before M6.3."
  )
}

known_samples <- m0$SampleID

if (length(known_samples) != 37L) {
  warning("Expected 37 sample archives; found ", length(known_samples))
}

# ------------------------------------------------------------
# 1. Helpers to identify a valid 10x matrix triplet inside each tar.gz
# ------------------------------------------------------------
dirname_norm <- function(x) {
  d <- dirname(sub("^\\./", "", x))
  if (d == ".") "" else d
}

choose_matrix_triplet <- function(members) {
  mm <- members[grepl("matrix\\.mtx(\\.gz)?$", members, ignore.case=TRUE)]
  bb <- members[grepl("barcodes\\.tsv(\\.gz)?$", members, ignore.case=TRUE)]
  ff <- members[grepl("(features|genes)\\.tsv(\\.gz)?$", members, ignore.case=TRUE)]

  if (!length(mm) || !length(bb) || !length(ff)) {
    stop("Could not identify matrix/barcodes/features triplet.")
  }

  # Prefer a complete triplet in the same directory.
  candidates <- list()
  for (m in mm) {
    d <- dirname_norm(m)
    b_same <- bb[dirname_norm(bb) == d]
    f_same <- ff[dirname_norm(ff) == d]
    if (length(b_same) && length(f_same)) {
      candidates[[length(candidates)+1L]] <- c(
        matrix = m,
        barcodes = b_same[[1]],
        features = f_same[[1]]
      )
    }
  }

  if (!length(candidates)) {
    stop("Matrix/barcodes/features files exist but not in a common directory.")
  }

  score_candidate <- function(x) {
    p <- tolower(x[["matrix"]])
    score <- 0
    if (grepl("filtered_feature_bc_matrix", p, fixed=TRUE)) score <- score + 100
    if (grepl("filtered", p, fixed=TRUE)) score <- score + 50
    if (grepl("raw_feature_bc_matrix", p, fixed=TRUE)) score <- score - 100
    score
  }

  scores <- vapply(candidates, score_candidate, numeric(1))
  candidates[[which.max(scores)]]
}

choose_spatial_file <- function(members, pattern) {
  hit <- members[grepl(pattern, members, ignore.case=TRUE)]
  if (!length(hit)) return(NA_character_)
  # Prefer file under a spatial/ directory.
  spatial_hit <- hit[grepl("(^|/)spatial(/|$)", hit, ignore.case=TRUE)]
  if (length(spatial_hit)) spatial_hit[[1]] else hit[[1]]
}

# ------------------------------------------------------------
# 2. Process samples sequentially
# ------------------------------------------------------------
spatial_rows <- list()
sample_rows  <- list()
gene_sets    <- list()

for (i in seq_len(nrow(m0))) {

  sid <- m0$SampleID[[i]]
  gsm <- m0$GSM[[i]]

  message("[", i, "/", nrow(m0), "] Processing ", sid)

  archive_path <- m0$archive_path[[i]]
  if (!file.exists(archive_path)) {
    # The manifest may contain a path from a previous mount. Prefer a
    # verified recovery copy if one exists, then the original raw archive.
    archive_path <- file.path(source_dir, "recovery_overrides", m0$archive_file[[i]])
  }
  if (!file.exists(archive_path)) {
    archive_path <- file.path(raw_dir, m0$archive_file[[i]])
  }
  if (!file.exists(archive_path)) stop("Archive not found for ", sid)

  expected <- m1[m1$SampleID == sid, , drop=FALSE]
  expected_barcodes <- expected$LocalBarcode
  expected_composite <- expected$CompositeBarcode

  if (!nrow(expected)) stop("No QC spot metadata for ", sid)
  if (anyDuplicated(expected_barcodes)) {
    stop("Duplicate LocalBarcode in M6.1 metadata for ", sid)
  }

  members <- utils::untar(archive_path, list=TRUE)
  triplet <- choose_matrix_triplet(members)

  tissue_member <- choose_spatial_file(
    members,
    "tissue_positions(_list)?\\.csv$"
  )

  if (is.na(tissue_member)) {
    stop("No tissue_positions file found for ", sid)
  }

  # Select only files needed for this processing step.
  selected_members <- unique(c(
    unname(triplet),
    tissue_member
  ))

  tmp <- tempfile(pattern=paste0("M6_3_", gsub("[^A-Za-z0-9]+","_",sid), "_"))
  dir.create(tmp, recursive=TRUE, showWarnings=FALSE)

  ok <- FALSE

  tryCatch({

    utils::untar(
      archive_path,
      files = selected_members,
      exdir = tmp
    )

    matrix_path   <- file_inside_temp(tmp, triplet[["matrix"]])
    barcodes_path <- file_inside_temp(tmp, triplet[["barcodes"]])
    features_path <- file_inside_temp(tmp, triplet[["features"]])
    tissue_path   <- file_inside_temp(tmp, tissue_member)

    for (p in c(matrix_path,barcodes_path,features_path,tissue_path)) {
      if (!file.exists(p)) stop("Selected archive member was not extracted: ", p)
    }

    # ---------------- expression ----------------
    mat <- read_mtx_auto(matrix_path)
    mat <- methods::as(mat, "dgCMatrix")

    bc <- read_table_auto(barcodes_path, header=FALSE)
    feat <- read_table_auto(features_path, header=FALSE)

    if (ncol(bc) < 1L) stop("Barcode file has no columns: ", sid)
    local_bc_matrix <- trim_chr(bc[[1]])

    if (length(local_bc_matrix) != ncol(mat)) {
      stop(
        sid, ": barcode count (", length(local_bc_matrix),
        ") != matrix columns (", ncol(mat), ")"
      )
    }

    if (nrow(feat) != nrow(mat)) {
      stop(
        sid, ": feature rows (", nrow(feat),
        ") != matrix rows (", nrow(mat), ")"
      )
    }

    # Standard 10x features.tsv: gene_id, gene_symbol, feature_type.
    gene_id <- trim_chr(feat[[1]])
    gene_symbol <- if (ncol(feat) >= 2L) trim_chr(feat[[2]]) else gene_id

    keep_feature <- rep(TRUE, nrow(feat))
    if (ncol(feat) >= 3L) {
      feature_type <- trim_chr(feat[[3]])
      if (any(feature_type == "Gene Expression", na.rm=TRUE)) {
        keep_feature <- !is.na(feature_type) & feature_type == "Gene Expression"
      }
    }

    mat <- mat[keep_feature, , drop=FALSE]
    gene_symbol <- gene_symbol[keep_feature]
    gene_id <- gene_id[keep_feature]

    valid_gene <- !is.na(gene_symbol) & gene_symbol != ""
    mat <- mat[valid_gene, , drop=FALSE]
    gene_symbol <- gene_symbol[valid_gene]
    gene_id <- gene_id[valid_gene]

    # Collapse duplicate gene symbols by summing their rows.
    unique_genes <- unique(gene_symbol)

    if (length(unique_genes) < length(gene_symbol)) {
      mapper <- Matrix::sparseMatrix(
        i = match(gene_symbol, unique_genes),
        j = seq_along(gene_symbol),
        x = 1,
        dims = c(length(unique_genes), length(gene_symbol))
      )
      mat <- mapper %*% mat
      mat <- methods::as(mat, "dgCMatrix")
    }

    rownames(mat) <- unique_genes
    gene_sets[[sid]] <- unique_genes

    # Subset to the exact QC spot set from M6.1.
    idx <- match(expected_barcodes, local_bc_matrix)

    if (anyNA(idx)) {
      missing_bc <- expected_barcodes[is.na(idx)]
      stop(
        sid, ": ", length(missing_bc),
        " QC LocalBarcode(s) absent from expression matrix. Example: ",
        paste(head(missing_bc, 5), collapse=", ")
      )
    }

    mat_qc <- mat[, idx, drop=FALSE]

    # Canonical downstream column IDs.
    colnames(mat_qc) <- expected_composite

    if (ncol(mat_qc) != nrow(expected)) {
      stop(sid, ": QC matrix spot count mismatch after subsetting.")
    }

    saveRDS(
      mat_qc,
      file = file.path(expr_dir, paste0(sid, ".rds")),
      compress = "gzip"
    )

    # ---------------- spatial coordinates ----------------
    # New Space Ranger: header present; old tissue_positions_list: no header.
    first_line <- readLines(tissue_path, n=1L, warn=FALSE)

    has_header <- grepl(
      "barcode|in_tissue|array_row|array_col|pxl_row_in_fullres|pxl_col_in_fullres",
      first_line,
      ignore.case=TRUE
    )

    if (has_header) {
      pos <- utils::read.csv(
        tissue_path,
        header=TRUE,
        stringsAsFactors=FALSE,
        check.names=FALSE
      )

      # Normalize known field names.
      nm <- tolower(names(pos))
      names(pos)[nm == "barcode"] <- "LocalBarcode"
      names(pos)[nm == "in_tissue"] <- "in_tissue"
      names(pos)[nm == "array_row"] <- "array_row"
      names(pos)[nm == "array_col"] <- "array_col"
      names(pos)[nm == "pxl_row_in_fullres"] <- "pxl_row_in_fullres"
      names(pos)[nm == "pxl_col_in_fullres"] <- "pxl_col_in_fullres"

    } else {
      pos <- utils::read.csv(
        tissue_path,
        header=FALSE,
        stringsAsFactors=FALSE
      )

      if (ncol(pos) < 6L) {
        stop(sid, ": tissue_positions file has fewer than 6 columns.")
      }

      pos <- pos[, seq_len(6), drop=FALSE]
      names(pos) <- c(
        "LocalBarcode",
        "in_tissue",
        "array_row",
        "array_col",
        "pxl_row_in_fullres",
        "pxl_col_in_fullres"
      )
    }

    needed_pos <- c(
      "LocalBarcode","in_tissue","array_row","array_col",
      "pxl_row_in_fullres","pxl_col_in_fullres"
    )

    miss_pos <- setdiff(needed_pos, names(pos))
    if (length(miss_pos)) {
      stop(
        sid, ": tissue_positions missing columns: ",
        paste(miss_pos, collapse=", ")
      )
    }

    pos$LocalBarcode <- trim_chr(pos$LocalBarcode)

    pidx <- match(expected_barcodes, pos$LocalBarcode)

    if (anyNA(pidx)) {
      missing_pos <- expected_barcodes[is.na(pidx)]
      stop(
        sid, ": ", length(missing_pos),
        " QC LocalBarcode(s) absent from tissue_positions. Example: ",
        paste(head(missing_pos, 5), collapse=", ")
      )
    }

    pos_qc <- pos[pidx, needed_pos, drop=FALSE]

    sp <- base::data.frame(
      CompositeBarcode = expected_composite,
      SampleID = sid,
      LocalBarcode = expected_barcodes,
      in_tissue = pos_qc$in_tissue,
      array_row = pos_qc$array_row,
      array_col = pos_qc$array_col,
      pxl_row_in_fullres = pos_qc$pxl_row_in_fullres,
      pxl_col_in_fullres = pos_qc$pxl_col_in_fullres,
      stringsAsFactors=FALSE
    )

    spatial_rows[[length(spatial_rows)+1L]] <- sp

    hier <- m2[m2$SampleID == sid, , drop=FALSE]

    if (nrow(hier) != 1L) {
      stop(sid, ": expected exactly one row in M6.2 sample hierarchy.")
    }

    rds_path <- file.path(expr_dir, paste0(sid, ".rds"))

    sample_rows[[length(sample_rows)+1L]] <- base::data.frame(
      GSM = gsm,
      SampleID = sid,
      PatientID = hier$PatientID[[1]],
      Organ = hier$Organ[[1]],
      SectionMicroMacroClass = hier$SectionMicroMacroClass[[1]],
      n_spots_expected = nrow(expected),
      n_spots_expression = ncol(mat_qc),
      n_spots_spatial = nrow(sp),
      n_genes_unique_symbol = nrow(mat_qc),
      all_qc_barcodes_in_expression = all(!is.na(idx)),
      all_qc_barcodes_in_spatial = all(!is.na(pidx)),
      count_matrix_rds = rds_path,
      count_matrix_size_MB = round(file.info(rds_path)$size / 1024^2, 3),
      stringsAsFactors=FALSE
    )

    ok <- TRUE

    rm(list = intersect(c("mat","mat_qc","bc","feat","pos","pos_qc","mapper"), ls()))
    gc()

  }, finally = {
    unlink(tmp, recursive=TRUE, force=TRUE)
  })

  if (!ok) stop("Processing did not complete for ", sid)
}

# ------------------------------------------------------------
# 3. Combine compact spatial metadata
# ------------------------------------------------------------
spatial_all <- do.call(rbind, spatial_rows)

if (nrow(spatial_all) != nrow(m1)) {
  stop(
    "Combined spatial metadata rows (", nrow(spatial_all),
    ") != M6.1 QC spots (", nrow(m1), ")"
  )
}

if (anyDuplicated(spatial_all$CompositeBarcode)) {
  stop("Duplicate CompositeBarcode detected in M6.3 spatial metadata.")
}

if (!setequal(spatial_all$CompositeBarcode, m1$CompositeBarcode)) {
  stop("M6.3 spatial CompositeBarcode set differs from M6.1 QC spot set.")
}

write_tsvgz(spatial_all, out_coords)

sample_manifest <- do.call(rbind, sample_rows)
sample_manifest <- sample_manifest[
  match(m0$SampleID, sample_manifest$SampleID),
  ,
  drop=FALSE
]
write_tsv(sample_manifest, out_sample)

# ------------------------------------------------------------
# 4. Gene presence manifest across the 37 standardized matrices
# ------------------------------------------------------------
all_genes <- sort(unique(unlist(gene_sets, use.names=FALSE)))

gene_manifest <- base::data.frame(
  GeneSymbol = all_genes,
  n_samples_present = integer(length(all_genes)),
  present_all_samples = FALSE,
  stringsAsFactors=FALSE
)

for (j in seq_along(all_genes)) {
  g <- all_genes[[j]]
  gene_manifest$n_samples_present[[j]] <- sum(
    vapply(gene_sets, function(gs) g %in% gs, logical(1))
  )
}

gene_manifest$present_all_samples <-
  gene_manifest$n_samples_present == length(gene_sets)

write_tsv(gene_manifest, out_genes)

# ------------------------------------------------------------
# 5. Final validation / report
# ------------------------------------------------------------
n_total_spots <- sum(sample_manifest$n_spots_expression)
n_liver_spots <- sum(
  sample_manifest$n_spots_expression[sample_manifest$Organ == "Liver"],
  na.rm=TRUE
)

all_expression_ok <- all(sample_manifest$all_qc_barcodes_in_expression)
all_spatial_ok <- all(sample_manifest$all_qc_barcodes_in_spatial)
all_counts_match <- all(
  sample_manifest$n_spots_expected ==
    sample_manifest$n_spots_expression
)
all_spatial_match <- all(
  sample_manifest$n_spots_expected ==
    sample_manifest$n_spots_spatial
)

expr_total_MB <- sum(sample_manifest$count_matrix_size_MB, na.rm=TRUE)
coord_MB <- file.info(out_coords)$size / 1024^2

con <- file(out_report, open="wt")
sink(con)

cat("============================================================\n")
cat("M6.3 GSE294385 Visium expression + spatial standardization\n")
cat("============================================================\n\n")

cat("[INPUT]\n")
cat("Samples processed: ", nrow(sample_manifest), "\n", sep="")
cat("Expected QC spots from M6.1: ", nrow(m1), "\n", sep="")
cat("Samples with resolved PatientID: ", sum(!is.na(sample_manifest$PatientID)), "/", nrow(sample_manifest), "\n\n", sep="")

cat("[EXPRESSION]\n")
cat("Standardized sparse count matrices: ", nrow(sample_manifest), "\n", sep="")
cat("Total standardized QC spots: ", n_total_spots, "\n", sep="")
cat("Liver QC spots: ", n_liver_spots, "\n", sep="")
cat("All QC barcodes found in expression matrices: ", all_expression_ok, "\n", sep="")
cat("Expected vs expression spot counts all match: ", all_counts_match, "\n", sep="")
cat("Total gzip-compressed count-matrix disk size (MB): ", round(expr_total_MB, 2), "\n\n", sep="")

cat("[SPATIAL]\n")
cat("Spatial rows: ", nrow(spatial_all), "\n", sep="")
cat("Unique CompositeBarcode: ", length(unique(spatial_all$CompositeBarcode)), "\n", sep="")
cat("All QC barcodes found in tissue_positions: ", all_spatial_ok, "\n", sep="")
cat("Expected vs spatial spot counts all match: ", all_spatial_match, "\n", sep="")
cat("Spatial coordinate file size (MB): ", round(coord_MB, 2), "\n\n", sep="")

cat("[GENES]\n")
cat("Union gene symbols across samples: ", nrow(gene_manifest), "\n", sep="")
cat("Gene symbols present in all samples: ",
    sum(gene_manifest$present_all_samples), "\n", sep="")
cat("Per-sample gene range: ",
    min(sample_manifest$n_genes_unique_symbol), " - ",
    max(sample_manifest$n_genes_unique_symbol), "\n\n", sep="")

cat("[STORAGE]\n")
cat("- Source .tar.gz files were never modified.\n")
cat("- Only matrix/barcode/feature/tissue-position members were temporarily extracted.\n")
cat("- Temporary files were deleted after each sample.\n")
cat("- Histology images and scalefactors were not copied into standardized/.\n")
cat("- Raw count matrices were not duplicated; only QC-spot sparse matrices were saved as gzip-compressed RDS.\n\n")

cat("[OUTPUTS]\n")
cat("expression/<37 sample>.rds\n")
cat("metadata/M6_3_spatial_coordinates.tsv.gz\n")
cat("metadata/M6_3_sample_processing_manifest.tsv\n")
cat("metadata/M6_3_gene_manifest.tsv\n")
cat("reports/M6_3_visium_standardization_report.txt\n\n")

cat("[NEXT]\n")
cat("If all expression/spatial barcode checks pass, M6.3 can be frozen.\n")
cat("The next module can perform prespecified SE recovery using the existing SE reference.\n")

sink()
close(con)

rm(m1, spatial_all, spatial_rows, gene_sets)
gc()

cat("M6.3 completed.\n")
cat("Report: ", out_report, "\n", sep="")
