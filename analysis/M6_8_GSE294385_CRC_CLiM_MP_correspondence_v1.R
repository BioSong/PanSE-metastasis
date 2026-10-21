#!/usr/bin/env Rscript

# ==============================================================================
# VERSION: 2026-09-03-v1
# M6.8 preparation — CRC ↔ CLiM metaprogram correspondence audit
#
# SE remains the research object. This module only reconstructs the author's
# primary-CRC versus liver-metastasis MP framework before formal SE biology.
#
# No Micro-vs-Macro MP comparison, no MP abundance testing, no MP-SE correlation.
#
# Liu et al. used pairwise Jaccard similarity between tissue-site MP gene lists
# plus hierarchical clustering to identify common versus site-specific MPs.
# The paper text available to us does not give a numerical Jaccard cutoff/tree
# cut, so this script does NOT invent one. It outputs the full Jaccard structure,
# reciprocal best matches, and author-reported common-family labels.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})

options(stringsAsFactors = FALSE, width = 260)
cat("Running M6_8 CRC-CLiM MP correspondence VERSION 2026-09-03-v1\n")

BASE <- "./SE_metastasis"
MMC3_FILE <- file.path(
  BASE, "data", "source", "02_MicroMacro", "GSE294385", "mmc3.xlsx"
)
OUT_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_8_CRC_CLiM_MP_correspondence"
)
TABLE_DIR <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(MMC3_FILE)) stop("Missing Table S2 file: ", MMC3_FILE)

clean_chr <- function(x) {
  x <- as.character(x)
  x <- gsub("[\r\n\t]+", " ", x)
  x <- trimws(x)
  x[is.na(x) | x == "" | toupper(x) == "NA"] <- NA_character_
  x
}

looks_gene_symbol <- function(x) {
  x <- clean_chr(x)
  !is.na(x) &
    grepl("^[A-Za-z0-9][A-Za-z0-9.-]{1,30}$", x) &
    !grepl("^[0-9.]+$", x)
}

strip_site_prefix <- function(x) {
  sub("^(CLiM|CRC)_", "", x, ignore.case = TRUE)
}

author_family <- function(x) {
  z <- tolower(x)
  if (z == "mac_cd68") return("Mac_CD68")
  if (z %in% c("t_b", "t_cell")) return("T_B/T_cell")
  if (z == "tu_ceacam5") return("TU_CEACAM5")
  if (z == "mycaf") return("myCAF")
  if (z == "smc") return("SMC")
  if (z == "icaf") return("iCAF")
  if (z == "endo") return("Endo")
  if (z == "tu_cycling") return("TU_Cycling")
  if (z %in% c("inflammatory", "neutrophil")) return("Inflammatory/Neutrophil")
  if (z == "tu_slc2a1") return("TU_SLC2A1")
  NA_character_
}

# ------------------------------------------------------------------------------
# 1. Extract all high-quality CRC_* and CLiM_* MPs from Table S2 / Tab 2
# ------------------------------------------------------------------------------

tab2 <- suppressMessages(
  read_excel(MMC3_FILE, sheet = "Tab 2", col_names = FALSE,
             .name_repair = "minimal")
)
tab2 <- as.data.frame(lapply(tab2, clean_chr), stringsAsFactors = FALSE)

headers <- clean_chr(unlist(tab2[2, , drop = TRUE], use.names = FALSE))

site_cols <- which(
  !is.na(headers) &
    grepl("^(CLiM|CRC)_", headers, ignore.case = TRUE) &
    !grepl("LQ", headers, ignore.case = TRUE)
)

if (!length(site_cols)) stop("No CRC_* or CLiM_* MP headers found.")

gene_set_rows <- list()

for (cc in site_cols) {
  h <- headers[[cc]]
  site <- if (grepl("^CLiM_", h, ignore.case = TRUE)) "CLiM" else "CRC"
  base_mp <- strip_site_prefix(h)

  genes <- clean_chr(tab2[3:min(nrow(tab2), 52), cc, drop = TRUE])
  genes <- genes[looks_gene_symbol(genes)]
  genes <- genes[!duplicated(genes)]

  if (!length(genes)) next

  gene_set_rows[[h]] <- data.table(
    Site = site,
    MPHeader = h,
    MP = base_mp,
    Rank = seq_along(genes),
    Gene = genes,
    AuthorCommonFamily = author_family(base_mp)
  )
}

gene_sets <- rbindlist(gene_set_rows, use.names = TRUE, fill = TRUE)
if (!nrow(gene_sets)) stop("No gene sets extracted.")

fwrite(
  gene_sets,
  file.path(TABLE_DIR, "M6_8_CRC_CLiM_MP_gene_sets.tsv"),
  sep = "\t", quote = FALSE
)

inventory <- gene_sets[
  ,
  .(
    nGenes = uniqueN(Gene),
    AuthorCommonFamily = unique(AuthorCommonFamily)[1]
  ),
  by = .(Site, MPHeader, MP)
]

inventory[
  ,
  AuthorReportedCommonAcrossSites := !is.na(AuthorCommonFamily)
]

inventory[
  ,
  InterpretationClass := ifelse(
    AuthorReportedCommonAcrossSites,
    "Author-reported common-family MP",
    paste0(Site, "-specific / non-common candidate")
  )
]

setorder(inventory, Site, MPHeader)

fwrite(
  inventory,
  file.path(TABLE_DIR, "M6_8_CRC_CLiM_MP_site_annotation.tsv"),
  sep = "\t", quote = FALSE
)

# ------------------------------------------------------------------------------
# 2. Complete CRC-versus-CLiM Jaccard matrix
# ------------------------------------------------------------------------------

crc_mps <- inventory[Site == "CRC", MPHeader]
clim_mps <- inventory[Site == "CLiM", MPHeader]

if (!length(crc_mps)) stop("No CRC MPs found.")
if (!length(clim_mps)) stop("No CLiM MPs found.")

rows <- list()

for (cm in clim_mps) {
  gc <- unique(gene_sets[MPHeader == cm, Gene])

  for (cr in crc_mps) {
    gr <- unique(gene_sets[MPHeader == cr, Gene])

    inter <- intersect(gc, gr)
    uni <- union(gc, gr)

    cb <- strip_site_prefix(cm)
    rb <- strip_site_prefix(cr)
    cf <- author_family(cb)
    rf <- author_family(rb)

    rows[[paste(cm, cr, sep = "||")]] <- data.table(
      CLiM_MP = cm,
      CLiM_Base = cb,
      CRC_MP = cr,
      CRC_Base = rb,
      Jaccard = length(inter) / length(uni),
      nIntersection = length(inter),
      nUnion = length(uni),
      SharedGenes = paste(sort(inter), collapse = ";"),
      SameRawName = tolower(cb) == tolower(rb),
      CLiM_AuthorFamily = cf,
      CRC_AuthorFamily = rf,
      SameAuthorFamily = !is.na(cf) & !is.na(rf) & cf == rf
    )
  }
}

jac <- rbindlist(rows, use.names = TRUE, fill = TRUE)
setorder(jac, CLiM_MP, -Jaccard, CRC_MP)

fwrite(
  jac,
  file.path(TABLE_DIR, "M6_8_CRC_CLiM_Jaccard_long.tsv"),
  sep = "\t", quote = FALSE
)

jac_mat <- dcast(jac, CLiM_MP ~ CRC_MP, value.var = "Jaccard")
fwrite(
  jac_mat,
  file.path(TABLE_DIR, "M6_8_CRC_CLiM_Jaccard_matrix.tsv"),
  sep = "\t", quote = FALSE
)

# ------------------------------------------------------------------------------
# 3. Best / reciprocal-best cross-site matches
#
# Descriptive only; no arbitrary Jaccard cutoff is imposed.
# ------------------------------------------------------------------------------

best_crc <- jac[
  order(CLiM_MP, -Jaccard, CRC_MP),
  .SD[1],
  by = CLiM_MP
]

best_clim <- jac[
  order(CRC_MP, -Jaccard, CLiM_MP),
  .SD[1],
  by = CRC_MP
][
  ,
  .(
    CRC_MP,
    Best_CLiM_for_CRC = CLiM_MP,
    Best_CLiM_Jaccard = Jaccard
  )
]

best <- merge(
  best_crc[
    ,
    .(
      CLiM_MP,
      CLiM_Base,
      Best_CRC_MP = CRC_MP,
      Best_CRC_Base = CRC_Base,
      Best_Jaccard = Jaccard,
      nIntersection,
      SharedGenes,
      SameRawName,
      SameAuthorFamily,
      CLiM_AuthorFamily,
      CRC_AuthorFamily
    )
  ],
  best_clim,
  by.x = "Best_CRC_MP",
  by.y = "CRC_MP",
  all.x = TRUE
)

best[
  ,
  ReciprocalBest := Best_CLiM_for_CRC == CLiM_MP
]

setcolorder(
  best,
  c(
    "CLiM_MP", "CLiM_Base",
    "Best_CRC_MP", "Best_CRC_Base",
    "Best_Jaccard", "nIntersection",
    "ReciprocalBest", "SameRawName", "SameAuthorFamily",
    "CLiM_AuthorFamily", "CRC_AuthorFamily",
    "SharedGenes",
    "Best_CLiM_for_CRC", "Best_CLiM_Jaccard"
  )
)

setorder(best, -Best_Jaccard, CLiM_MP)

fwrite(
  best,
  file.path(TABLE_DIR, "M6_8_CRC_CLiM_best_matches.tsv"),
  sep = "\t", quote = FALSE
)

# ------------------------------------------------------------------------------
# 4. Compact report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR, "M6_8_CRC_CLiM_MP_correspondence_report.txt"
)

con <- file(report_file, "wt")
sink(con)

cat("============================================================\n")
cat("M6.8 CRC <-> CLiM MP correspondence audit\n")
cat("VERSION: 2026-09-03-v1\n")
cat("============================================================\n\n")

cat("[BOUNDARY]\n")
cat("SE is the research object; MPs are supporting biological annotations.\n")
cat("No Micro-vs-Macro MP comparison, MP abundance test, or MP-SE correlation.\n")
cat("Micro is not assumed to be a simple linear intermediate of Macro.\n\n")

cat("[SOURCE-BASED MP FRAME]\n")
cat("The paper defines MPs independently by tissue site and uses pairwise Jaccard\n")
cat("similarity plus hierarchical clustering to distinguish common vs site-specific MPs.\n")
cat("The available Methods text does not specify a numerical Jaccard cutoff/tree-cut,\n")
cat("so no new threshold is imposed here.\n\n")

cat("[AUTHOR-REPORTED COMMON FAMILIES]\n")
cat(paste(
  c(
    "Mac_CD68", "T_B/T_cell", "TU_CEACAM5", "myCAF", "SMC",
    "iCAF", "Endo", "TU_Cycling", "Inflammatory/Neutrophil",
    "TU_SLC2A1"
  ),
  collapse = "; "
))
cat("\n\n")

cat("[CRC MP INVENTORY]\n")
print(inventory[Site == "CRC"], row.names = FALSE)
cat("\n")

cat("[CLiM MP INVENTORY]\n")
print(inventory[Site == "CLiM"], row.names = FALSE)
cat("\n")

cat("[BEST CRC MATCH FOR EACH CLiM MP]\n")
print(
  best[
    ,
    .(
      CLiM_MP,
      Best_CRC_MP,
      Best_Jaccard,
      nIntersection,
      ReciprocalBest,
      SameRawName,
      SameAuthorFamily,
      CLiM_AuthorFamily
    )
  ],
  row.names = FALSE
)
cat("\n")

cat("[SUMMARY]\n")
cat("CRC MPs: ", nrow(inventory[Site == "CRC"]), "\n", sep = "")
cat("CLiM MPs: ", nrow(inventory[Site == "CLiM"]), "\n", sep = "")
cat("Reciprocal-best CRC<->CLiM pairs: ",
    nrow(best[ReciprocalBest == TRUE]), "\n", sep = "")
cat("Best matches within same author-reported family: ",
    nrow(best[SameAuthorFamily == TRUE]), "\n", sep = "")

cat("\n[NEXT DECISION]\n")
cat("Use CRC_* MPs to annotate Primary CRC and CLiM_* MPs to annotate liver lesions.\n")
cat("Then design SE5/SE7-centered biology around conservation, replacement, or\n")
cat("reorganization of SE-associated programs across Primary, Micro, and Macro states,\n")
cat("without treating Micro as a mandatory temporal intermediate.\n")

sink()
close(con)

cat("M6.8 CRC-CLiM MP correspondence audit completed.\n")
cat("Report: ", report_file, "\n", sep = "")
