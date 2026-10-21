#!/usr/bin/env Rscript
# Figure 6C | SE7 cross-cohort IFN functional concordance
# Source: frozen C4.5 cross-cohort Hallmark concordance table
# This is a plotting-only script; no differential expression or GSEA is rerun.

suppressPackageStartupMessages(library(ggplot2))

# ============================================================
# 1. Confirmed local directory structure
# ============================================================
PROJECT_ROOT <- "/Users/kai/BaiduSyncdisk/SE_metastasis"
INPUT_FILE_OVERRIDE <- NULL  # Optional full path, normally leave NULL

project_root <- normalizePath(PROJECT_ROOT, winslash = "/", mustWork = TRUE)
result_root <- file.path(project_root, "results", "07_clinical_consequence")
input_file <- if (is.null(INPUT_FILE_OVERRIDE)) {
  file.path(
    result_root,
    "C4_1_SPECIAL_Pozniak",
    "C4_5_targeted_functional_replication",
    "C4_5_SE7_crosscohort_Hallmark_concordance.tsv"
  )
} else {
  INPUT_FILE_OVERRIDE
}
if (!file.exists(input_file)) {
  stop("Frozen C4.5 input file not found: ", input_file,
       "\nEdit INPUT_FILE_OVERRIDE if your source was moved.")
}

output_dir <- file.path(project_root, "Figures", "Figure 6", "Figure 6C")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 2. Read only the frozen results and check their schema
# ============================================================
source_data <- utils::read.delim(
  input_file, sep = "\t", header = TRUE, check.names = FALSE,
  stringsAsFactors = FALSE, fileEncoding = "UTF-8"
)
need_cols <- c(
  "lineage", "pathway", "NES_GSE294273", "FDR_GSE294273",
  "NES_SPECIAL", "FDR_SPECIAL"
)
if (!all(need_cols %in% names(source_data))) {
  stop("Unexpected source schema. Missing: ",
       paste(setdiff(need_cols, names(source_data)), collapse = ", "))
}

pathways <- c(
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_ALLOGRAFT_REJECTION"
)
lineages <- c("CD4T", "CD8T", "Macrophage")
selected <- source_data[
  source_data$lineage %in% lineages & source_data$pathway %in% pathways,
  , drop = FALSE
]
selected$key <- paste(selected$lineage, selected$pathway, sep = "__")
expected_keys <- as.vector(outer(lineages, pathways, paste, sep = "__"))
if (nrow(selected) != 9L || anyDuplicated(selected$key) != 0L ||
    !setequal(selected$key, expected_keys)) {
  stop("Frozen input must contain exactly 3 lineages x 3 selected pathways.")
}

numeric_cols <- c("NES_GSE294273", "FDR_GSE294273", "NES_SPECIAL", "FDR_SPECIAL")
for (nm in numeric_cols) selected[[nm]] <- as.numeric(selected[[nm]])
if (any(!is.finite(as.matrix(selected[, numeric_cols])))) {
  stop("Missing/nonfinite NES or FDR in selected rows.")
}
if (any(selected$FDR_GSE294273 < 0 | selected$FDR_GSE294273 > 1) ||
    any(selected$FDR_SPECIAL < 0 | selected$FDR_SPECIAL > 1)) {
  stop("FDR values must lie in [0, 1].")
}

# Long-format plot data, preserving effect estimates and their original FDRs.
plot_data <- rbind(
  data.frame(
    cohort = "GSE294273", lineage = selected$lineage,
    pathway = selected$pathway,
    NES = selected$NES_GSE294273,
    FDR = selected$FDR_GSE294273,
    stringsAsFactors = FALSE
  ),
  data.frame(
    cohort = "SPECIAL BT", lineage = selected$lineage,
    pathway = selected$pathway,
    NES = selected$NES_SPECIAL,
    FDR = selected$FDR_SPECIAL,
    stringsAsFactors = FALSE
  )
)
plot_data$significant_FDR005 <- plot_data$FDR < 0.05
plot_data$direction <- ifelse(plot_data$NES > 0, "positive",
                              ifelse(plot_data$NES < 0, "negative", "zero"))
plot_data$program <- c(
  "HALLMARK_INTERFERON_ALPHA_RESPONSE" = "IFN-alpha\nresponse",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE" = "IFN-gamma\nresponse",
  "HALLMARK_ALLOGRAFT_REJECTION" = "Allograft\nrejection"
)[plot_data$pathway]
plot_data$cohort <- factor(plot_data$cohort, levels = c("GSE294273", "SPECIAL BT"))
plot_data$lineage <- factor(plot_data$lineage, levels = lineages)
# The factor order below produces alpha -> gamma -> allograft from top to bottom.
plot_data$program <- factor(
  plot_data$program,
  levels = c("Allograft\nrejection", "IFN-gamma\nresponse", "IFN-alpha\nresponse")
)
plot_data$label <- sprintf("%+.2f%s", plot_data$NES,
                           ifelse(plot_data$significant_FDR005, "*", ""))
plot_data$label_color <- ifelse(abs(plot_data$NES) >= 2.35, "white", "#242424")

# ============================================================
# 3. Predefined analysis-level QA (no new inferential tests)
# ============================================================
ifn_rows <- plot_data$pathway %in% pathways[1:2]
qa <- data.frame(
  check = c(
    "selected_dataset_lineage_program_rows",
    "IFN_alpha_gamma_all_positive",
    "IFN_alpha_gamma_all_FDR_below_0.05",
    "SPECIAL_CD8T_allograft_not_positive",
    "SPECIAL_CD8T_allograft_not_significant",
    "contains_all_18_unique_combinations",
    "NES_inside_color_limits"
  ),
  observed = c(
    as.character(nrow(plot_data)),
    paste0(sum(ifn_rows & plot_data$NES > 0), "/12"),
    paste0(sum(ifn_rows & plot_data$significant_FDR005), "/12"),
    as.character(any(plot_data$cohort == "SPECIAL BT" &
                     plot_data$lineage == "CD8T" &
                     plot_data$pathway == pathways[3] & plot_data$NES < 0)),
    as.character(any(plot_data$cohort == "SPECIAL BT" &
                     plot_data$lineage == "CD8T" &
                     plot_data$pathway == pathways[3] & !plot_data$significant_FDR005)),
    as.character(!anyDuplicated(
      paste(plot_data$cohort, plot_data$lineage, plot_data$pathway)
    )),
    as.character(all(abs(plot_data$NES) <= 3.8))
  ),
  pass = c(
    nrow(plot_data) == 18L,
    sum(ifn_rows & plot_data$NES > 0) == 12L,
    sum(ifn_rows & plot_data$significant_FDR005) == 12L,
    any(plot_data$cohort == "SPECIAL BT" &
          plot_data$lineage == "CD8T" & plot_data$pathway == pathways[3] &
          plot_data$NES < 0),
    any(plot_data$cohort == "SPECIAL BT" &
          plot_data$lineage == "CD8T" & plot_data$pathway == pathways[3] &
          !plot_data$significant_FDR005),
    anyDuplicated(paste(plot_data$cohort, plot_data$lineage, plot_data$pathway)) == 0L,
    all(abs(plot_data$NES) <= 3.8)
  ),
  stringsAsFactors = FALSE
)
if (!all(qa$pass)) stop("Figure 6C QA failed: ", paste(qa$check[!qa$pass], collapse = "; "))

# Save plotdata and QA before calling any graphics devices.
stem <- "Fig6C_SE7_crosscohort_IFN_Hallmark_v3"
utils::write.table(
  plot_data, file.path(output_dir, "Fig6C_plotdata_v3.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE, na = ""
)
utils::write.table(
  qa, file.path(output_dir, "Fig6C_summary_QA_v3.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

# ============================================================
# 4. Compact manuscript panel, not a full-width standalone figure
# ============================================================
HAS_CAIRO <- isTRUE(capabilities("cairo"))
IS_MAC <- identical(unname(Sys.info()["sysname"]), "Darwin")
HAS_QUARTZ <- IS_MAC && isTRUE(capabilities("aqua"))
PLOT_FONT <- if (HAS_CAIRO || HAS_QUARTZ) "Arial" else "sans"

p <- ggplot(plot_data, aes(x = lineage, y = program, fill = NES)) +
  geom_tile(width = 0.96, height = 0.88, color = "white", linewidth = 0.8) +
  geom_text(aes(label = label, color = label_color),
            family = PLOT_FONT, fontface = "plain", size = 2.25) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = "#386C9B", mid = "#F4F4F3", high = "#B94343",
    midpoint = 0, limits = c(-3.8, 3.8),
    breaks = c(-3, 0, 3), name = "NES"
  ) +
  facet_grid(. ~ cohort) +
  labs(x = NULL, y = NULL,
       caption = "* FDR < 0.05; allograft rejection not strictly replicated.") +
  guides(fill = guide_colorbar(
    barwidth = grid::unit(16, "mm"),
    barheight = grid::unit(2.5, "mm"),
    title.position = "left", title.hjust = 0.5,
    ticks.colour = "#666666"
  )) +
  theme_minimal(base_family = PLOT_FONT, base_size = 7) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 7, color = "#222222", margin = margin(t = 1.2)),
    axis.text.y = element_text(size = 7, color = "#222222"),
    axis.ticks = element_blank(),
    strip.background = element_rect(fill = "#F2F3F4", color = NA),
    strip.text = element_text(size = 7, face = "bold", margin = margin(1.5, 1.5, 1.5, 1.5)),
    panel.spacing.x = grid::unit(2.2, "mm"),
    legend.position = "bottom",
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6.5),
    legend.margin = margin(0, 0, 0, 0),
    plot.caption = element_text(size = 6.1, color = "#555555", hjust = 0,
                                margin = margin(t = 1.2)),
    plot.margin = margin(2.2, 2.2, 2.0, 2.4, unit = "mm")
  )

FIG_W_MM <- 80
FIG_H_MM <- 55
out_pdf <- file.path(output_dir, paste0(stem, ".pdf"))
out_png <- file.path(output_dir, paste0(stem, ".png"))
out_svg <- file.path(output_dir, paste0(stem, ".svg"))

# Cairo/Quartz instead of base pdf() avoids the macOS Arial 'invalid font type' error.
write_pdf <- function(plot_obj) {
  if (HAS_CAIRO) {
    grDevices::cairo_pdf(
      filename = out_pdf, width = FIG_W_MM / 25.4, height = FIG_H_MM / 25.4,
      family = PLOT_FONT, bg = "white", onefile = TRUE
    )
  } else if (HAS_QUARTZ) {
    grDevices::quartz(
      type = "pdf", file = out_pdf, width = FIG_W_MM / 25.4,
      height = FIG_H_MM / 25.4, family = PLOT_FONT
    )
  } else {
    grDevices::pdf(
      file = out_pdf, width = FIG_W_MM / 25.4,
      height = FIG_H_MM / 25.4, family = "Helvetica", useDingbats = FALSE
    )
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  print(plot_obj)
}

write_png <- function(plot_obj) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(out_png, width = FIG_W_MM, height = FIG_H_MM,
                  units = "mm", res = 600, background = "white")
  } else if (HAS_CAIRO) {
    grDevices::png(out_png, width = FIG_W_MM / 25.4,
                   height = FIG_H_MM / 25.4, units = "in", res = 600,
                   type = "cairo", bg = "white")
  } else if (HAS_QUARTZ) {
    grDevices::png(out_png, width = FIG_W_MM / 25.4,
                   height = FIG_H_MM / 25.4, units = "in", res = 600,
                   type = "quartz", bg = "white")
  } else {
    grDevices::png(out_png, width = FIG_W_MM / 25.4,
                   height = FIG_H_MM / 25.4, units = "in", res = 600,
                   bg = "white")
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  print(plot_obj)
}

write_pdf(p)
write_png(p)
if (requireNamespace("svglite", quietly = TRUE)) {
  svglite::svglite(out_svg, width = FIG_W_MM / 25.4,
                   height = FIG_H_MM / 25.4, bg = "white")
  print(p)
  grDevices::dev.off()
}

writeLines(c(
  "Figure 6C v3 plotting QA",
  paste0("Source file: ", normalizePath(input_file, winslash = "/", mustWork = TRUE)),
  "Selection: SE7 CD4T/CD8T/Macrophage; IFN-alpha, IFN-gamma, allograft rejection.",
  "Two cohorts: GSE294273 and SPECIAL BT; 18 fixed NES/FDR values.",
  "Both IFN programs: positive and FDR < 0.05 in all six lineage-by-cohort combinations.",
  "Allograft rejection: descriptive supporting context only; SPECIAL CD8T not replicated.",
  "C3 and C4 NES reflect independent lineage-matched GSEA results.",
  "Numbers in tiles = NES; * denotes source FDR < 0.05.",
  "Red = positive NES; blue = negative NES.",
  "No new GSEA, significance tests or corrected p-values were calculated.",
  paste0("Graphic font: ", PLOT_FONT),
  paste0("Output: ", output_dir)
), file.path(output_dir, "Fig6C_QA_v3.txt"))

message("Figure 6C completed: ", output_dir)
message("PDF: ", out_pdf)
message("PNG: ", out_png)
message("plotdata and QA saved alongside images.")
