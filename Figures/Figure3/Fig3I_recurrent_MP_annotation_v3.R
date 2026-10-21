#!/usr/bin/env Rscript
rm(list=ls()); gc()

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

# Fig3I_recurrent_MP_annotation_v4.R
# Plotting only: frozen M5 outputs -> publication figure.
# No NMF/scRNA annotation/ORA is recalculated.

BASE <- "./SE_metastasis"
M5_ROOT <- file.path(
  BASE,"results","01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_3_biological_anchoring"
)

MP_DIR <- file.path(M5_ROOT,"M5_Bio_2_2B_GSE272362_final_T12_MP_v1")
CELL_DIR <- file.path(M5_ROOT,"M5_Bio_3_2_GSE272362_MP_cellular_annotation_v1")
FUNC_DIR <- file.path(M5_ROOT,"M5_Bio_3_3_GSE272362_MP_functional_annotation_v1")

MP_GENE_FILE <- file.path(MP_DIR,"tables","T12_final_MP_top50_genes.tsv")
CELL_SUMMARY_FILE <- file.path(CELL_DIR,"tables","MP_cellular_annotation_evidence_summary.tsv")
HALLMARK_FILE <- file.path(FUNC_DIR,"tables","Hallmark_compact_MP_annotation.tsv")

OUT_DIR <- file.path(BASE,"Figures","Figure 3","Figure 3I")
dir.create(OUT_DIR,recursive=TRUE,showWarnings=FALSE)

MP_ORDER <- c(
  "PT_MP01","PT_MP02","PT_MP03","PT_MP04","PT_MP05",
  "HM_MP01","HM_MP02","HM_MP03","HM_MP04"
)

req <- c(MP_GENE_FILE,CELL_SUMMARY_FILE,HALLMARK_FILE)
if(any(!file.exists(req))){
  stop("Missing frozen input(s):\n",paste(req[!file.exists(req)],collapse="\n"))
}

mp_genes <- fread(MP_GENE_FILE)
cell_summary <- fread(CELL_SUMMARY_FILE)
hallmark <- fread(HALLMARK_FILE)

cat("\n[QA] top50:",nrow(mp_genes),"rows\n")
cat("[QA] cellular summary:",nrow(cell_summary),"rows\n")
cat("[QA] Hallmark:",nrow(hallmark),"rows\n")

# ------------------------------------------------------------------
# Locate quantitative scRNA score table by schema, only inside
# frozen M5-Bio.3.2 tables directory.
# ------------------------------------------------------------------
find_cell_score_table <- function(dir){
  fs <- list.files(dir,pattern="\\.tsv$",full.names=TRUE)

  if(length(fs)==0){
    stop("No TSV files found in: ",dir)
  }

  valid <- character()

  for(f in fs){

    x <- tryCatch(
      fread(f,showProgress=FALSE),
      error=function(e) NULL
    )

    if(is.null(x)) next

    nm <- names(x)

    schema_ok <- all(c("MP_ID","Group","AnnotationLayer") %in% nm) &&
      any(c("MeanScore","MedianScore") %in% nm)

    if(!schema_ok) next

    layers <- unique(tolower(trimws(as.character(x$AnnotationLayer))))

    if("primary15" %in% layers){
      valid <- c(valid,f)
      cat(
        "[QA] primary15 candidate:",
        basename(f),
        " | layers:",
        paste(sort(unique(layers)),collapse=", "),
        "\n"
      )
    }
  }

  if(length(valid)==0){
    stop(
      paste0(
        "No quantitative cellular-score TSV containing AnnotationLayer == 'primary15' ",
        "was found in:\n",dir,"\n\n",
        "Please inspect files in that directory."
      )
    )
  }

  # Prefer filename explicitly containing primary15.
  preferred <- valid[
    grepl("primary15",basename(valid),ignore.case=TRUE)
  ]

  chosen <- if(length(preferred)>0) preferred[1] else valid[1]

  cat("[QA] cellular score table selected:",chosen,"\n")

  out <- fread(chosen,showProgress=FALSE)

  # hard QA: never silently accept broad9/secondary25-only tables
  if(!"primary15" %in% tolower(trimws(as.character(out$AnnotationLayer)))){
    stop("Internal QA failed: selected table does not contain primary15.")
  }

  out
}

cell_score <- find_cell_score_table(file.path(CELL_DIR,"tables"))

# ------------------------------------------------------------------
# Representative feature genes: first 5 genes of each frozen top50 MP.
# ------------------------------------------------------------------
if(!"MP_ID" %in% names(mp_genes)) stop("MP_ID missing from top50 file.")

gene_candidates <- c("Gene","gene","GeneSymbol","gene_symbol","Symbol","Feature")
gene_col <- gene_candidates[gene_candidates %in% names(mp_genes)][1]
if(is.na(gene_col)) stop("Cannot identify gene column in top50 MP table.")

rank_candidates <- c("Rank","rank","ConsensusRank","GeneRank","FeatureRank")
rank_col <- rank_candidates[rank_candidates %in% names(mp_genes)][1]

mp_genes[,MP_ID:=as.character(MP_ID)]
mp_genes <- mp_genes[MP_ID %in% MP_ORDER]

if(!is.na(rank_col)){
  setorderv(mp_genes,c("MP_ID",rank_col),c(1,1))
}

gene_plot <- mp_genes[,head(.SD,4),by=MP_ID]
gene_plot <- gene_plot[
  ,
  .(
    RepresentativeGenes = {
      g <- get(gene_col)
      paste0(
        paste(g[1:min(2, length(g))], collapse = "   "),
        if (length(g) > 2) paste0("\n", paste(g[3:min(4, length(g))], collapse = "   ")) else ""
      )
    }
  ),
  by = MP_ID
]

# ------------------------------------------------------------------
# Primary 15-class cellular identity.
# Use equal-dataset median only as a plotting aggregation when
# dataset-stratified rows are present.
# ------------------------------------------------------------------
need <- c("MP_ID","Group","AnnotationLayer")
if(!all(need %in% names(cell_score))){
  stop("Cell score table lacks: ",paste(setdiff(need,names(cell_score)),collapse=", "))
}

score_col <- if("MeanScore" %in% names(cell_score)) "MeanScore" else "MedianScore"

cell_score[,MP_ID:=as.character(MP_ID)]
cell_score[,Group:=as.character(Group)]
cell_score[,AnnotationLayer:=as.character(AnnotationLayer)]

cell15 <- cell_score[
  MP_ID %in% MP_ORDER & tolower(AnnotationLayer)=="primary15"
]
if(nrow(cell15)==0) stop("No primary15 rows found.")

cell15_plot <- cell15[,.(Score=median(get(score_col),na.rm=TRUE)),
                      by=.(MP_ID,Group)]

# row-wise z normalization for visualization only
cell15_plot[,ScoreZ:={
  s <- sd(Score,na.rm=TRUE)
  if(!is.finite(s) || s==0) rep(0,.N)
  else (Score-mean(Score,na.rm=TRUE))/s
},by=MP_ID]

# Preserve all 15 cell classes, ordered by maximum positive association.
group_order <- cell15_plot[,.(mx=max(ScoreZ,na.rm=TRUE)),by=Group][order(-mx)]$Group
cell15_plot[,Group:=factor(Group,levels=group_order)]

# ------------------------------------------------------------------
# Hallmark: first two compact nonredundant terms per MP.
# ------------------------------------------------------------------
need_h <- c("MP_ID","CompactRank","Term","OverlapCount","FoldEnrichment","FDR")
if(!all(need_h %in% names(hallmark))){
  stop("Hallmark table lacks: ",
       paste(setdiff(need_h,names(hallmark)),collapse=", "))
}

hallmark[,MP_ID:=as.character(MP_ID)]
hm_plot <- hallmark[
  MP_ID %in% MP_ORDER & CompactRank<=2 & is.finite(FDR) & FDR<0.05
]
if(nrow(hm_plot)==0) stop("No compact Hallmark terms remain.")

clean_term <- function(x){
  x <- sub("^HALLMARK_","",x)
  x <- gsub("_"," ",x)
  tools::toTitleCase(tolower(x))
}
hm_plot[,Hallmark:=clean_term(Term)]

# Display-only abbreviations for long Hallmark names.
hm_plot[
  Hallmark == "Epithelial Mesenchymal Transition",
  Hallmark := "EMT"
]
hm_plot[
  Hallmark == "Estrogen Response Early",
  Hallmark := "Estrogen response early"
]
hm_plot[
  Hallmark == "Kras Signaling Up",
  Hallmark := "KRAS signaling up"
]

hm_plot[,neglog10FDR:=pmin(-log10(FDR),30)]

term_order <- hm_plot[,.(minrank=min(CompactRank),sig=max(neglog10FDR)),
                      by=Hallmark][order(minrank,-sig)]$Hallmark
hm_plot[,Hallmark:=factor(Hallmark,levels=rev(term_order))]

# ------------------------------------------------------------------
# Common MP row order.
# ------------------------------------------------------------------
mp_levels <- rev(MP_ORDER)
gene_plot[,MP_ID:=factor(MP_ID,levels=mp_levels)]
cell15_plot[,MP_ID:=factor(MP_ID,levels=mp_levels)]
hm_plot[,MP_ID:=factor(MP_ID,levels=mp_levels)]

# ------------------------------------------------------------------
# Left: MP names + representative feature genes
# ------------------------------------------------------------------
p_gene <- ggplot(gene_plot,aes(x=0,y=MP_ID)) +
  geom_text(
    aes(label=RepresentativeGenes),
    hjust=0,
    family="Arial",
    size=1.72,
    lineheight=0.92
  ) +
  annotate(
    "text",
    x = 0,
    y = 9.45,
    label = "Primary tumor",
    hjust = 0,
    family = "Arial",
    fontface = "bold",
    size = 2.15
  ) +
  annotate(
    "text",
    x = 0,
    y = 4.35,
    label = "Liver metastasis",
    hjust = 0,
    family = "Arial",
    fontface = "bold",
    size = 2.15
  ) +
  scale_y_discrete(limits=mp_levels,drop=FALSE) +
  coord_cartesian(xlim=c(0,1.05),clip="off") +
  labs(x=NULL,y=NULL,title="Representative MP genes") +
  theme_void(base_family="Arial") +
  theme(
    plot.title=element_text(size=7,face="bold",hjust=0),
    axis.text.y=element_text(size=6,colour="black",hjust=1),
    plot.margin=margin(4,7,4,3)
  )

# ------------------------------------------------------------------
# Middle: quantitative scRNA primary15 identity landscape
# ------------------------------------------------------------------
zlim <- quantile(abs(cell15_plot$ScoreZ),0.98,na.rm=TRUE)
if(!is.finite(zlim) || zlim<=0) zlim <- 2

p_cell <- ggplot(cell15_plot,aes(x=Group,y=MP_ID,fill=ScoreZ)) +
  geom_tile(colour="white",linewidth=0.22) +
  geom_hline(yintercept=4.5,linewidth=0.35,colour="grey35") +
  scale_fill_gradient2(
    low="#2166AC",
    mid="white",
    high="#B2182B",
    midpoint=0,
    limits=c(-zlim,zlim),
    oob=squish,
    name="Relative\nMP score"
  ) +
  scale_y_discrete(limits=mp_levels,drop=FALSE) +
  labs(x=NULL,y=NULL,title="scRNA cellular identity") +
  theme_classic(base_family="Arial",base_size=6) +
  theme(
    plot.title=element_text(size=7,face="bold",hjust=0),
    axis.text.x=element_text(size=5.5,angle=55,hjust=1,vjust=1),
    axis.text.y=element_blank(),
    axis.ticks=element_blank(),
    axis.line=element_blank(),
    legend.title=element_text(size=6),
    legend.text=element_text(size=5.5),
    legend.key.height=unit(13,"mm"),
    plot.margin=margin(4,5,4,5)
  )

# ------------------------------------------------------------------
# Right: Hallmark ORA dot plot
# ------------------------------------------------------------------
p_func <- ggplot(hm_plot,aes(x=Hallmark,y=MP_ID)) +
  geom_point(
    aes(size=OverlapCount,fill=neglog10FDR),
    shape=21,
    colour="grey25",
    stroke=0.22
  ) +
  geom_hline(yintercept=4.5,linewidth=0.35,colour="grey35") +
  scale_fill_gradient(
    low="#F7FBFF",
    high="#A50F15",
    name=expression(-log[10](FDR))
  ) +
  scale_size_continuous(
    range=c(1.0,3.7),
    breaks=c(5,15,25),
    name="Gene\noverlap"
  ) +
  scale_y_discrete(limits=mp_levels,drop=FALSE) +
  labs(x=NULL,y=NULL,title="Hallmark annotation") +
  theme_classic(base_family="Arial",base_size=6) +
  theme(
    plot.title=element_text(size=7,face="bold",hjust=0),
    axis.text.x=element_text(size=5.5,angle=55,hjust=1,vjust=1),
    axis.text.y=element_blank(),
    axis.ticks=element_blank(),
    axis.line=element_blank(),
    legend.title=element_text(size=5.8),
    legend.text=element_text(size=5.2),
    legend.key.height=unit(8,"mm"),
    legend.key.width=unit(4,"mm"),
    plot.margin=margin(4,3,4,5)
  )

# ------------------------------------------------------------------
# Combine.
# Quantitative scRNA matrix is the dominant component.
# ------------------------------------------------------------------
p_final <- p_gene + p_cell + p_func +
  plot_layout(widths=c(1.10,1.75,1.35))

pdf_out <- file.path(OUT_DIR,"Fig3I_recurrent_MP_annotation_v4.pdf")
png_out <- file.path(OUT_DIR,"Fig3I_recurrent_MP_annotation_v4.png")

ggsave(
  pdf_out,p_final,
  width=176,height=98,units="mm",
  device=cairo_pdf
)

ggsave(
  png_out,p_final,
  width=176,height=98,units="mm",
  dpi=600
)

# Save exact plotting data for audit.
fwrite(
  gene_plot,
  file.path(OUT_DIR,"Fig3I_MP_genes_plotdata_v4.tsv"),
  sep="\t"
)

fwrite(
  cell15_plot,
  file.path(OUT_DIR,"Fig3I_cellular_identity_plotdata_v4.tsv"),
  sep="\t"
)

fwrite(
  hm_plot,
  file.path(OUT_DIR,"Fig3I_Hallmark_plotdata_v4.tsv"),
  sep="\t"
)

cat("\n============================================\n")
cat("Figure 3I v4 completed\n")
cat("Output directory:\n",OUT_DIR,"\n")
cat("PDF:\n",pdf_out,"\n")
cat("PNG:\n",png_out,"\n")
cat("============================================\n")
