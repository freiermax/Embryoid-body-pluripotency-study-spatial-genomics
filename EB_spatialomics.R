# Spatial genomics workflow for transcriptome data from the GeoMx Digital Spatial Profiler
# Inputs .dcc reads .pkc probe config .xlsx metadata
# Adapted from Ortogero N, Yang Z, Griswold M, Danaher P. 2024. GeoMx tools RNA-NGS analysis
# https://bioconductor.uib.no/packages/3.19/workflows/vignettes/GeoMxWorkflows/inst/doc/GeomxTools_RNA-NGS_Analysis.html.

required_cran <- c("Matrix", "readxl", "pheatmap", "knitr", "dplyr", "tidyr", "tibble", "ggplot2", "ggrepel", "cowplot", "reshape2", "umap", "Rtsne", "scales", "lmerTest")
required_bioc <- c("NanoStringNCTools", "GeomxTools", "GeoMxWorkflows")

new_cran <- required_cran[!(required_cran %in% installed.packages()[,"Package"])]
if(length(new_cran)) install.packages(new_cran)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
new_bioc <- required_bioc[!(required_bioc %in% installed.packages()[,"Package"])]
if(length(new_bioc)) BiocManager::install(new_bioc)

suppressPackageStartupMessages({
  library(GeomxTools)
  library(GeoMxWorkflows)
  library(readxl)
  library(pheatmap)
  library(knitr)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ggrepel)
  library(cowplot)
  library(reshape2)
  library(umap)
  library(Rtsne)
  library(scales)
  library(parallel)
  library(lmerTest)
})

# Version check
if (packageVersion("GeomxTools") < "2.1" || packageVersion("GeoMxWorkflows") < "1.0.1") {
  stop("GeomxTools and GeoMxWorkflows versions must be compatible and up to date.")
}


# Adjust data directory path and annotation filename as needed
# .pkc files need to match kit used, available from GeoMx

datadir <- "C:/Users/mfrei/Genomics/Hammer/R_geomx"
DCCFiles <- dir(file.path(datadir, "dccs"), pattern = "\\.dcc$", full.names = TRUE, recursive = TRUE)
PKCFiles <- dir(file.path(datadir, "pkcs"), pattern = "\\.pkc$", full.names = TRUE, recursive = TRUE)

SampleAnnotation <- read_excel(file.path(datadir, "annotation/LabWorksheetXL.xlsx"))
SampleAnnotation$Days <- as.factor(SampleAnnotation$Days)
SampleAnnotation$Roi  <- as.factor(SampleAnnotation$Roi)

demoData <- readNanoStringGeoMxSet(
  dccFiles = DCCFiles,
  pkcFiles = PKCFiles,
  phenoData = SampleAnnotation,
  phenoDataSheet = "Template",
  phenoDataDccColName = "Sample_ID",
  protocolDataColNames = c("Aoi", "Roi"),
  experimentDataColNames = c("Panel")
)

modules <- gsub(".pkc", "", annotation(demoData))
demoData <- shiftCountsOne(demoData, useDALogic = TRUE)


# Standard segment QC/Filtering, parameters can be adjusted based on sample quality

QC_params <-
  list(minSegmentReads = 2000, # Minimum number of reads (1000)
       percentTrimmed = 80,    # Minimum % of reads trimmed (80%)
       percentStitched = 80,   # Minimum % of reads stitched (80%)
       percentAligned = 75,    # Minimum % of reads aligned (80%)
       percentSaturation = 50, # Minimum sequencing saturation (50%)
       minNegativeCount = 1,   # Minimum negative control counts (10)
       maxNTCCount = 9000,     # Maximum counts observed in NTC well (1000)
       minNuclei = 10,         # Minimum # of nuclei estimated (100)
       minArea = 1000)         # Minimum segment area (5000)
demoData <-
  setSegmentQCFlags(demoData,
                    qcCutoffs = QC_params)

# View(pData(target_demoData))

QCResults <- protocolData(demoData)[["QCFlags"]]
flag_columns <- colnames(QCResults)
QC_Summary <- data.frame(Pass = colSums(!QCResults[, flag_columns]),
                         Warning = colSums(QCResults[, flag_columns]))
QCResults$QCStatus <- apply(QCResults, 1L, function(x) {
  ifelse(sum(x) == 0L, "PASS", "WARNING")
})
QC_Summary["TOTAL FLAGS", ] <-
  c(sum(QCResults[, "QCStatus"] == "PASS"),
    sum(QCResults[, "QCStatus"] == "WARNING"))

col_by <- "Segment"

# QC Histogram plot function to evaluate segment quality
QC_histogram <- function(assay_data = NULL,
                         annotation = NULL,
                         fill_by = NULL,
                         thr = NULL,
                         scale_trans = NULL) {
  plt <- ggplot(assay_data,
                aes_string(x = paste0("unlist(`", annotation, "`)"),
                           fill = fill_by)) +
    geom_histogram(bins = 50) +
    geom_vline(xintercept = thr, lty = "dashed", color = "black") +
    theme_bw() + guides(fill = "none") +
    facet_wrap(vars(.data[[fill_by]]), nrow = 4) +
    labs(x = annotation, y = "Segments", title = annotation)
  if(!is.null(scale_trans)) {
    plt <- plt +
      scale_x_continuous(trans = scale_trans)
  }
  plt
}

# Run these historgrams as needed to evaluate QC

# QC_histogram(sData(demoData), "Trimmed (%)", col_by, 80)
# 
# QC_histogram(sData(demoData), "Stitched (%)", col_by, 80)
# 
# QC_histogram(sData(demoData), "Aligned (%)", col_by, 75)
# 
# QC_histogram(sData(demoData), "Saturated (%)", col_by, 50) +
#   labs(title = "Sequencing Saturation (%)",
#        x = "Sequencing Saturation (%)")
# 
# QC_histogram(sData(demoData), "Area", col_by, 1000, scale_trans = "log10")
# 
# QC_histogram(sData(demoData), "Nuclei", col_by, 10)

# Calculate the negative geometric means for each module
negativeGeoMeans <-
  esBy(negativeControlSubset(demoData),
       GROUP = "Module",
       FUN = function(x) {
         assayDataApply(x, MARGIN = 2, FUN = ngeoMean, elt = "exprs")
       })
protocolData(demoData)[["NegGeoMean"]] <- negativeGeoMeans

# Copy the Negative geoMeans from sData to pData
negCols <- paste0("NegGeoMean_", modules)
pData(demoData)[, negCols] <- sData(demoData)[["NegGeoMean"]]
for(ann in negCols) {
  plt <- QC_histogram(pData(demoData), ann, col_by, 1, scale_trans = "log10")
  print(plt)
}


# Check NTC values for background signal
kable(table(NTC_Count = sData(demoData)$NTC),
      col.names = c("NTC Count", "# of Segments"))

# Summarize QC process
kable(QC_Summary, caption = "QC Summary Table for each Segment", format = "simple")

# Remove flagged segments
demoData <- demoData[, QCResults$QCStatus == "PASS"]
dim(demoData)

# Probe QC

# Standard qcCutoffs parameters
# Set removeLocalOutliers to FALSE if you do not want to remove local outliers
demoData <- setBioProbeQCFlags(demoData,
                               qcCutoffs = list(minProbeRatio = 0.1,
                                                percentFailGrubbs = 20),
                               removeLocalOutliers = TRUE)

ProbeQCResults <- fData(demoData)[["QCFlags"]]

# Define QC table for Probe QC
qc_df <- data.frame(Passed = sum(rowSums(ProbeQCResults[, -1]) == 0),
                    Global = sum(ProbeQCResults$GlobalGrubbsOutlier),
                    Local = sum(rowSums(ProbeQCResults[, -2:-1]) > 0
                                & !ProbeQCResults$GlobalGrubbsOutlier))

kable(qc_df)

# Subset object to exclude all that did not pass Ratio & Global testing
ProbeQCPassed <-
  subset(demoData,
         fData(demoData)[["QCFlags"]][,c("LowProbeRatio")] == FALSE &
           fData(demoData)[["QCFlags"]][,c("GlobalGrubbsOutlier")] == FALSE)
dim(ProbeQCPassed)

demoData <- ProbeQCPassed

# Check unique targets and collapse
# Gene counts calculated as geometric mean of counts per probe
length(unique(featureData(demoData)[["TargetName"]]))
target_demoData <- aggregateCounts(demoData)
dim(target_demoData)


# LOQ & Filtering

# Standard cutoff and LOQ threshold
cutoff <- 2
minLOQ <- 2
LOQ <- data.frame(row.names = colnames(target_demoData))

for (module in modules) {
  vars <- paste0(c("NegGeoMean_", "NegGeoSD_"), module)
  if (all(vars %in% colnames(pData(target_demoData)))) {
    LOQ[, module] <- pmax(
      minLOQ,
      pData(target_demoData)[, vars[1]] * (pData(target_demoData)[, vars[2]] ^ cutoff)
    )
  }
}
pData(target_demoData)$LOQ <- LOQ

# Calculate detection matrix
LOQ_Mat <- do.call(rbind, lapply(modules, function(module) {
  ind <- fData(target_demoData)$Module == module
  t(esApply(target_demoData[ind, ], MARGIN = 1, FUN = function(x) x > LOQ[, module]))
}))
LOQ_Mat <- LOQ_Mat[fData(target_demoData)$TargetName, ]

# Sample-level gene detection rate
pData(target_demoData)$GenesDetected <- colSums(LOQ_Mat, na.rm = TRUE)
pData(target_demoData)$GeneDetectionRate <- pData(target_demoData)$GenesDetected / nrow(target_demoData)

# Keep samples with >= 15% detection rate
target_demoData <- target_demoData[, pData(target_demoData)$GeneDetectionRate >= 0.15]
LOQ_Mat <- LOQ_Mat[, colnames(target_demoData)]

# Feature-level detection rate
fData(target_demoData)$DetectedSegments <- rowSums(LOQ_Mat, na.rm = TRUE)
fData(target_demoData)$DetectionRate <- fData(target_demoData)$DetectedSegments / nrow(pData(target_demoData))

# Filter features: detection rate >= 10% or negative controls
neg_probes <- unique(subset(fData(target_demoData), CodeClass == "Negative")$TargetName)
target_demoData <- target_demoData[
  fData(target_demoData)$DetectionRate >= 0.10 | fData(target_demoData)$TargetName %in% neg_probes, 
]


# Normalization & Signal QC

target_demoData <- normalize(target_demoData, norm_method = "quant", desiredQuantile = 0.75, toElt = "q_norm")

# Remove samples with low signal-to-background ratio (Q3 / NegProbe < 2)
Stat_data <- data.frame(
  row.names = colnames(exprs(target_demoData)),
  Q3 = unlist(apply(exprs(target_demoData), 2, quantile, 0.75, na.rm = TRUE)),
  NegProbe = exprs(target_demoData)[neg_probes[1], ] # Uses primary negative probe
)
Stat_data$SB_Ratio <- Stat_data$Q3 / Stat_data$NegProbe

low_sb_samples <- rownames(Stat_data[Stat_data$SB_Ratio < 2, ])
target_demoData <- target_demoData[, !colnames(target_demoData) %in% low_sb_samples]

# Clean metadata
pData(target_demoData)$Segment <- trimws(as.character(pData(target_demoData)$Segment))
pData(target_demoData)$Days    <- trimws(as.character(pData(target_demoData)$Days))
pData(target_demoData)$Gravity <- trimws(as.character(pData(target_demoData)$Gravity))

# View(pData(target_demoData))


# Gene selection

input_mat_all <- assayDataElement(target_demoData, elt = "q_norm")

# Consensus-Stabilized Segment Differential Selection
global_stats <- data.frame(
  Gene = rownames(input_mat_all),
  Global_Mean = rowMeans(input_mat_all)
)

master_gene_list <- global_stats %>%
  mutate(
    diff_d5 = rowMeans(input_mat_all[, pData(target_demoData)$Segment == "GFP-" & pData(target_demoData)$Days == "5"], na.rm=TRUE) - 
      rowMeans(input_mat_all[, pData(target_demoData)$Segment == "GFP+" & pData(target_demoData)$Days == "5"], na.rm=TRUE),
    diff_d7 = rowMeans(input_mat_all[, pData(target_demoData)$Segment == "GFP-" & pData(target_demoData)$Days == "7"], na.rm=TRUE) - 
      rowMeans(input_mat_all[, pData(target_demoData)$Segment == "GFP+" & pData(target_demoData)$Days == "7"], na.rm=TRUE),
    Is_Segment_Consistent = sign(diff_d5) == sign(diff_d7)
  ) %>%
  filter(Global_Mean > 30, Is_Segment_Consistent == TRUE) %>%
  mutate(Total_Identity_Score = abs(diff_d5) + abs(diff_d7)) %>%
  arrange(desc(Total_Identity_Score)) %>%
  head(400) %>%
  pull(Gene)

# Pluripotency markers for anchors, always included
anchors <- c("Pou5f1", "Nanog", "Sox2", "Zfp42")
master_gene_list <- unique(c(master_gene_list, anchors))

# Global Z-Score Matrix
global_mat_log <- log2(input_mat_all[master_gene_list, ] + 1)
global_z_mat <- t(scale(t(global_mat_log)))

pdata_sub <- pData(target_demoData) %>% 
  rownames_to_column("Sample_ID") %>%
  select(Sample_ID, Segment, Days, Gravity)

avg_z_mat <- global_z_mat %>%
  as.data.frame() %>%
  rownames_to_column("Gene") %>%
  pivot_longer(-Gene, names_to = "Sample_ID", values_to = "Zscore") %>%
  left_join(pdata_sub, by = "Sample_ID") %>%
  group_by(Gene, Segment, Days, Gravity) %>% 
  summarize(MeanZ = mean(Zscore, na.rm = TRUE), .groups = "drop") %>%
  mutate(Condition = paste(Segment, Days, Gravity, sep = "|")) %>% 
  select(Gene, Condition, MeanZ) %>%
  pivot_wider(names_from = Condition, values_from = MeanZ) %>%
  column_to_rownames("Gene") %>%
  as.matrix()

# Lock row order using D5 GFP- as baseline anchor
d5_neg_cols <- grep("GFP-\\|5\\|", colnames(avg_z_mat), value = TRUE)
d5_dist <- dist(avg_z_mat[, d5_neg_cols])
master_row_order <- rownames(avg_z_mat)[hclust(d5_dist)$order]

# Heatmap plotter
plot_gravity_triple_contrast <- function(seg_val, day_val) {
  seg_val_clean <- trimws(seg_val)
  day_val_clean <- trimws(day_val)
  
  pattern <- paste0("^", gsub("\\+", "\\\\+", seg_val_clean), "\\|", day_val_clean, "\\|")
  target_cols <- grep(pattern, colnames(avg_z_mat), value = TRUE)
  if (length(target_cols) == 0) return(NULL)
  
  grav_order <- c("INC", "1g", "0g")
  existing_grav <- sapply(strsplit(target_cols, "\\|"), `[`, 3)
  target_cols_sorted <- target_cols[order(match(existing_grav, grav_order))]
  existing_grav_sorted <- existing_grav[order(match(existing_grav, grav_order))]
  
  sub_mat <- avg_z_mat[master_row_order, target_cols_sorted, drop = FALSE]
  
  ann_col_df <- data.frame(
    Gravity = factor(existing_grav_sorted, levels = grav_order),
    row.names = colnames(sub_mat)
  )
  
  heatmap_color <- colorRampPalette(c("dodgerblue4", "white", "firebrick3"))(100)
  ann_colors <- if (grepl("GFP\\+", seg_val_clean)) {
    list(Gravity = c("INC" = "#a1d99b", "1g" = "#41ab5d", "0g" = "#00441b"))
  } else {
    list(Gravity = c("INC" = "#fb6a4a", "1g" = "#cb181d", "0g" = "#52003a"))
  }
  
  pheatmap(
    mat = sub_mat, scale = "none", cluster_rows = FALSE, cluster_cols = FALSE,
    annotation_col = ann_col_df, annotation_colors = ann_colors,
    show_rownames = FALSE, show_colnames = FALSE,
    breaks = seq(-3, 3, length.out = 101), color = heatmap_color,
    main = paste(seg_val, "Day", day_val, "INC vs 1g vs 0g"),
    border_color = NA
  )
}

# Run Contrasts

plot_gravity_triple_contrast("GFP+", "5")
plot_gravity_triple_contrast("GFP+", "7")
plot_gravity_triple_contrast("GFP+", "8")

# plot_gravity_triple_contrast("GFP-", "5")
# plot_gravity_triple_contrast("GFP-", "7")
# plot_gravity_triple_contrast("GFP-", "8")


# Random intercept model for differential expression

# Generate log2-transformed normalized counts
assayDataElement(target_demoData, elt = "log_q") <- assayDataApply(
  target_demoData, 
  MARGIN = 2, 
  FUN = log, 
  base = 2, 
  elt = "q_norm"
)

# Format conditions
pData(target_demoData)$Gravity <- factor(pData(target_demoData)$Gravity, levels = c("1g", "0g", "INC"))
pData(target_demoData)$Days    <- factor(pData(target_demoData)$Days, levels = c("5", "7", "8"))
pData(target_demoData)$Segment <- factor(pData(target_demoData)$Segment) # GFP+ vs GFP-

# Use Slide as the random intercept
slide_col <- grep("slide", colnames(pData(target_demoData)), ignore.case = TRUE, value = TRUE)[1]
pData(target_demoData)$Slide   <- factor(pData(target_demoData)[[slide_col]])

# Isolate comparison to 0g, 1g, 5day, 7day until 8day INC data available
keep_samples <- pData(target_demoData)$Gravity %in% c("0g", "1g") & 
  pData(target_demoData)$Days %in% c("5", "7")

target_data_sub <- target_demoData[, keep_samples]
pData(target_data_sub) <- droplevels(pData(target_data_sub))

# Extract expression matrix
expr_mat <- assayDataElement(target_data_sub, "log_q")
metadata <- pData(target_data_sub)

# Run the model and wait
total_genes <- length(rownames(expr_mat))
message(paste("Starting model fitting across", total_genes, "genes..."))
results_list <- lapply(rownames(expr_mat), function(gene) {
  df <- metadata
  df$gene_expr <- expr_mat[gene, ]
  tryCatch({
    fit <- suppressMessages(suppressWarnings(lmer(gene_expr ~ Gravity * Segment + Days + (1 | Slide), data = df)))
    coefs <- as.data.frame(summary(fit)$coefficients)
    
    # Extract all coefficient terms for full lookup capability
    coefs$Gene <- gene
    coefs$Term <- rownames(coefs)
    return(coefs)
  }, error = function(e) {
    return(NULL)
  })
})

# Combine all model results across all terms
all_coefs <- do.call(rbind, results_list)

# Check for fits
if (is.null(all_coefs) || nrow(all_coefs) == 0) {
  stop("No valid model results were generated. Run summary(lmer(...)) on a single gene to debug.")
}

# Clean columns
all_coefs <- all_coefs %>%
  rename(PValue = `Pr(>|t|)`, SE = `Std. Error`, t_value = `t value`)


# Calculate FDR for the main Gravity0g contrast

gravity_results <- all_coefs %>%
  filter(Term == "Gravity0g") %>%
  filter(!is.na(PValue)) %>%
  mutate(FDR = p.adjust(PValue, method = "fdr")) %>%
  select(Gene, Term, Estimate, SE, df, t_value, PValue, FDR) %>%
  arrange(FDR, PValue)

# Extract Top 10 DE Genes
top10_de_genes <- head(gravity_results, 10)


# Include GOI
target_genes <- c("Pou5f1", "Nanog", "Sox2", "Zfp42")

forced_genes_results <- gravity_results %>%
  filter(tolower(Gene) %in% tolower(target_genes))

# Also extract their Segment and Interaction terms to give full context
forced_genes_all_terms <- all_coefs %>%
  filter(tolower(Gene) %in% tolower(target_genes)) %>%
  select(Gene, Term, Estimate, SE, df, t_value, PValue)


# Print Outputs

print(top10_de_genes)

print(forced_genes_results)

#print(forced_genes_all_terms)


# DE comparison

# Filter for the main effect of 0g (or change to "Gravity0g:SegmentGFP+" for the interaction)
plot_df <- all_coefs %>%
  filter(Term == "Gravity0g") %>%
  filter(!is.na(PValue)) %>%
  mutate(FDR = p.adjust(PValue, method = "fdr")) %>%
  select(Gene, Term, Estimate, SE, df, t_value, PValue, FDR) %>%
  arrange(FDR, PValue)

# Define significance thresholds, can be adjusted as desired
fdr_thr <- 0.1
p_thr   <- 0.05
fc_thr  <- 0.5

# Assign color categories
plot_df$Status <- "No Change"
plot_df$Status[plot_df$Estimate >  fc_thr & plot_df$PValue < p_thr]   <- "Marginal Up"
plot_df$Status[plot_df$Estimate >  fc_thr & plot_df$FDR    < fdr_thr] <- "Up"
plot_df$Status[plot_df$Estimate < -fc_thr & plot_df$PValue < p_thr]   <- "Marginal Down"
plot_df$Status[plot_df$Estimate < -fc_thr & plot_df$FDR    < fdr_thr] <- "Down"


# Include all genes to be explicitly labeled on plot here
goi <- c("Pou5f1", "Nanog", "Sox2", "Zfp42", "Slc6a8", "Basp1", "Sin3b", "Gsn")

# Also label top 10 DE
top_10_p <- plot_df %>% arrange(PValue) %>% head(10) %>% pull(Gene)
genes_to_label <- unique(c(goi, top_10_p))

# Assign labels (only for genes present in plot_df)
plot_df$LabelMe <- ifelse(plot_df$Gene %in% genes_to_label, as.character(plot_df$Gene), "")

# Render Volcano Plot
ggplot(plot_df, aes(x = Estimate, y = -log10(PValue), col = Status)) +
  geom_point(alpha = 0.5, size = 2.5) +
  geom_text_repel(
    aes(label = LabelMe), 
    color = "black", 
    fontface = "bold", 
    size = 3.2, 
    max.overlaps = Inf,
    box.padding = 0.4
  ) +
  geom_vline(xintercept = c(-fc_thr, fc_thr), linetype = "dotted") +
  geom_hline(yintercept = -log10(p_thr), linetype = "dotted") +
  scale_color_manual(values = c(
    "Down"          = "dodgerblue4", 
    "Marginal Down" = "skyblue2", 
    "No Change"     = "gray80", 
    "Marginal Up"   = "salmon", 
    "Up"            = "firebrick3"
  )) +
  theme_bw() + 
  labs(
    title = "Volcano Plot: Main Effect of 0g (Gravity0g)", 
    x = "Log2 Fold Change (0g vs 1g)", 
    y = "-log10 p-value"
  )


# Target Gene Scatter Comparison at maximum time elapsed (Oct4/Pou5f1 vs Gsn for differntiation marker)
day5_8_indices <- which(pData(target_demoData)$Days %in% c("5", "8"))
target_subset <- target_demoData[, day5_8_indices]

ggplot(pData(target_subset), aes(
  x = as.numeric(assayDataElement(target_subset["Pou5f1", ], elt = "q_norm")),
  y = as.numeric(assayDataElement(target_subset["Gsn", ], elt = "q_norm")),
  color = Segment
)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_x_continuous(trans = "log2") + scale_y_continuous(trans = "log2") +
  facet_wrap(~ Days) +
  theme_bw() +
  scale_color_manual(values = c("GFP+" = "dodgerblue", "GFP-" = "firebrick3")) +
  labs(x = "Pou5f1 (Oct4)", y = "Gsn (Gelsolin)", title = "Pou5f1 vs Gsn Expression")


# Dimension reduction

dim_red_data <- t(log2(assayDataElement(target_demoData, elt = "q_norm") + 1))

# UMAP
custom_umap <- umap::umap.defaults
custom_umap$random_state <- 123
pData(target_demoData)[, c("UMAP1", "UMAP2")] <- umap(dim_red_data, config = custom_umap)$layout[, 1:2]

# t-SNE
set.seed(123)
tsne_out <- Rtsne(dim_red_data, perplexity = min(15, (ncol(target_demoData) - 1) / 3))
pData(target_demoData)[, c("tSNE1", "tSNE2")] <- tsne_out$Y[, 1:2]

# Plot UMAP
ggplot(pData(target_demoData), aes(x = UMAP1, y = UMAP2, color = factor(Days))) +
  geom_point(size = 3, alpha = 0.8) + theme_bw() +
  scale_color_manual(values = c("5" = "dodgerblue4", "7" = "green", "8" = "purple")) +
  labs(title = "UMAP Projection by Timepoint")

