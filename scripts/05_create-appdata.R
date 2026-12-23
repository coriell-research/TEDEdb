#!/usr/bin/env Rscript
# Create combined metadata SummarizedExperiment objects
#
# This script will import all SE files from each experiment and extract the DE
# results into a single SummarizedExperiment object used as the backend database
# for the Shiny app. Metadata information, annotated manually in Excel, is read
# in and aligned with columns of the imported DE data to create a finalized SE
# object.
#
# Output (appdata/se.qs2, read with qs2::qs_read):
#   assays     logFC, z, P.Value, adj.P.Val, SE (plain double matrices,
#              features x contrasts). Features not tested in a contrast are NA
#              in ALL assays; nothing is imputed.
#   metadata   AveExpr_bp: features x BioProject matrix of AveExpr (constant
#              across the contrasts of a BioProject);
#              gene_sets: MSigDB collections for GSEA (h, c2, c5, c6, c7), each
#              a named list of gene symbols restricted to the SE's genes
#              (built with msigdbr, see build_gene_sets() in helpers.R);
#              build: provenance, including the MSigDB release.
#
# ----------------------------------------------------------------------------
message("Loading libraries...")
suppressPackageStartupMessages(library(here))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(SummarizedExperiment))
suppressPackageStartupMessages(library(data.table))
source(here("scripts", "helpers.R"))
N_CORES <- 32


message("Getting all processed SummarizedExperiment files...")
se_files <- list.files(
  path = here("bioprojects"),
  pattern = "^se\\.rds$",
  recursive = TRUE,
  full.names = TRUE
)
names(se_files) <- str_extract(se_files, "PRJ(NA|EB|DB)[0-9]+")
stopifnot(
  "no se.rds files found under bioprojects/" = length(se_files) > 0,
  "could not extract a BioProject id from some se.rds paths" = !anyNA(names(se_files)),
  "more than one se.rds per BioProject" = !anyDuplicated(names(se_files))
)
message("Found ", length(se_files), " results.")


# Read every SE once: DE results, sample metadata and contrast membership -----

message("Extracting DE data, sample metadata and contrasts from SummarizedExperiments...")
info <- safe_map(se_files, read_project, N_CORES)

de <- rbindlist(
  lapply(info, `[[`, "de"),
  idcol = "BioProject",
  use.names = TRUE
)
biosample_dt <- prepareBiosamples(lapply(info, `[[`, "cd"))
cm_dt <- prepareContrasts(lapply(info, `[[`, "cm"))
rm(info)
invisible(gc())

# Add new column as unique identifier "id"
de[, id := str_c(BioProject, contrast, sep = ".")]
stopifnot(
  "duplicate feature/contrast rows in DE table" = !anyDuplicated(de, by = c("feature_id", "id"))
)

# Library strategy / outlier ids come from fit$contrasts colnames, DE ids from
# the de table's 'contrast' column: report any contrast where these disagree
no_fit <- setdiff(de[, unique(id)], cm_dt[, unique(id)])
if (length(no_fit) > 0) {
  warning(
    length(no_fit),
    " DE contrast id(s) are not columns of fit$contrasts (library type and ",
    "outlier flags will be missing), e.g. ",
    paste(head(no_fit, 5), collapse = ", "),
    call. = FALSE
  )
}


# Read in contrast-level metadata files --------------------------------------

message("Reading in contrast-level metadata...")
metafile <- here("appdata", "contrast-metadata - metadata.tsv")
drugfile <- here("appdata", "contrast-metadata - drugs.tsv")
cellfile <- here("appdata", "contrast-metadata - cells.tsv")

meta_files <- c(metafile, drugfile, cellfile)
missing_files <- meta_files[!file.exists(meta_files)]
if (length(missing_files) > 0) {
  stop("Missing contrast metadata file(s): ", paste(missing_files, collapse = ", "))
}
metadata <- fread(metafile)
drugs <- fread(drugfile)
cells <- fread(cellfile)

lib_strategies <- getLibraryStrategy(
  biosample_dt,
  cm_dt,
  unmapped_file = here("appdata", "unmapped-contrasts.tsv")
)

# Which IDs are annotated in the metadata?
analyzed_ids <- de[, unique(id)]
annotated_ids <- metadata[, unique(id)]
missing_annotation <- setdiff(analyzed_ids, annotated_ids)
missing_data <- setdiff(annotated_ids, analyzed_ids)

if (length(missing_annotation) > 0) {
  message(
    "There are ",
    length(missing_annotation),
    " IDs without an annotation!"
  )
  message("Writing these IDs to: appdata/missing-annotations.tsv")
  fwrite(
    data.table(id = missing_annotation),
    here("appdata", "missing-annotations.tsv"),
    sep = "\t"
  )
}

if (length(missing_data) > 0) {
  message("There are ", length(missing_data), " IDs annotated without data!")
  message("Writing these IDs to: appdata/missing-data.tsv")
  fwrite(
    data.table(id = missing_data),
    here("appdata", "missing-data.tsv"),
    sep = "\t"
  )
}

# Duplicate keys in the lookup sheets would multiply metadata rows in the joins
stopifnot(
  "duplicate 'id' in the metadata sheet" = !anyDuplicated(metadata$id),
  "duplicate 'treatment' in the drugs sheet" = !anyDuplicated(drugs$treatment),
  "duplicate 'cell_line' in the cells sheet" = !anyDuplicated(cells$cell_line)
)

# Report the contrasts that the inner joins below will drop
bad_drug <- metadata[!drugs, on = "treatment", .(id, reason = "treatment", value = treatment)]
bad_cell <- metadata[!cells, on = "cell_line", .(id, reason = "cell_line", value = cell_line)]
dropped <- rbind(bad_drug, bad_cell)
if (nrow(dropped) > 0) {
  message(
    "Inner joins drop ",
    uniqueN(dropped$id),
    " annotated IDs whose treatment / cell_line is not in the drugs / cells sheets!"
  )
  message("Writing these IDs to: appdata/dropped-by-join.tsv")
  fwrite(dropped, here("appdata", "dropped-by-join.tsv"), sep = "\t")
}

message("Inner joining metadata onto differential expression data...")
metadata <- metadata[drugs, on = "treatment", nomatch = 0L]
metadata <- metadata[cells, on = "cell_line", nomatch = 0L]
stopifnot("joins duplicated metadata ids" = !anyDuplicated(metadata$id))

# Library strategies need left join
metadata <- merge(metadata, lib_strategies, by = "id", all.x = TRUE)

message("Flagging contrasts with potential outliers...")
outliers <- getOutlierContrasts(biosample_dt, cm_dt)
metadata[, `:=`(
  outlier_avg_frag_length_mean = id %chin%
    outliers$outlier_avg_frag_length_mean,
  outlier_avg_frag_length_sd = id %chin% outliers$outlier_avg_frag_length_sd,
  outlier_avg_num_eq_classes = id %chin% outliers$outlier_avg_num_eq_classes,
  outlier_avg_num_processed = id %chin% outliers$outlier_avg_num_processed,
  outlier_avg_num_mapped = id %chin% outliers$outlier_avg_num_mapped,
  outlier_avg_num_decoy_fragments = id %chin%
    outliers$outlier_avg_num_decoy_fragments,
  outlier_avg_num_dovetail_fragments = id %chin%
    outliers$outlier_avg_num_dovetail_fragments,
  outlier_avg_num_fragments_filtered_vm = id %chin%
    outliers$outlier_avg_num_fragments_filtered_vm,
  outlier_avg_num_alignments_below_threshold_vm = id %chin%
    outliers$outlier_avg_num_alignments_below_threshold_vm,
  outlier_avg_percent_mapped = id %chin% outliers$outlier_avg_percent_mapped
)]

# Create a single catch-all flag
metadata[,
  outlier_flags := getOutlierFlags(.SD),
  .SDcols = names(metadata) %like% "outlier"
]
metadata[outlier_flags == "", outlier_flags := "None"]

# Contrasts none of whose fit$contrasts groups map to a BioSample (designs other
# than ~0 + group) could not be checked: label them instead of "None"
assessed_ids <- merge(cm_dt, unique(biosample_dt[, .(group_id)]), by = "group_id")[, unique(id)]
not_assessed <- !metadata$id %chin% assessed_ids
if (any(not_assessed)) {
  message(
    sum(not_assessed),
    " contrasts could not be assessed for outliers (outlier_flags = 'Not assessed')."
  )
  metadata[not_assessed, outlier_flags := "Not assessed"]
}

# Remove the intermediate columns
metadata[, `:=`(
  outlier_avg_frag_length_mean = NULL,
  outlier_avg_frag_length_sd = NULL,
  outlier_avg_num_eq_classes = NULL,
  outlier_avg_num_processed = NULL,
  outlier_avg_num_mapped = NULL,
  outlier_avg_num_decoy_fragments = NULL,
  outlier_avg_num_dovetail_fragments = NULL,
  outlier_avg_num_fragments_filtered_vm = NULL,
  outlier_avg_num_alignments_below_threshold_vm = NULL,
  outlier_avg_percent_mapped = NULL
)]


# Shape into matrices --------------------------------------------------------

message("Creating assay data from differential expression results...")
# Untested features stay NA in every assay (no imputation); modules that need
# complete data (PCA / UMAP) impute after subsetting.
assay_cols <- c("logFC", "z", "P.Value", "adj.P.Val", "SE")
assays <- long_to_matrices(de, rows = "feature_id", cols = "id", vals = assay_cols)


# Create SummarizedExperiment object of DE results ---------------------------

setDF(metadata, rownames = metadata$id)
keep <- intersect(colnames(assays[[1]]), rownames(metadata))
metadata <- metadata[keep, ]
assays <- lapply(assays, \(x) x[, keep, drop = FALSE])
stopifnot(
  "rownames of metadata do not match colnames of matrices!" = all(
    colnames(assays[[1]]) == rownames(metadata)
  )
)

# AveExpr is constant within a BioProject: store it once per BioProject
# (features x BioProject) instead of once per contrast. The app maps contrasts
# to columns of this matrix through colData$experiment.
bp_of_id <- unique(de[, .(id, BioProject)])
col_bp <- bp_of_id$BioProject[match(keep, bp_of_id$id)]
stopifnot(
  "colData is missing the 'experiment' (BioProject) column" = "experiment" %in% names(metadata),
  "colData$experiment does not match the BioProject of the DE results" = identical(
    as.character(metadata$experiment),
    col_bp
  )
)
ave_expr_bp <- collapse_ave_expr(
  de,
  row_levels = rownames(assays[[1]]),
  bioprojects = unique(col_bp)
)
rm(de)
invisible(gc())

message(
  "Creating final SummarizedExperiment object from differential expression results..."
)
se <- SummarizedExperiment(assays = assays, colData = metadata)
rm(assays)


# Create rowData -------------------------------------------------------------

# Gene lengths for GENCODE v26 protein-coding genes (the annotation used by
# REdiscoverTE). This file is produced by
# analysis/scripts/01_gene-length-annotation.qmd, which writes it to
# analysis/results/data-files/01/; copy it into annotation/ before running.
gene_length_file <- here("resources", "v26-gene-length-annotation.tsv")
if (!file.exists(gene_length_file)) {
  stop(
    "Gene length annotation not found: ",
    gene_length_file,
    "\nGenerate it with analysis/scripts/01_gene-length-annotation.qmd and copy ",
    "analysis/results/data-files/01/v26-gene-length-annotation.tsv into annotation/."
  )
}
gene_lengths <- fread(gene_length_file)
gene_lengths <- gene_lengths[gene_type == "protein_coding"]

rd <- data.table(feature_name = rownames(se))
rd <- merge(
  x = rd,
  y = gene_lengths,
  by.x = "feature_name",
  by.y = "gene_name",
  all.x = TRUE
)

# Some gene names are replicated and need to be collapsed (mostly double annotated on PAR Y)
rd <- rd[!gene_id %like% "PAR_Y"]

# Select the longest of the gene_ids to keep
multi <- rd[, .N, by = feature_name][N > 1][, feature_name]
all_ids <- rd[feature_name %chin% multi, unique(gene_id)]
keep_ids <- rd[feature_name %chin% multi][
  order(feature_name, -total_gene_length)
][,
  head(.SD, n = 1),
  by = feature_name
][, gene_id]

drop_ids <- setdiff(all_ids, keep_ids)
rd <- rd[!gene_id %chin% drop_ids]
stopifnot("duplicate feature names in rowData" = !anyDuplicated(rd$feature_name))

# Add feature type labels and separate TE information.
# Genes are the features that joined to the protein-coding gene annotation;
# everything else must be a TE named "class.family.subfamily". (The old rule,
# "name has two dots", gives the same split on the current data: all TEs have
# exactly two dots and no annotated gene does.)
rd[, feature_type := fifelse(is.na(gene_id), "TE", "Gene")]
te_parts <- lengths(strsplit(rd[feature_type == "TE", feature_name], ".", fixed = TRUE))
if (any(te_parts != 3L)) {
  stop(
    "Features without a gene annotation that are not TE names (class.family.subfamily): ",
    paste(head(rd[feature_type == "TE"][te_parts != 3L, feature_name], 10), collapse = ", ")
  )
}
rd[
  feature_type == "TE",
  c("class", "family", "subfamily") := tstrsplit(feature_name, ".", fixed = TRUE)
]
gene_2dots <- rd[feature_type == "Gene" & feature_name %like% "\\..*\\.", feature_name]
if (length(gene_2dots) > 0) {
  warning(
    "Annotated gene names with two or more dots (classified as Gene, the old name rule ",
    "would have called them TE): ",
    paste(head(gene_2dots, 10), collapse = ", "),
    call. = FALSE
  )
}

setDF(rd, rownames = rd$feature_name)
rd$feature_name <- NULL

rd <- rd[rownames(se), ]
stopifnot(
  "rownames(rowData) != rownames(se)" = all(rownames(rd) == rownames(se)),
  "features lost from rowData (feature_type is NA)" = !anyNA(rd$feature_type)
)
rowData(se) <- cbind(rowData(se), rd)


# MSigDB gene sets for GSEA --------------------------------------------------

message("Building MSigDB gene sets for GSEA (msigdbr)...")
gene_sets <- build_gene_sets(rownames(se)[rowData(se)$feature_type == "Gene"])
message("MSigDB ", gene_sets$version$msigdb, ":")
print(gene_sets$version$n_sets)

# (assigned as a whole list: 'metadata' is also the contrast metadata data.frame above)
metadata(se) <- list(
  AveExpr_bp = ave_expr_bp,
  gene_sets = gene_sets$sets,
  build = list(
    date = Sys.Date(),
    gencode = "v26",
    gene_sets = gene_sets$version,
    session = utils::sessionInfo()
  )
)
rm(gene_sets)


# Save finalized object ------------------------------------------------------

out_file <- here("appdata", "se.qs2")
message("Saving in-memory SE for database backend: ", out_file)
qs2::qs_save(se, out_file, nthreads = N_CORES)
message("Appdata creation complete.")
message("Done.")
