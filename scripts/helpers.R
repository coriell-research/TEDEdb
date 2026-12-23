# Helpers for 05_create-appdata.R
#
# Each BioProject's se.rds is read exactly once (read_project); the per-project
# pieces (DE table, sample metadata, contrast membership) are then combined and
# passed as tables to the library-strategy and outlier functions below.

# Per-project extractors (take an already-read SummarizedExperiment) ----------

extract_de <- function(se) {
  S4Vectors::metadata(se)[["de"]]
}

getSampleMetadata <- function(se) {
  data.table::as.data.table(data.frame(SummarizedExperiment::colData(se)))
}

# Extract the contrast matrix from a result SE and coerce to a long data.table
# with group member indicators
getContrasts <- function(se) {
  cm <- S4Vectors::metadata(se)$fit$contrasts
  cm <- data.table::as.data.table(cm, keep.rownames = "group")

  data.table::melt(
    cm,
    id.vars = "group",
    variable.name = "contrast",
    value.name = "is_member",
    variable.factor = FALSE
  )
}

# Read one BioProject se.rds once and return everything the builder needs
# Columns of metadata(se)$de the builder uses (others, e.g. CI.L/CI.R/t, are
# dropped early to save memory)
DE_COLS <- c("contrast", "feature_id", "logFC", "AveExpr", "z", "P.Value", "adj.P.Val", "SE")

# Read one BioProject se.rds once and return everything the builder needs.
# Fails (and safe_map names the BioProject) if the DE table or contrast matrix
# is missing or lacks a column, instead of silently dropping or NA-filling it.
read_project <- function(fpath) {
  se <- readRDS(fpath)
  de <- extract_de(se)
  if (is.null(de) || !nrow(de)) {
    stop("metadata(se)$de is missing or empty")
  }
  miss <- setdiff(DE_COLS, names(de))
  if (length(miss)) {
    stop("DE table lacks column(s): ", paste(miss, collapse = ", "))
  }
  if (is.null(S4Vectors::metadata(se)$fit$contrasts)) {
    stop("metadata(se)$fit$contrasts is missing")
  }
  de <- data.table::as.data.table(de)[, DE_COLS, with = FALSE]
  list(de = de, cd = getSampleMetadata(se), cm = getContrasts(se))
}


# Parallel map that fails loudly ---------------------------------------------

# mclapply returns a try-error (or NULL when a worker is OOM-killed) instead of
# failing; without this check whole BioProjects silently disappear.
# mc.preschedule = FALSE forks one job per element, so a failure is attributed
# to the right BioProject only (with prescheduling one error poisons every job
# sharing that core).
safe_map <- function(x, f, cores) {
  r <- parallel::mclapply(x, f, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(r, \(e) is.null(e) || inherits(e, "try-error"), logical(1))
  if (length(r) != length(x)) {
    stop("safe_map: expected ", length(x), " results, got ", length(r))
  }
  if (any(bad)) {
    nm <- if (is.null(names(x))) as.character(which(bad)) else names(x)[bad]
    msgs <- vapply(
      r[bad],
      \(e) if (is.null(e)) "NULL (worker killed?)" else trimws(as.character(e)),
      character(1)
    )
    stop(
      "safe_map: ",
      sum(bad),
      " of ",
      length(x),
      " jobs failed:\n",
      paste0("  ", nm, ": ", msgs, collapse = "\n"),
      call. = FALSE
    )
  }
  names(r) <- names(x)
  r
}


# Long -> wide ---------------------------------------------------------------

# Pivot a long table into one dense matrix per value column by preallocated
# index assignment (replaces dcast, which silently aggregates duplicates with
# length()). Rows / columns default to the sorted (C-locale) unique keys, the
# same order dcast produced.
long_to_matrices <- function(
  dt,
  rows,
  cols,
  vals,
  row_levels = sort(unique(dt[[rows]]), method = "radix"),
  col_levels = sort(unique(dt[[cols]]), method = "radix")
) {
  stopifnot(
    "duplicated row/column keys in long table" = !anyDuplicated(dt, by = c(rows, cols)),
    "row keys missing from row_levels" = all(dt[[rows]] %chin% row_levels),
    "column keys missing from col_levels" = all(dt[[cols]] %chin% col_levels)
  )
  nr <- length(row_levels)
  idx <- match(dt[[rows]], row_levels) + (match(dt[[cols]], col_levels) - 1L) * nr
  out <- lapply(vals, \(v) {
    m <- matrix(
      NA_real_,
      nrow = nr,
      ncol = length(col_levels),
      dimnames = list(row_levels, col_levels)
    )
    m[idx] <- as.double(dt[[v]])
    m
  })
  names(out) <- vals
  out
}

# AveExpr is a property of the per-BioProject fit, so it is constant across the
# contrasts of a BioProject. Collapse it to a feature x BioProject matrix.
collapse_ave_expr <- function(de, row_levels, bioprojects) {
  ave <- unique(de[, .(feature_id, BioProject, AveExpr)])
  dup <- ave[duplicated(ave, by = c("feature_id", "BioProject"))]
  if (nrow(dup)) {
    stop(
      "AveExpr is not constant within BioProject for ",
      nrow(dup),
      " feature/BioProject pairs, e.g. ",
      paste(head(unique(dup$BioProject), 5), collapse = ", ")
    )
  }
  ave <- ave[BioProject %chin% bioprojects & feature_id %chin% row_levels]
  long_to_matrices(
    ave,
    rows = "feature_id",
    cols = "BioProject",
    vals = "AveExpr",
    row_levels = row_levels,
    col_levels = bioprojects
  )[["AveExpr"]]
}


# Combined sample / contrast tables ------------------------------------------

# Bind per-project colData tables into one BioSample table
prepareBiosamples <- function(cd_list) {
  biosample_dt <- data.table::rbindlist(cd_list, fill = TRUE, idcol = "BioProject")
  biosample_dt[, group_id := paste(BioProject, group, sep = ".")]
  keep <- c(
    "BioProject",
    "BioSample",
    "group",
    "group_id",
    "salmon_version",
    "library_types",
    "avg_frag_length_mean",
    "avg_frag_length_sd",
    "avg_num_eq_classes",
    "avg_num_processed",
    "avg_num_mapped",
    "avg_num_decoy_fragments",
    "avg_num_dovetail_fragments",
    "avg_num_fragments_filtered_vm",
    "avg_num_alignments_below_threshold_vm",
    "avg_percent_mapped"
  )
  biosample_dt <- biosample_dt[, ..keep]
  # Unknown library type stays NA (not "NA" / SINGLE); NA-layout samples form
  # their own group in the by = library_layout outlier thresholds
  biosample_dt[library_types %chin% c("", "NA"), library_types := NA_character_]
  biosample_dt[,
    library_layout := data.table::fcase(
      is.na(library_types)          , NA_character_ ,
      library_types %like% "^[IOM]" , "PAIRED"      ,
      default = "SINGLE"
    )
  ]
  biosample_dt[]
}

# Bind per-project contrast membership tables, keeping only member groups
prepareContrasts <- function(cm_list) {
  cm_dt <- data.table::rbindlist(cm_list, use.names = TRUE, idcol = "BioProject")
  cm_dt <- cm_dt[is_member != 0]
  cm_dt[, id := paste(BioProject, contrast, sep = ".")]
  cm_dt[, group_id := paste(BioProject, group, sep = ".")]
  cm_dt[]
}

# Return IDs where BioSamples have been flagged as an outlier
#
# biosample_dt / cm_dt: outputs of prepareBiosamples() / prepareContrasts().
# Thresholds are global (all BioProjects pooled, split by library_layout) by
# design.
getOutlierContrasts <- function(biosample_dt, cm_dt) {
  # Work on copies: the := below would otherwise modify the caller's tables
  metadata <- data.table::copy(biosample_dt)
  cm_dt <- data.table::copy(cm_dt)

  # Compute sample-level failures based on global information
  # fmt: skip
  metadata[, `:=`(is_outlier_avg_frag_length_mean = coriell::outliers_by_mad(avg_frag_length_mean),                                
                  is_outlier_avg_frag_length_sd = coriell::outliers_by_mad(avg_frag_length_sd),                                 
                  is_outlier_avg_num_eq_classes = coriell::outliers_by_mad(log10(avg_num_eq_classes+1), direction="low"),                               
                  is_outlier_avg_num_processed = coriell::outliers_by_mad(log10(avg_num_processed+1), direction="low"),                                
                  is_outlier_avg_num_mapped = coriell::outliers_by_mad(log10(avg_num_mapped+1), direction="low"),                                      
                  is_outlier_avg_num_decoy_fragments = coriell::outliers_by_mad(log10(avg_num_decoy_fragments+1), direction="high"),                     
                  is_outlier_avg_num_dovetail_fragments = coriell::outliers_by_mad(log10(avg_num_dovetail_fragments+1), direction="high"),                  
                  is_outlier_avg_num_fragments_filtered_vm = coriell::outliers_by_mad(log10(avg_num_fragments_filtered_vm+1), direction="high"),             
                  is_outlier_avg_num_alignments_below_threshold_vm = coriell::outliers_by_mad(log10(avg_num_alignments_below_threshold_vm+1), direction="high"),
                  is_outlier_avg_percent_mapped = coriell::outliers_by_mad(avg_percent_mapped, direction="low")
                  ), by = library_layout]

  # Collect groups with samples that failed QC for some reason
  has_outlier_avg_frag_length_mean <- metadata[
    is_outlier_avg_frag_length_mean == TRUE,
    unique(group_id)
  ]
  has_outlier_avg_frag_length_sd <- metadata[
    is_outlier_avg_frag_length_sd == TRUE,
    unique(group_id)
  ]
  has_outlier_avg_num_eq_classes <- metadata[
    is_outlier_avg_num_eq_classes == TRUE,
    unique(group_id)
  ]
  has_outlier_avg_num_processed <- metadata[
    is_outlier_avg_num_processed == TRUE,
    unique(group_id)
  ]
  has_outlier_avg_num_mapped <- metadata[
    is_outlier_avg_num_mapped == TRUE,
    unique(group_id)
  ]
  has_outlier_avg_num_decoy_fragments <- metadata[
    is_outlier_avg_num_decoy_fragments == TRUE,
    unique(group_id)
  ]
  has_outlier_avg_num_dovetail_fragments <- metadata[
    is_outlier_avg_num_dovetail_fragments == TRUE,
    unique(group_id)
  ]
  has_outlier_avg_num_fragments_filtered_vm <- metadata[
    is_outlier_avg_num_fragments_filtered_vm == TRUE,
    unique(group_id)
  ]
  has_outlier_avg_num_alignments_below_threshold_vm <- metadata[
    is_outlier_avg_num_alignments_below_threshold_vm == TRUE,
    unique(group_id)
  ]
  has_outlier_avg_percent_mapped <- metadata[
    is_outlier_avg_percent_mapped == TRUE,
    unique(group_id)
  ]

  # Add indicators for each group with sample failures
  # fmt: skip
  cm_dt[, `:=`(outlier_avg_frag_length_mean = group_id %in% has_outlier_avg_frag_length_mean,
               outlier_avg_frag_length_sd = group_id %in% has_outlier_avg_frag_length_sd,
               outlier_avg_num_eq_classes = group_id %in% has_outlier_avg_num_eq_classes,
               outlier_avg_num_processed = group_id %in% has_outlier_avg_num_processed,
               outlier_avg_num_mapped = group_id %in% has_outlier_avg_num_mapped,
               outlier_avg_num_decoy_fragments = group_id %in% has_outlier_avg_num_decoy_fragments,
               outlier_avg_num_dovetail_fragments = group_id %in% has_outlier_avg_num_dovetail_fragments,
               outlier_avg_num_fragments_filtered_vm = group_id %in% has_outlier_avg_num_fragments_filtered_vm,
               outlier_avg_num_alignments_below_threshold_vm = group_id %in% has_outlier_avg_num_alignments_below_threshold_vm,
               outlier_avg_percent_mapped = group_id %in% has_outlier_avg_percent_mapped)]

  # Now collect the contrasts with the potential outliers
  con_outlier_avg_frag_length_mean <- cm_dt[
    outlier_avg_frag_length_mean == TRUE,
    unique(id)
  ]
  con_outlier_avg_frag_length_sd <- cm_dt[
    outlier_avg_frag_length_sd == TRUE,
    unique(id)
  ]
  con_outlier_avg_num_eq_classes <- cm_dt[
    outlier_avg_num_eq_classes == TRUE,
    unique(id)
  ]
  con_outlier_avg_num_processed <- cm_dt[
    outlier_avg_num_processed == TRUE,
    unique(id)
  ]
  con_outlier_avg_num_mapped <- cm_dt[
    outlier_avg_num_mapped == TRUE,
    unique(id)
  ]
  con_outlier_avg_num_decoy_fragments <- cm_dt[
    outlier_avg_num_decoy_fragments == TRUE,
    unique(id)
  ]
  con_outlier_avg_num_dovetail_fragments <- cm_dt[
    outlier_avg_num_dovetail_fragments == TRUE,
    unique(id)
  ]
  con_outlier_avg_num_fragments_filtered_vm <- cm_dt[
    outlier_avg_num_fragments_filtered_vm == TRUE,
    unique(id)
  ]
  con_outlier_avg_num_alignments_below_threshold_vm <- cm_dt[
    outlier_avg_num_alignments_below_threshold_vm == TRUE,
    unique(id)
  ]
  con_outlier_avg_percent_mapped <- cm_dt[
    outlier_avg_percent_mapped == TRUE,
    unique(id)
  ]

  # Return a list of these IDs for use in the main annotation script
  result <- list(
    outlier_avg_frag_length_mean = con_outlier_avg_frag_length_mean,
    outlier_avg_frag_length_sd = con_outlier_avg_frag_length_sd,
    outlier_avg_num_eq_classes = con_outlier_avg_num_eq_classes,
    outlier_avg_num_processed = con_outlier_avg_num_processed,
    outlier_avg_num_mapped = con_outlier_avg_num_mapped,
    outlier_avg_num_decoy_fragments = con_outlier_avg_num_decoy_fragments,
    outlier_avg_num_dovetail_fragments = con_outlier_avg_num_dovetail_fragments,
    outlier_avg_num_fragments_filtered_vm = con_outlier_avg_num_fragments_filtered_vm,
    outlier_avg_num_alignments_below_threshold_vm = con_outlier_avg_num_alignments_below_threshold_vm,
    outlier_avg_percent_mapped = con_outlier_avg_percent_mapped
  )

  return(result)
}


getOutlierFlags <- function(l, sep = ",") {
  mat <- do.call(cbind, l)
  result <- apply(mat, 1, function(row) {
    cols <- names(l)[which(row)]
    paste(cols, collapse = sep)
  })

  return(result)
}


# Collapse to the sorted unique non-missing values (sorted so the same set
# always gives the same string); all-missing stays NA (not "NA")
collapse_unique <- function(x, sep = ", ") {
  x <- sort(unique(x[!is.na(x)]), method = "radix")
  if (length(x)) paste(x, collapse = sep) else NA_character_
}

# Extract a data.table mapping IDs to all unique library types of BioSamples present in that Contrast
#
# biosample_dt / cm_dt: outputs of prepareBiosamples() / prepareContrasts().
# Contrasts whose groups match no BioSample get NA library types; they are
# reported with a warning and, if unmapped_file is given, written to it.
getLibraryStrategy <- function(biosample_dt, cm_dt, unmapped_file = NULL) {
  # Join BioSample data to Contrasts
  merged <- merge(
    x = cm_dt,
    y = biosample_dt,
    by = "group_id",
    all.x = TRUE,
    allow.cartesian = TRUE
  )

  # Groups that match no BioSample (e.g. the fit did not use a ~0 + group
  # design, so rownames(fit$contrasts) != colData$group): the all.x merge leaves
  # BioSample NA for them
  unmapped <- unique(merged[is.na(BioSample), .(id, group_id)])
  if (nrow(unmapped)) {
    warning(
      length(unique(unmapped$id)),
      " contrast(s) have groups that match no BioSample (library type will be ",
      "NA and outlier_flags \"Not assessed\" for them), e.g. ",
      paste(head(unique(unmapped$id), 5), collapse = ", "),
      if (!is.null(unmapped_file)) paste0(". Full list written to: ", unmapped_file),
      call. = FALSE
    )
    if (!is.null(unmapped_file)) {
      data.table::fwrite(unmapped, unmapped_file, sep = "\t")
    }
  }

  # Collect only the unique ID and library type information
  result <- merged[,
    .(
      library_types = collapse_unique(library_types),
      library_layout = collapse_unique(library_layout)
    ),
    by = id
  ]

  return(result)
}


# MSigDB gene sets for the app's GSEA tab -------------------------------------

# Build the MSigDB human collections offered by the app's GSEA tab. Returns
# list(sets, version):
#   sets     named list of collections (lowercase codes: h, c2, ...), each a
#            named list of gene-symbol vectors
#   version  provenance: MSigDB release, msigdbr version, set counts
# Gene sets are restricted to `genes` (the SE's gene rows). fgsea and
# plotEnrichment only use genes present in the ranked statistics, and
# minSize/maxSize apply to that overlap, so dropping genes the database never
# measured changes no result and shrinks the object. Sets left empty are dropped.
# msigdbr downloads the gene set database on first use, so this needs network
# access (or a populated msigdbr cache).
build_gene_sets <- function(genes, collections = c("H", "C2", "C5", "C6", "C7")) {
  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    stop("Package 'msigdbr' is required to build the GSEA gene sets.")
  }
  genes <- unique(genes)

  per_coll <- lapply(collections, \(cl) {
    gs <- data.table::as.data.table(
      msigdbr::msigdbr(db_species = "HS", species = "human", collection = cl)
    )
    if (!nrow(gs)) {
      stop("msigdbr returned no gene sets for collection ", cl)
    }
    n_all <- data.table::uniqueN(gs$gs_name)
    db_version <- unique(gs$db_version)
    gs <- unique(gs[gene_symbol %chin% genes, .(gs_name, gene_symbol)])
    # split() on character drops sets with no remaining genes
    sets <- split(gs$gene_symbol, gs$gs_name)
    list(sets = sets, db_version = db_version, n_all = n_all, n_kept = length(sets))
  })
  names(per_coll) <- tolower(collections)

  sets <- lapply(per_coll, `[[`, "sets")
  db_version <- unique(unlist(lapply(per_coll, `[[`, "db_version")))
  set_names <- unlist(lapply(sets, names), use.names = FALSE)
  stopifnot(
    "gene set collections come from more than one MSigDB release" = length(db_version) == 1L,
    "a gene set collection is empty after restricting to the database's genes" = all(
      lengths(sets) > 0
    ),
    "duplicate gene set names across collections" = !anyDuplicated(set_names)
  )

  counts <- data.table::rbindlist(
    lapply(per_coll, \(x) x[c("n_all", "n_kept")]),
    idcol = "collection"
  )
  list(
    sets = sets,
    version = list(
      msigdb = db_version,
      msigdbr = as.character(utils::packageVersion("msigdbr")),
      collections = names(sets),
      n_sets = counts
    )
  )
}
