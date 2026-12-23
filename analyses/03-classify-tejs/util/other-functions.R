# Helper functions for tumor-enriched junction classification.

# Shell command that streams the control SJ file, decompressing if gzipped.
sj_read_command <- function(sj_file) {
  if (grepl("\\.gz$", sj_file, ignore.case = TRUE)) {
    paste("gzip -cd --", shQuote(sj_file))
  } else {
    paste("cat --", shQuote(sj_file))
  }
}

# Identify rMATS junctions observed in the control STAR SJ file without
# loading that multi-gigabyte file into R. rMATS stores the flanking exon
# coordinates, whereas STAR stores the intervening intron coordinates. The
# STAR intron starts one base after the upstream exon boundary and ends one
# base before the downstream exon boundary.
#
# A junction matches only when at least one of `sample_ids` (the control
# cohort samples) has unique reads (`unique_reads` > 0) for its intron. STAR
# rows supported only by multi-mapped reads, and rows from samples outside
# `sample_ids`, are ignored.
find_control_sj_matches <- function(junctions, sj_file, sample_ids) {
  if (!file.exists(sj_file)) {
    stop(glue::glue("Control SJ file does not exist: {sj_file}"))
  }

  sample_ids <- unique(stats::na.omit(as.character(sample_ids)))
  if (length(sample_ids) == 0) {
    stop("At least one control sample ID is required.")
  }

  sj_header <- readr::read_tsv(sj_file, n_max = 0, show_col_types = FALSE)
  required_sj_cols <- c("sample_id", "chr", "intron_start", "intron_end",
                        "unique_reads")
  if (!all(required_sj_cols %in% names(sj_header))) {
    stop(glue::glue("Control SJ file must contain columns: ",
                    "{paste(required_sj_cols, collapse = ', ')}."))
  }
  # awk field numbers of the required columns, in the order above
  sj_col_idx <- match(required_sj_cols, names(sj_header))

  candidate_coords <- tibble::tibble(junction = junctions) %>%
    dplyr::distinct(junction) %>%
    dplyr::transmute(
      junction,
      chr = sub(":.*", "", junction),
      upstream_exon_end = as.integer(sub(".*:[0-9]+-([0-9]+)_.*", "\\1", junction)),
      downstream_exon_start = as.integer(sub(".*_([0-9]+)-[0-9]+$", "\\1", junction))
    )

  if (nrow(candidate_coords) == 0) {
    return(tibble::tibble(
      junction = character(), chr = character(),
      upstream_exon_end = integer(), downstream_exon_start = integer(),
      control_intron_start = integer(), control_intron_end = integer()
    ))
  }

  control_lookup <- candidate_coords %>%
    dplyr::transmute(
      junction, chr, upstream_exon_end, downstream_exon_start,
      control_intron_start = upstream_exon_end + 1L,
      control_intron_end = downstream_exon_start - 1L
    ) %>%
    dplyr::distinct()

  ids_file <- tempfile("control-sj-samples-", fileext = ".txt")
  lookup_file <- tempfile("control-sj-lookup-", fileext = ".tsv")
  matched_keys_file <- tempfile("control-sj-matches-", fileext = ".tsv")
  found_ids_file <- tempfile("control-sj-found-samples-", fileext = ".txt")
  on.exit(unlink(c(ids_file, lookup_file, matched_keys_file, found_ids_file)),
          add = TRUE)

  writeLines(sample_ids, ids_file)
  readr::write_tsv(
    control_lookup %>%
      dplyr::distinct(chr, control_intron_start, control_intron_end),
    lookup_file,
    col_names = FALSE
  )

  # Print each matched coordinate once. The first two inputs are the small
  # control sample list and coordinate lookup table; the third is streamed
  # line-by-line from the control SJ file. A row counts only when it is from
  # a control sample and has unique reads. Control samples seen in the SJ
  # file are written to `found_ids_file` so missing samples can be reported
  # without a second pass. Use gzip when appropriate so the multi-gigabyte
  # input never needs to be expanded on disk or loaded into R.
  awk_program <- paste(
    "BEGIN { FS=OFS=\"\\t\" }",
    "FILENAME==ARGV[1] { ids[$1]=1; next }",
    "FILENAME==ARGV[2] { wanted[$1 FS $2 FS $3]=1; next }",
    "FNR==1 { next }",
    "!($s in ids) { next }",
    "!($s in found) { found[$s]=1; print $s > found_file }",
    "$u <= 0 { next }",
    "{ key=$c FS $a FS $b; if (key in wanted && !(key in seen)) { print key; seen[key]=1 } }"
  )
  awk_vars <- paste0("-v ", c("s", "c", "a", "b", "u"), "=", sj_col_idx,
                     collapse = " ")
  scan_command <- paste(
    sj_read_command(sj_file), "| awk", awk_vars,
    "-v", shQuote(paste0("found_file=", found_ids_file)),
    shQuote(awk_program), shQuote(ids_file), shQuote(lookup_file), "-"
  )
  awk_status <- system2(
    "bash",
    args = c("-c", shQuote(scan_command)),
    stdout = matched_keys_file
  )
  if (awk_status != 0) {
    stop("Failed to scan the control SJ file for matching junctions.")
  }

  found_ids <- if (file.exists(found_ids_file)) readLines(found_ids_file) else character()
  missing_ids <- setdiff(sample_ids, found_ids)
  if (length(missing_ids) > 0) {
    warning(glue::glue("{length(missing_ids)} control sample(s) are not in the ",
                       "control SJ file, e.g. ",
                       "{paste(head(missing_ids, 5), collapse = ', ')}"),
            call. = FALSE)
  }

  if (file.info(matched_keys_file)$size == 0) {
    return(tibble::tibble(
      junction = character(), chr = character(),
      upstream_exon_end = integer(), downstream_exon_start = integer(),
      control_intron_start = integer(), control_intron_end = integer()
    ))
  }

  matched_keys <- readr::read_tsv(
    matched_keys_file,
    col_names = c("chr", "control_intron_start", "control_intron_end"),
    col_types = readr::cols(
      chr = readr::col_character(),
      control_intron_start = readr::col_integer(),
      control_intron_end = readr::col_integer()
    )
  )

  control_lookup %>%
    dplyr::inner_join(
      matched_keys,
      by = c("chr", "control_intron_start", "control_intron_end")
    ) %>%
    dplyr::distinct()
}

# Collapse stage-specific postnatal Evo-Devo summaries into one reference
# group per brain region, using pooled group means and sample SDs.
collapse_evodevo_postnatal_groups <- function(mean_mat, sd_mat, group_sizes) {
  if (!setequal(mean_mat$junction, sd_mat$junction)) {
    stop("Evo-Devo mean and SD matrices do not contain the same junctions.")
  }

  sd_mat <- sd_mat[match(mean_mat$junction, sd_mat$junction), ]
  reference_groups <- c("Forebrain" = "postnatal-forebrain",
                        "Hindbrain" = "postnatal-hindbrain")
  collapsed_mat <- tibble(junction = mean_mat$junction)

  for (region in names(reference_groups)) {
    stage_groups <- group_sizes %>%
      dplyr::filter(region == .env$region) %>%
      dplyr::pull(evodevo_postnatal_group)

    if (!all(stage_groups %in% names(mean_mat)) ||
        !all(stage_groups %in% names(sd_mat))) {
      stop(glue::glue("Missing {region} stage group(s) in an Evo-Devo matrix."))
    }

    stage_n <- group_sizes$n[match(stage_groups,
                                   group_sizes$evodevo_postnatal_group)]
    # qs2 may preserve a data.table class without loading the corresponding
    # indexing method. Convert to a base data frame before selecting columns
    # so this works for either serialized object variant.
    select_stage_columns <- function(x, columns) {
      as.matrix(as.data.frame(x)[, columns, drop = FALSE])
    }
    stage_means <- select_stage_columns(mean_mat, stage_groups)
    stage_sds <- select_stage_columns(sd_mat, stage_groups)
    observed <- !is.na(stage_means)
    total_n <- rowSums(sweep(observed, 2, stage_n, `*`))

    # Pooled mean and sample SD across the original stage groups.
    stage_means[!observed] <- 0
    pooled_mean <- rowSums(sweep(stage_means, 2, stage_n, `*`)) / total_n
    stage_sds[is.na(stage_sds)] <- 0
    within_ss <- rowSums(sweep(stage_sds^2, 2, stage_n - 1, `*`) * observed)
    mean_deviation <- sweep(stage_means, 1, pooled_mean, `-`)
    mean_deviation[!observed] <- 0
    between_ss <- rowSums(sweep(mean_deviation^2, 2, stage_n, `*`))
    pooled_sd <- sqrt((within_ss + between_ss) / (total_n - 1))
    pooled_sd[total_n <= 1] <- NA_real_

    collapsed_mat[[paste0("mean_cpm_", reference_groups[[region]])]] <- pooled_mean
    collapsed_mat[[paste0("sd_cpm_", reference_groups[[region]])]] <- pooled_sd
  }

  collapsed_mat
}

# Read a parquet file, returning the named string columns as R factors.
# Dictionary-encoding in Arrow before conversion avoids materializing hundreds
# of millions of R character values, and lets downstream lookups operate on
# integer codes. Factor levels are the distinct observed values.
read_parquet_as_factors <- function(file, factor_cols) {
  tbl <- arrow::read_parquet(file, as_data_frame = FALSE)
  for (col in factor_cols) {
    tbl[[col]] <- arrow::call_function("dictionary_encode", tbl[[col]])
  }
  df <- as.data.frame(tbl)
  rm(tbl)

  for (col in factor_cols) {
    if (!is.factor(df[[col]])) {
      stop(glue::glue("Column {col} was not converted to a factor."))
    }
    if (anyDuplicated(levels(df[[col]]))) {
      stop(glue::glue("Column {col} has duplicated factor levels."))
    }
  }
  df
}
