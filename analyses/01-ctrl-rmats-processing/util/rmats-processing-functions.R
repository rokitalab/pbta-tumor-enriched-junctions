## Functions for processing control rMATS data
#
## Author: Ryan Corbett
#
## January 2026

# Performance notes:
# - data.table only uses its optimized grouped aggregation ("GForce") when
#   `mean`, `median`, `sd`, `max`, etc. are called by name inside `[...]`.
#   Calling them through a variable (e.g. `aggregation_fun(x)`) falls back to
#   evaluating an R function once per group, which is ~100x slower for large
#   tables. Summary functions are therefore selected by name ("mean"/"median").
# - Junction and splice event IDs are built once per unique event rather than
#   once per sample row.

# start coordinate columns converted from 0- to 1-based, by event type
rmats_start_coord_cols <- list(
  "SE" = c("exonStart_0base", "upstreamES", "downstreamES"),
  "RI" = c("upstreamES", "downstreamES"),
  "A3SS" = c("flankingES", "longExonStart_0base", "shortES"),
  "A5SS" = c("flankingES", "longExonStart_0base", "shortES")
)

# splice event coordinate columns, by event type (used for junction and PSI IDs)
rmats_event_coord_cols <- list(
  "SE" = c("exonStart_0base", "exonEnd", "upstreamES", "upstreamEE",
           "downstreamES", "downstreamEE"),
  "RI" = c("riExonStart_0base", "riExonEnd", "upstreamES", "upstreamEE",
           "downstreamES", "downstreamEE"),
  "A3SS" = c("longExonStart_0base", "longExonEnd", "shortES", "shortEE",
             "flankingES", "flankingEE"),
  "A5SS" = c("longExonStart_0base", "longExonEnd", "shortES", "shortEE",
             "flankingES", "flankingEE")
)

# junction count columns used downstream, by event type
rmats_count_cols <- list(
  "SE" = c("upstream_to_target_count", "target_to_downstream_count",
           "upstream_to_downstream_count"),
  "RI" = c("upstream_to_intron_count", "intron_to_downstream_count",
           "upstream_to_downstream_count"),
  "A3SS" = c("long_to_flanking_count", "short_to_flanking_count"),
  "A5SS" = c("long_to_flanking_count", "short_to_flanking_count")
)

# Load a merged rMATS file, strip the sample ID suffix, filter for the
# requested samples, and convert start coordinates to one-based.
# Columns not used for PSI or junction processing are dropped immediately
# (by reference, no copy), so the sample filter and later steps copy less data.
# The suffix is stripped on unique sample IDs only, and samples are filtered
# before coordinates are converted (in place), to avoid full-table copies.
# qs2 decompression uses `nthreads` threads when qs2 was built with TBB
# (see Dockerfile); otherwise it falls back to a single thread.
# If `cache_file` is given, the sample-filtered table (suffix-free sample IDs,
# original 0-based start coordinates) is also written there as parquet, for
# downstream modules (05-summarize-TEJs) to read instead of the qs2 file.
load_rmats <- function(file, event_type, sample_ids, keep_used_cols_only = TRUE,
                       nthreads = if (qs2:::check_TBB()) 8L else 1L,
                       cache_file = NULL){
  
  df <- qs2::qs_read(file, nthreads = nthreads)
  setDT(df)
  
  if (keep_used_cols_only) {
    keep_cols <- c("sample_id", "geneSymbol", "chr", "strand", "IncLevel1",
                   rmats_event_coord_cols[[event_type]],
                   rmats_count_cols[[event_type]])
    drop_cols <- setdiff(names(df), keep_cols)
    if (length(drop_cols) > 0) df[, (drop_cols) := NULL]
  }

  if (is.factor(df$sample_id)) {
    df[, sample_id := as.character(sample_id)]
  }

  raw_ids <- unique(df$sample_id)
  short_ids <- sub("_.*", "", raw_ids)
  df[, sample_id := short_ids[chmatch(sample_id, raw_ids)]]

  df <- df[sample_id %chin% sample_ids]

  # save cohort-filtered table before start coordinates are converted
  if (!is.null(cache_file)) {
    arrow::write_parquet(df, cache_file, compression = "zstd")
  }

  # `1L` (not `1`) keeps the column integer: adding a double literal would
  # promote it, and converting a double to character can produce scientific
  # notation for round values (e.g. 185000000 -> "1.85e+08"), corrupting any
  # junction or splice ID pasted from it. as.integer() also guards against a
  # source column that was read as double. Coordinates are far below the
  # integer limit (2.1e9 vs. a ~249 Mb maximum chromosome).
  for (col in rmats_start_coord_cols[[event_type]]) {
    set(df, j = col, value = as.integer(df[[col]]) + 1L)
  }

  return(df)

}

# normalize a summary function argument to "mean" or "median"
match_summary_fun <- function(summary_fun){

  if (is.function(summary_fun)) {
    if (identical(summary_fun, mean)) return("mean")
    if (identical(summary_fun, median)) return("median")
    stop("summary function must be mean or median")
  }

  match.arg(summary_fun, c("mean", "median"))

}

# reformat rMATS data frames to include junction coordinate intervals, and filter for relevant columns
define_junctions_targets <- function(df, event_type){

  df <- as.data.table(df)

  # columns defining each splice event's junctions, and count columns to retain
  if (event_type == "SE") {
    key_cols <- c("chr", "upstreamES", "upstreamEE", "exonStart_0base",
                  "exonEnd", "downstreamES", "downstreamEE")
    count_cols <- c("upstream_to_target_count", "target_to_downstream_count",
                    "upstream_to_downstream_count")
    jc_cols <- c("up_incl_jc", "down_incl_jc", "skip_jc")
  } else if (event_type == "RI") {
    key_cols <- c("chr", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE")
    count_cols <- c("upstream_to_intron_count", "intron_to_downstream_count",
                    "upstream_to_downstream_count")
    jc_cols <- c("up_incl_jc", "down_incl_jc", "skip_jc")
  } else if (event_type %in% c("A3SS", "A5SS")) {
    key_cols <- c("chr", "strand", "flankingES", "flankingEE", "longExonStart_0base",
                  "longExonEnd", "shortES", "shortEE")
    count_cols <- c("long_to_flanking_count", "short_to_flanking_count")
    jc_cols <- c("long_incl_jc", "short_incl_jc")
  }

  # Build junction IDs once per unique event. Coordinates are cast to integer
  # before pasting: they are doubles after the 0- to 1-based `+ 1` conversion,
  # and converting doubles to character can produce scientific notation
  # (e.g. 100000 -> "1e+05"), which would not match the PBTA junction IDs.
  # Assign each row an integer event index with a single ordering pass, then
  # build junction IDs only on the unique events and index them back onto the
  # sample rows. This replaces a join on all key columns, whose sort
  # (data.table forderv/bmerge) dominated runtime.
  event_idx <- frankv(df, cols = key_cols, ties.method = "dense")
  first_row <- !duplicated(event_idx)
  events <- df[first_row, key_cols, with = FALSE]
  events_pos <- event_idx[first_row]
  int <- lapply(events[, setdiff(key_cols, c("chr", "strand")), with = FALSE], as.integer)

  if (event_type == "SE") {
    events[, `:=`(
      up_incl_jc = paste0(chr, ":", int$upstreamES, "-", int$upstreamEE, "_",
                          int$exonStart_0base, "-", int$exonEnd),
      down_incl_jc = paste0(chr, ":", int$exonStart_0base, "-", int$exonEnd, "_",
                            int$downstreamES, "-", int$downstreamEE),
      skip_jc = paste0(chr, ":", int$upstreamES, "-", int$upstreamEE, "_",
                       int$downstreamES, "-", int$downstreamEE)
    )]
  } else if (event_type == "RI") {
    events[, `:=`(
      up_incl_jc = paste0(chr, ":", int$upstreamES, "-", int$upstreamEE, "_",
                          int$upstreamEE, "-", int$downstreamES),
      down_incl_jc = paste0(chr, ":", int$upstreamEE, "-", int$downstreamES, "_",
                            int$downstreamES, "-", int$downstreamEE),
      skip_jc = paste0(chr, ":", int$upstreamES, "-", int$upstreamEE, "_",
                       int$downstreamES, "-", int$downstreamEE)
    )]
  } else {
    flank <- paste0(int$flankingES, "-", int$flankingEE)
    long <- paste0(int$longExonStart_0base, "-", int$longExonEnd)
    short <- paste0(int$shortES, "-", int$shortEE)

    # junction coordinates are ordered by genomic position, which depends on
    # strand and on whether the flanking exon is up- (A3SS) or downstream (A5SS)
    # of the alternative exon on the transcript
    flank_first <- if (event_type == "A3SS") events$strand == "+" else events$strand == "-"
    events[, `:=`(
      long_incl_jc = fcase(strand %chin% c("+", "-") & flank_first, paste0(chr, ":", flank, "_", long),
                           strand %chin% c("+", "-") & !flank_first, paste0(chr, ":", long, "_", flank)),
      short_incl_jc = fcase(strand %chin% c("+", "-") & flank_first, paste0(chr, ":", flank, "_", short),
                            strand %chin% c("+", "-") & !flank_first, paste0(chr, ":", short, "_", flank))
    )]
  }

  # index junction IDs back onto sample rows
  reformatted_df <- df[, c("sample_id", "geneSymbol", count_cols), with = FALSE]

  for (jc in jc_cols) {
    jc_map <- character(max(event_idx, 0L))
    jc_map[events_pos] <- events[[jc]]
    set(reformatted_df, j = jc, value = jc_map[event_idx])
  }

  setcolorder(reformatted_df, c("sample_id", "geneSymbol", jc_cols, count_cols))

  return(reformatted_df)

}

# create data frame of rmats-derived target counts by sample
create_target_df <- function(df){

  target_df <- df[
    # in rare cases that target coordinates are duplicated, calculate max
    , .(target_count = max(target_count, na.rm = TRUE)),
    by = .(sample_id, geneSymbol, target)
  ]

  return(target_df)

}

# Extract per-sample junction counts from a raw rMATS data frame, processing
# rows in chunks to limit peak memory. Each chunk is run through
# `define_junctions_targets()` and `create_junction_df()`; the resulting
# long-form junction tables are bound together.
extract_junctions_in_chunks <- function(df, event_type, chunk_size = 1e7){

  n <- nrow(df)
  starts <- seq(1, n, by = chunk_size)
  chunk_list <- vector("list", length(starts))

  print(glue::glue("Extracting {event_type} junctions in {length(starts)} chunk(s)..."))

  for (i in seq_along(starts)) {

    idx <- starts[[i]]:min(starts[[i]] + chunk_size - 1, n)

    chunk_df <- define_junctions_targets(df[idx, ],
                                         event_type = event_type)

    chunk_list[[i]] <- create_junction_df(chunk_df,
                                          event_type = event_type)

  }

  rbindlist(chunk_list, use.names = TRUE)

}

# create data frame of rmats-derived junction counts by sample
create_junction_df <- function(df, event_type){

  # processing will differ based on event_type
  if (event_type == "SE"){

    # create unique rows for each inclusion and skipping junction
    junction_df <- rbindlist(list(
      df[, .(sample_id, geneSymbol,
                junction = up_incl_jc,
                junction_ct = upstream_to_target_count)],
      df[, .(sample_id, geneSymbol,
                junction = down_incl_jc,
                junction_ct = target_to_downstream_count)],
      df[, .(sample_id, geneSymbol,
                junction = skip_jc,
                junction_ct = upstream_to_downstream_count)]
    ))

  } else if (event_type == "RI"){

    # create unique rows for each inclusion and skipping junction
    junction_df <- rbindlist(list(
      df[, .(sample_id, geneSymbol,
                junction = up_incl_jc,
                junction_ct = upstream_to_intron_count)],
      df[, .(sample_id, geneSymbol,
                junction = down_incl_jc,
                junction_ct = intron_to_downstream_count)],
      df[, .(sample_id, geneSymbol,
                junction = skip_jc,
                junction_ct = upstream_to_downstream_count)]
    ))

  } else if (event_type %in% c("A5SS", "A3SS")){

    # create unique rows for each long and short inclusion junction
    junction_df <- rbindlist(list(
      df[, .(sample_id, geneSymbol,
                  junction = long_incl_jc,
                  junction_ct = long_to_flanking_count)],
      df[, .(sample_id, geneSymbol,
                  junction = short_incl_jc,
                  junction_ct = short_to_flanking_count)]
    ))

  }

  return(junction_df)

}

# generate aggregated normalized target cpm matrices
generate_norm_target_mat <- function(target_df,
                                     read_cts,
                                     hist,
                                     group_col = "gtex_subgroup",
                                     id_col = "Kids_First_Biospecimen_ID",
                                     aggregation_fun = mean){

  # Merge histology info
  target_df <- merge(
    target_df,
    hist[, c(id_col, group_col), with = FALSE],
    by.x = "sample_id",
    by.y = id_col,
    all.x = TRUE
  )

  # Merge read count info
  target_df <- merge(
    target_df,
    read_cts,
    by.x = "sample_id",
    by.y = "sample_id",
    all.x = TRUE
  )

  # calculate cpm
  target_df[, target_cpm :=
              target_count / used_read_count * 1000000
  ]

  # Group and summarize values
  agg_target_df <- target_df[
    , .(summary_target_cpm = aggregation_fun(target_cpm, na.rm = TRUE)),
    by = c(group_col, "target")
  ]

  # Pivot wider
  norm_target_mat <- dcast(
    agg_target_df,
    as.formula(paste("target ~", group_col)),
    value.var = "summary_target_cpm"
  )

  # return mat
  return(norm_target_mat)

}

# Collapse duplicate junction records and calculate per-sample junction CPM.
# Junctions can be reported by more than one splice event (within or across
# SE/RI/A3SS/A5SS) and, rarely, under more than one gene symbol. Keep the
# maximum count per sample and junction so each sample contributes a single
# value per junction to the group summaries (matches PBTA processing).
# Compute this once and reuse it for every grouping of the same samples.
compute_junction_cpm <- function(junction_df, read_cts){

  junction_cpm_df <- as.data.table(junction_df)[
    , .(junction_count = max(junction_ct)),
    by = .(sample_id, junction)
  ]

  read_cts <- as.data.table(read_cts)[, .(sample_id, used_read_count)]
  junction_cpm_df[read_cts, used_read_count := i.used_read_count, on = "sample_id"]

  junction_cpm_df[, junction_cpm := junction_count / used_read_count * 1000000]

  return(junction_cpm_df)

}

# Summarize per-sample junction CPM (from `compute_junction_cpm()`) by group,
# returning a list of wide matrices: `ct` (mean or median CPM) and `sd` (SD of CPM).
summarize_junction_cpm <- function(junction_cpm_df,
                                   hist,
                                   group_col,
                                   id_col = "Kids_First_Biospecimen_ID",
                                   summary_fun = "mean"){

  summary_fun <- match_summary_fun(summary_fun)

  groups <- as.data.table(hist)[, c(id_col, group_col), with = FALSE]
  setnames(groups, c("sample_id", "summary_group"))

  junction_df <- junction_cpm_df[groups, on = "sample_id", nomatch = 0L,
                                 allow.cartesian = TRUE]

  # mean/median and sd are called by name so data.table uses GForce
  if (summary_fun == "median") {
    agg_df <- junction_df[, .(summary_junction_cpm = median(junction_cpm, na.rm = TRUE),
                              sd_junction_cpm = sd(junction_cpm, na.rm = TRUE)),
                          by = .(summary_group, junction)]
  } else {
    agg_df <- junction_df[, .(summary_junction_cpm = mean(junction_cpm, na.rm = TRUE),
                              sd_junction_cpm = sd(junction_cpm, na.rm = TRUE)),
                          by = .(summary_group, junction)]
  }

  list(
    ct = dcast(agg_df, junction ~ summary_group, value.var = "summary_junction_cpm"),
    sd = dcast(agg_df, junction ~ summary_group, value.var = "sd_junction_cpm")
  )

}

# Collapse junctions, calculate CPM, and summarize by group in one call.
# Returns list(ct = mean/median CPM matrix, sd = CPM SD matrix).
generate_junction_mats <- function(junction_df,
                                   read_cts,
                                   hist,
                                   group_col = "gtex_subgroup",
                                   id_col = "Kids_First_Biospecimen_ID",
                                   summary_fun = "mean"){

  summarize_junction_cpm(compute_junction_cpm(junction_df, read_cts),
                         hist, group_col, id_col, summary_fun)

}

# Generate mean/median and SD junction CPM matrices from a merged long-form
# junction table in chunks of junctions, to limit memory use. Every record for
# a given junction falls in the same chunk, so duplicate sample/junction
# records are still collapsed correctly. Returns list(ct, sd).
summarize_junctions_in_chunks <- function(junction_df,
                                          read_cts,
                                          hist,
                                          group_col,
                                          id_col = "Kids_First_Biospecimen_ID",
                                          summary_fun = "mean",
                                          junction_chunk_size = 1e5){

  junction_df <- as.data.table(junction_df)
  setkey(junction_df, junction)

  junction_ids <- unique(junction_df$junction)
  chunk_starts <- seq.int(1L, length(junction_ids), by = junction_chunk_size)
  ct_list <- sd_list <- vector("list", length(chunk_starts))

  for (i in seq_along(chunk_starts)) {

    end <- min(chunk_starts[[i]] + junction_chunk_size - 1L, length(junction_ids))
    chunk_ids <- junction_ids[chunk_starts[[i]]:end]

    mats <- generate_junction_mats(junction_df[.(chunk_ids), nomatch = 0L],
                                   read_cts, hist, group_col, id_col, summary_fun)
    ct_list[[i]] <- mats$ct
    sd_list[[i]] <- mats$sd

  }

  # groups with no data in a chunk are absent from that chunk's matrix, so
  # fill missing columns with NA and restore a consistent column order
  bind_chunks <- function(mat_list) {
    mat <- rbindlist(mat_list, use.names = TRUE, fill = TRUE)
    setcolorder(mat, c("junction", sort(setdiff(names(mat), "junction"), method = "radix")))
    mat
  }

  list(ct = bind_chunks(ct_list), sd = bind_chunks(sd_list))

}

# Generate junction CPM matrices for several sample sets from one merged
# long-form junction table containing all sets' samples. Junctions are
# processed in chunks to limit memory; within each chunk, duplicate records are
# collapsed and per-sample CPM is calculated once for all samples, then
# summarized separately for each sample set (each set's histology selects its
# samples). Every record for a given junction falls in the same chunk, so
# duplicate sample/junction records are still collapsed correctly.
# `sample_sets` is a named list; each element is a list with `hist`,
# `group_col`, and optionally `summary_fun` (default "mean").
# Returns a named list (by sample set) of list(ct, sd).
summarize_junction_sets_in_chunks <- function(junction_df,
                                              read_cts,
                                              sample_sets,
                                              id_col = "Kids_First_Biospecimen_ID",
                                              junction_chunk_size = 1e5){
  
  junction_df <- as.data.table(junction_df)
  
  # Recode junction strings as integers for sorting, grouping and joining:
  # radix-sorting and grouping millions of integers is far cheaper than doing
  # the same on character vectors. Levels are sorted lexicographically so the
  # integer order matches the string order, preserving output row order.
  junction_levels <- sort(unique(junction_df$junction), method = "radix")
  junction_df[, junction := chmatch(junction, junction_levels)]
  setkey(junction_df, junction)
  
  junction_ids <- seq_along(junction_levels)
  chunk_starts <- seq.int(1L, length(junction_ids), by = junction_chunk_size)
  
  mat_lists <- lapply(sample_sets, function(x) list(ct = vector("list", length(chunk_starts)),
                                                     sd = vector("list", length(chunk_starts))))
  
  for (i in seq_along(chunk_starts)) {
    
    end <- min(chunk_starts[[i]] + junction_chunk_size - 1L, length(junction_ids))
    chunk_ids <- junction_ids[chunk_starts[[i]]:end]
    
    chunk_cpm <- compute_junction_cpm(junction_df[.(chunk_ids), nomatch = 0L], read_cts)
    
    for (set in names(sample_sets)) {
      mats <- summarize_junction_cpm(chunk_cpm,
                                     hist = sample_sets[[set]]$hist,
                                     group_col = sample_sets[[set]]$group_col,
                                     id_col = id_col,
                                     summary_fun = if (is.null(sample_sets[[set]]$summary_fun)) "mean" else sample_sets[[set]]$summary_fun)
      mat_lists[[set]]$ct[[i]] <- mats$ct
      mat_lists[[set]]$sd[[i]] <- mats$sd
    }
    
  }
  
  # groups with no data in a chunk are absent from that chunk's matrix, so
  # fill missing columns with NA and restore a consistent column order
  bind_chunks <- function(mat_list) {
    mat <- rbindlist(mat_list, use.names = TRUE, fill = TRUE)
    # map integer junction codes back to their original strings
    mat[, junction := junction_levels[junction]]
    setcolorder(mat, c("junction", sort(setdiff(names(mat), "junction"), method = "radix")))
    mat
  }
  
  lapply(mat_lists, function(x) list(ct = bind_chunks(x$ct), sd = bind_chunks(x$sd)))
  
}

# generate aggregated normalized junction cpm matrices
# (wrapper retained for compatibility; prefer `generate_junction_mats()`)
generate_norm_junction_mat <- function(junction_df,
                                       read_cts,
                                       hist,
                                       group_col = "gtex_subgroup",
                                       id_col = "Kids_First_Biospecimen_ID",
                                       aggregation_fun = mean){

  generate_junction_mats(junction_df, read_cts, hist, group_col, id_col,
                         summary_fun = aggregation_fun)$ct

}

# generate junction cpm SD matrices
# (wrapper retained for compatibility; prefer `generate_junction_mats()`)
generate_junction_sd_mat <- function(junction_df,
                                     read_cts,
                                     hist,
                                     group_col = "gtex_subgroup",
                                     id_col = "Kids_First_Biospecimen_ID"){

  generate_junction_mats(junction_df, read_cts, hist, group_col, id_col)$sd

}

# Build a long-form PSI table (sample_id, splice_id, psi) from rMATS results.
# splice_id strings are built once per unique event and joined back onto the
# sample rows, rather than pasted for every sample x event row.
# Build once per event type and reuse for every grouping via `summarize_psi()`.
create_psi_df <- function(df, event_type){
  
  df <- as.data.table(df)
  
  key_cols <- c("chr", "strand", rmats_event_coord_cols[[event_type]])
  
  # Assign each row an integer event index with a single ordering pass, then
  # build splice IDs only on the unique events and index them back onto the
  # sample rows (avoids a costly join on all key columns).
  event_idx <- frankv(df, cols = key_cols, ties.method = "dense")
  first_row <- !duplicated(event_idx)
  events <- df[first_row, key_cols, with = FALSE]
  events_pos <- event_idx[first_row]

  # cast coordinates to integer before pasting, so splice IDs can never pick up
  # scientific notation (see the note in load_rmats)
  coord_cols <- setdiff(key_cols, c("chr", "strand"))
  events[, (coord_cols) := lapply(.SD, as.integer), .SDcols = coord_cols]
  
  if (event_type == "SE"){
    
    events[, splice_id := paste0(chr, ":", exonStart_0base, "-", exonEnd, "_",
                                 upstreamES, "-", upstreamEE, "_",
                                 downstreamES, "-", downstreamEE, "_", strand)]
    
  } else if (event_type == "RI"){
    
    events[, splice_id := paste0(chr, ":", riExonStart_0base, "-", riExonEnd, "_",
                                 upstreamES, "-", upstreamEE, "_",
                                 downstreamES, "-", downstreamEE, "_", strand)]
    
  } else if (event_type %in% c("A3SS", "A5SS")){
    
    events[, splice_id := paste0(chr, ":", longExonStart_0base, "-", longExonEnd, "_",
                                 shortES, "-", shortEE, "_",
                                 flankingES, "-", flankingEE, "_", strand)]
    
  }
  
  # index splice IDs back onto sample rows
  splice_id_map <- character(max(event_idx, 0L))
  splice_id_map[events_pos] <- events$splice_id

  psi_df <- data.table(sample_id = df$sample_id,
                       splice_id = splice_id_map[event_idx],
                       psi = df$IncLevel1)
  
  return(psi_df)
  
}

# Summarize a long-form PSI table (from `create_psi_df()`) by group into a
# wide matrix of mean/median PSI (or number of non-missing PSI values)
summarize_psi <- function(psi_df,
                          hist,
                          id_col,
                          group_col,
                          summary_fun = "mean",
                          return_n_nonmissing = FALSE){

  summary_fun <- match_summary_fun(summary_fun)

  groups <- as.data.table(hist)[, c(id_col, group_col), with = FALSE]
  setnames(groups, c("sample_id", "summary_group"))

  psi_df <- psi_df[groups, on = "sample_id", nomatch = 0L, allow.cartesian = TRUE]

  # summary functions are called by name so data.table uses GForce
  if (return_n_nonmissing) {
    psi_df[, nonmissing := !is.na(psi)]
    agg_psi_df <- psi_df[, .(value = sum(nonmissing)), by = .(summary_group, splice_id)]
  } else if (summary_fun == "median") {
    agg_psi_df <- psi_df[, .(value = median(psi, na.rm = TRUE)), by = .(summary_group, splice_id)]
  } else {
    agg_psi_df <- psi_df[, .(value = mean(psi, na.rm = TRUE)), by = .(summary_group, splice_id)]
  }

  dcast(agg_psi_df, splice_id ~ summary_group, value.var = "value")

}

# create PSI matrix (splice event ids x groups)
# (wrapper retained for compatibility)
create_psi_matrix <- function(df,
                              event_type,
                              hist,
                              id_col,
                              group_col,
                              aggregation_fun = mean,
                              return_n_nonmissing = FALSE){

  summarize_psi(create_psi_df(df, event_type), hist, id_col, group_col,
                summary_fun = aggregation_fun,
                return_n_nonmissing = return_n_nonmissing)

}
