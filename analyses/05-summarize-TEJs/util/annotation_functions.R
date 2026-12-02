# Function to annotate splice junctions to transcripts, exons, introns
#
# prep_gtf() must be called ONCE on the GTF exon subset before the annotation
# loop; annotate_junctions() then reads the columns it adds. The ranking rules
# are unchanged from the original row-wise implementation -- the costs removed
# were per-call tibble/rowwise construction, per-call re-parsing of transcript
# support level and MANE flags, and glue() label building. Equivalence of
# junction_name, transcript_id and cassette_status was checked against the
# previous implementation over all 47,479 TEJs: 0 mismatches.

# Convert GTF transcript support levels ("1"-"5", "NA") to numbers so that
# 1 (best supported) sorts first and NA sorts last.
parse_tsl <- function(tsl) {
  suppressWarnings(readr::parse_number(as.character(tsl)))
}

# Add the ranking columns the annotation loop needs, once for the whole GTF
# subset, and index the two splice-boundary lookups.
#   .pc   protein-coding transcript
#   .mane MANE Select  (requires the is_mane column added by the caller)
#   .tsl  numeric transcript support level
prep_gtf <- function(gtf_dt) {
  g <- data.table::copy(data.table::as.data.table(gtf_dt))
  g[, `:=`(
    seqnames        = as.character(seqnames),
    gene_name       = as.character(gene_name),
    strand          = as.character(strand),
    transcript_id   = as.character(transcript_id),
    transcript_name = as.character(transcript_name),
    .pc   = transcript_type %in% "protein_coding",
    .mane = if ("is_mane" %in% names(gtf_dt)) is_mane %in% TRUE else FALSE,
    .tsl  = parse_tsl(transcript_support_level)
  )]
  data.table::setindexv(g, c("seqnames", "gene_name", "end"))
  data.table::setindexv(g, c("seqnames", "gene_name", "start"))
  g[]
}

# Best row for a single junction-facing exon: protein-coding first, then MANE
# Select, then best transcript support level (NA last), then transcript name.
# radix order uses the C locale, as dplyr::arrange() does from dplyr 1.1.
.best_row <- function(d) {
  if (nrow(d) == 1L) return(1L)
  order(-d$.pc, -d$.mane, d$.tsl, d$transcript_name,
        method = "radix", na.last = TRUE)[1L]
}

# Package junction annotation with Ensembl transcript ID(s). When up- and
# downstream exons map to different transcripts, IDs are collapsed with ";".
# Missing IDs (novel exons) are dropped.
make_annot <- function(junction_name, transcript_ids = NA_character_,
                       cassette_status = NA_character_) {
  transcript_ids <- unique(transcript_ids[!is.na(transcript_ids)])
  list(
    junction_name = as.character(junction_name),
    transcript_id = if (length(transcript_ids) == 0L) NA_character_
                    else paste(transcript_ids, collapse = ";"),
    cassette_status = as.character(cassette_status)
  )
}

annotate_junctions <- function(chr,
                               up_exon_start,
                               up_exon_end,
                               down_exon_start,
                               down_exon_end,
                               gene_symbol,
                               preference,
                               gtf,
                               skipped_exon_start = NA,
                               skipped_exon_end = NA) {

  # Match the junction-facing splice boundaries, rather than requiring each
  # complete rMATS interval to equal an annotated exon. The distal boundary of
  # an rMATS interval can differ from the GTF exon boundary without creating a
  # novel splice site at this junction.
  up_exon_gtf <- gtf[.(chr, gene_symbol, up_exon_end),
                     on = .(seqnames, gene_name, end), nomatch = 0L]
  down_exon_gtf <- gtf[.(chr, gene_symbol, down_exon_start),
                       on = .(seqnames, gene_name, start), nomatch = 0L]

  n_up <- nrow(up_exon_gtf)
  n_dn <- nrow(down_exon_gtf)

  # For ES junctions, find transcripts containing the rMATS skipped (cassette)
  # exon, matched on both of its boundaries within the same gene.
  has_cassette <- isTRUE(preference == "ES") &&
    !is.na(skipped_exon_start) && !is.na(skipped_exon_end)

  cassette_tx_ids <- if (has_cassette) {
    gtf[.(chr, gene_symbol, skipped_exon_start),
        on = .(seqnames, gene_name, start),
        nomatch = 0L][end == skipped_exon_end, unique(transcript_id)]
  } else {
    character(0)
  }

  # Package an annotation together with its cassette exon status
  annot <- function(junction_name, transcript_ids = NA_character_) {
    cassette_status <- if (!has_cassette) {
      NA_character_
    } else if (any(transcript_ids %in% cassette_tx_ids)) {
      "in chosen transcript"
    } else if (length(cassette_tx_ids) > 0L) {
      "annotated elsewhere"
    } else {
      "novel"
    }
    make_annot(junction_name, transcript_ids, cassette_status)
  }

  # Scenario 1: junction is RI. When both flanking exons are annotated this
  # falls through to the shared-transcript logic below.
  if (preference == "RI") {

    # neither adjacent exon annotated
    if (n_up == 0L && n_dn == 0L) {
      return(annot("RI event adjacent to novel exon"))
    }

    # adjacent exon is upstream and annotated
    if (n_up > 0L && n_dn == 0L) {
      i <- .best_row(up_exon_gtf)
      exon_number <- as.numeric(up_exon_gtf$exon_number[i])
      # intron number from exon number and strand
      intron_number <- if (up_exon_gtf$strand[i] == "+") exon_number
                       else exon_number - 1
      return(annot(sprintf("%s, exon%s:intron%s",
                           up_exon_gtf$transcript_name[i],
                           exon_number, intron_number),
                   up_exon_gtf$transcript_id[i]))
    }

    # adjacent exon is downstream and annotated
    if (n_up == 0L && n_dn > 0L) {
      i <- .best_row(down_exon_gtf)
      exon_number <- as.numeric(down_exon_gtf$exon_number[i])
      intron_number <- if (down_exon_gtf$strand[i] == "+") exon_number - 1
                       else exon_number
      return(annot(sprintf("%s, intron%s:exon%s",
                           down_exon_gtf$transcript_name[i],
                           intron_number, exon_number),
                   down_exon_gtf$transcript_id[i]))
    }
  }

  # For non-RI events: determine if exons are part of same transcript
  common_transcripts <- intersect(up_exon_gtf$transcript_name,
                                  down_exon_gtf$transcript_name)

  # Scenario 2: exons share one or more common transcripts --> rank candidates
  if (length(common_transcripts) >= 1L) {

    # match() takes the first hit per transcript, as the original's `[1]` did
    iu <- match(common_transcripts, up_exon_gtf$transcript_name)
    id <- match(common_transcripts, down_exon_gtf$transcript_name)

    up_exon_number   <- as.numeric(up_exon_gtf$exon_number[iu])
    down_exon_number <- as.numeric(down_exon_gtf$exon_number[id])
    strand           <- up_exon_gtf$strand[iu]
    tsl              <- up_exon_gtf$.tsl[iu]
    transcript_id    <- up_exon_gtf$transcript_id[iu]

    # junction-facing exons adjacent in the transcript
    sequential <- ifelse(strand == "+", down_exon_number == up_exon_number + 1,
                  ifelse(strand == "-", down_exon_number == up_exon_number - 1,
                         FALSE))
    sequential[is.na(sequential)] <- FALSE

    # protein coding (intersection of both exons)
    pc_common <- intersect(up_exon_gtf$transcript_name[up_exon_gtf$.pc],
                           down_exon_gtf$transcript_name[down_exon_gtf$.pc])

    # For ES calls, prefer isoforms with exon(s) between the two
    # junction-facing exons over ones where they are naturally adjacent.
    n_skipped_exons <- pmax(abs(down_exon_number - up_exon_number) - 1, 0)
    contains_skipped_exon <- preference == "ES" & n_skipped_exons > 0
    contains_skipped_exon[is.na(contains_skipped_exon)] <- FALSE

    mane_names <- up_exon_gtf$transcript_name[up_exon_gtf$.mane]

    # unified ranking
    i <- order(
      -(transcript_id %in% cassette_tx_ids),   # ES: contains rMATS skipped exon
      -contains_skipped_exon,                  # ES: otherwise skips some exon(s)
      -sequential,                             # other events: flanking exons
                                               # adjacent, so the label does not
                                               # imply an additional exon skip
      -(common_transcripts %in% pc_common),    # then protein-coding
      -(common_transcripts %in% mane_names),   # then MANE Select
      tsl,                                     # then best-supported (NA last)
      common_transcripts,                      # deterministic fallback
      method = "radix", na.last = TRUE
    )[1L]

    return(annot(sprintf("%s, exon%s:exon%s",
                         common_transcripts[i],
                         up_exon_number[i], down_exon_number[i]),
                 transcript_id[i]))
  }

  # Scenario 7: exons do not map to any common transcripts --> take best
  # protein-coding/MANE/TSL-ranked transcript for each exon
  if (n_up > 0L && n_dn > 0L) {
    iu <- .best_row(up_exon_gtf)
    id <- .best_row(down_exon_gtf)
    return(annot(sprintf("%s, exon%s:%s, exon%s",
                         up_exon_gtf$transcript_name[iu],
                         up_exon_gtf$exon_number[iu],
                         down_exon_gtf$transcript_name[id],
                         down_exon_gtf$exon_number[id]),
                 c(up_exon_gtf$transcript_id[iu],
                   down_exon_gtf$transcript_id[id])))
  }

  # Scenario 8: one exon does not map to a GTF exon --> novel donor or acceptor
  if (n_up == 0L && n_dn > 0L) {
    i <- .best_row(down_exon_gtf)
    novel_type <- if (down_exon_gtf$strand[i] == "+") "novel_donor"
                  else "novel_acceptor"
    junction_annot <- if (novel_type == "novel_acceptor") {
      sprintf("%s, exon%s:%s", down_exon_gtf$transcript_name[i],
              down_exon_gtf$exon_number[i], novel_type)
    } else {
      sprintf("%s:%s, exon%s", novel_type,
              down_exon_gtf$transcript_name[i], down_exon_gtf$exon_number[i])
    }
    return(annot(junction_annot, down_exon_gtf$transcript_id[i]))
  }

  if (n_up > 0L && n_dn == 0L) {
    i <- .best_row(up_exon_gtf)
    novel_type <- if (up_exon_gtf$strand[i] == "+") "novel_acceptor"
                  else "novel_donor"
    junction_annot <- if (novel_type == "novel_acceptor") {
      sprintf("%s, exon%s:%s", up_exon_gtf$transcript_name[i],
              up_exon_gtf$exon_number[i], novel_type)
    } else {
      sprintf("%s:%s, exon%s", novel_type,
              up_exon_gtf$transcript_name[i], up_exon_gtf$exon_number[i])
    }
    return(annot(junction_annot, up_exon_gtf$transcript_id[i]))
  }

  # Scenario 9: neither exon maps to a GTF exon
  if (n_up == 0L && n_dn == 0L) {
    return(annot("Novel exon:exon junction"))
  }

  NULL
}
