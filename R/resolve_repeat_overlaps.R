#' Resolve overlapping RepeatMasker annotations
#'
#' Resolves overlaps among RepeatMasker annotations so that every genomic
#' position is assigned to at most one repeat annotation.
#'
#' Overlapping annotations are ranked according to the following rules:
#'
#' 1. The annotation with the lower divergence score is preferred.
#' 2. If divergence scores are equal, the longer original annotation is
#'    preferred.
#' 3. If both score and original length are equal, the annotation with the
#'    lower `original_id` is preferred as a deterministic final tie-breaker.
#'
#'`original_id` is simply an integer vector along the repeat entries, uniquely
#' indexing each repeat annotation.
#'
#' Missing divergence scores lose to any finite score. If both competing
#' annotations have missing scores, original annotation length and then
#' `original_id` determine the winner.
#'
#' The function first divides overlapping annotations into non-overlapping
#' atomic segments, assigns each segment to a winning original annotation,
#' and then rejoins adjacent segments assigned to the same annotation.
#' An original annotation may therefore survive as multiple fragments if
#' another annotation wins an internal portion of its range.
#'
#' Chromosomes are processed independently. If running on Linux or Mac OS, the
#' processing of chromosomes may optionally be processed in parallel by setting
#' `mc.cores` to > 1. The code will not run in parallel on a Windows machine.
#'
#'
#'
#' @param repeats A `GenomicRanges::GRanges` object containing RepeatMasker
#'   annotations.
#' @param score_col Character string naming the metadata column containing
#'   divergence from the repeat consensus. Lower values are preferred.
#'   Default is `"score"`.
#' @param family_col Character string naming the metadata column containing
#'   repeat-family identity. Used only for diagnostic summaries.
#'   Default is `"repeat_family"`.
#' @param mc.cores Integer number of processor cores to use for
#'   chromosome-level parallelization. Default is 1.
#' @param verbose Logical. If `TRUE`, print a summary when processing begins
#'   and ends.
#'
#' @return A non-overlapping `GenomicRanges::GRanges` object. Metadata from
#'   the winning original RepeatMasker annotations are retained. Additional
#'   metadata columns include:
#'
#'   \describe{
#'     \item{original_id}{Genome-wide identifier of the original annotation.}
#'     \item{original_width}{Width of the original annotation before overlap
#'       resolution.}
#'     \item{fragment_index}{Index of the surviving fragment derived from an
#'       original annotation.}
#'   }
#'
#'   Genome-wide and chromosome-specific diagnostics are stored in
#'   `S4Vectors::metadata()` under `overlap_resolution` and
#'   `overlap_resolution_by_chromosome`.
#'
#' @import XVector
#' @export
resolve_repeat_overlaps <- function(
    repeats,
    score_col = "score",
    family_col = "repeat_family",
    mc.cores = 1L,
    verbose = TRUE) {

  ## ============================================================
  ## Validate input
  ## ============================================================

  if (!inherits(repeats, "GRanges")) {
    stop("'repeats' must be a GRanges object.")
  }

  if (length(repeats) == 0L) {
    stop("'repeats' contains no ranges.")
  }

  if (!(score_col %in% names(S4Vectors::mcols(repeats)))) {
    stop(
      "Could not find score column '",
      score_col,
      "' in the GRanges metadata."
    )
  }

  mc.cores <- as.integer(mc.cores)

  if (length(mc.cores) != 1L ||
      is.na(mc.cores) ||
      mc.cores < 1L) {
    stop("'mc.cores' must be a single integer >= 1.")
  }


  ## ============================================================
  ## Assign permanent genome-wide annotation IDs
  ##
  ## These must be assigned BEFORE splitting by chromosome so
  ## that IDs remain unique when chromosome results are recombined.
  ## ============================================================

  if (!("original_id" %in% names(S4Vectors::mcols(repeats)))) {
    S4Vectors::mcols(repeats)$original_id <- seq_along(repeats)
  }

  original_ids <- S4Vectors::mcols(repeats)$original_id

  if (anyNA(original_ids)) {
    stop("'original_id' contains missing values.")
  }

  if (anyDuplicated(original_ids)) {
    stop("'original_id' must uniquely identify input annotations.")
  }


  ## ============================================================
  ## Genome-wide quantities used later for validation
  ## ============================================================

  input_annotation_count <- length(repeats)

  input_raw_bp <- sum(
    IRanges::width(repeats)
  )

  ## Union coverage is the amount of unique genomic sequence
  ## classified as repetitive before resolving annotation identity.
  input_union <- IRanges::reduce(
    repeats,
    ignore.strand = TRUE
  )

  input_union_bp <- sum(
    IRanges::width(input_union)
  )


  ## ============================================================
  ## Internal function for resolving one chromosome
  ## ============================================================

  resolve_one_chr <- function(chr_repeats) {

    ## Properties of original annotations.
    ## These must never change during conflict resolution.
    original_id <- S4Vectors::mcols(chr_repeats)$original_id
    original_width <- IRanges::width(chr_repeats)

    ## ----------------------------------------------------------
    ## Parse divergence score
    ## ----------------------------------------------------------

    score_raw <- S4Vectors::mcols(chr_repeats)[[score_col]]
    score_chr <- as.character(score_raw)

    ## Treat standard GFF missing-score representations as NA.
    score_chr[score_chr == "." | score_chr == ""] <- NA_character_

    score_num <- suppressWarnings(
      base::as.numeric(score_chr)
    )

    malformed_score <- is.na(score_num) & !is.na(score_chr)

    if (any(malformed_score)) {
      stop(
        "Some values in '",
        score_col,
        "' could not be converted to numeric divergence values."
      )
    }

    valid_score <- is.finite(score_num)


    ## ----------------------------------------------------------
    ## Create atomic, non-overlapping genomic segments
    ##
    ## with.revmap = TRUE records which original annotations
    ## overlap each resulting segment.
    ## ----------------------------------------------------------

    atomic <- GenomicRanges::disjoin(
      chr_repeats,
      with.revmap = TRUE,
      ignore.strand = TRUE
    )

    revmap <- S4Vectors::mcols(atomic)$revmap


    ## ----------------------------------------------------------
    ## Select the winning annotation for an atomic segment
    ##
    ## idx contains LOCAL indices into chr_repeats.
    ##
    ## Priority:
    ##   1. valid score before missing score
    ##   2. lower divergence
    ##   3. longer original annotation
    ##   4. lower original_id
    ## ----------------------------------------------------------

    choose_winner <- function(idx) {

      missing_score <- !valid_score[idx]

      score_rank <- base::ifelse(
        missing_score,
        Inf,
        score_num[idx]
      )

      ranking <- base::order(
        missing_score,
        score_rank,
        -original_width[idx],
        original_id[idx]
      )

      ## Return LOCAL index into chr_repeats.
      idx[ranking[1L]]
    }


    winner_local <- base::vapply(
      as.list(revmap),
      choose_winner,
      integer(1)
    )


    ## ----------------------------------------------------------
    ## Copy winning annotation metadata onto each atomic segment
    ## ----------------------------------------------------------

    resolved_atomic <- atomic

    resolved_atomic <- GenomicRanges::`strand<-`(
      resolved_atomic,
      value = GenomicRanges::strand(
        chr_repeats[winner_local]
      )
    )

    winner_metadata <- S4Vectors::mcols(
      chr_repeats
    )[winner_local, , drop = FALSE]

    resolved_atomic <- S4Vectors::`mcols<-`(
      resolved_atomic,
      value = winner_metadata
    )

    S4Vectors::mcols(resolved_atomic)$original_width <-
      original_width[winner_local]

    ## Temporary local index used to reconstruct pieces belonging
    ## to the same original RepeatMasker annotation.
    S4Vectors::mcols(resolved_atomic)$winner_local <-
      winner_local


    ## ----------------------------------------------------------
    ## Rejoin adjacent atomic pieces won by the same annotation
    ##
    ## disjoin() introduces boundaries at every competing repeat
    ## boundary. If the same original annotation wins on both
    ## sides, those artificial cuts should be removed.
    ## ----------------------------------------------------------

    winner_groups <- base::split(
      seq_along(resolved_atomic),
      S4Vectors::mcols(resolved_atomic)$winner_local
    )

    resolved_parts <- base::lapply(
      names(winner_groups),
      function(group_name) {

        winner_idx <- as.integer(group_name)

        atomic_idx <- winner_groups[[group_name]]

        x <- resolved_atomic[atomic_idx]

        ## Only pieces assigned to this same original annotation
        ## are reduced together.
        y <- IRanges::reduce(
          x,
          ignore.strand = FALSE
        )

        ## reduce() drops metadata, so restore metadata from the
        ## original winning RepeatMasker annotation.
        original_metadata <- S4Vectors::mcols(
          chr_repeats[winner_idx]
        )

        restored_metadata <- original_metadata[
          rep(1L, length(y)),
          ,
          drop = FALSE
        ]

        y <- S4Vectors::`mcols<-`(
          y,
          value = restored_metadata
        )

        S4Vectors::mcols(y)$original_width <-
          rep(original_width[winner_idx], length(y))

        y
      }
    )


    ## ----------------------------------------------------------
    ## Combine surviving pieces on this chromosome
    ## ----------------------------------------------------------

    resolved_chr <- do.call(
      c,
      unname(resolved_parts)
    )

    chr_order <- base::order(
      BiocGenerics::start(resolved_chr),
      BiocGenerics::end(resolved_chr)
    )

    resolved_chr <- resolved_chr[chr_order]


    ## ----------------------------------------------------------
    ## Number fragments derived from each original annotation
    ## ----------------------------------------------------------

    surviving_ids <- S4Vectors::mcols(
      resolved_chr
    )$original_id

    fragment_index <- integer(length(resolved_chr))

    id_groups <- base::split(
      seq_along(resolved_chr),
      surviving_ids
    )

    for (idx in id_groups) {
      fragment_index[idx] <- seq_along(idx)
    }

    S4Vectors::mcols(resolved_chr)$fragment_index <-
      fragment_index


    ## ----------------------------------------------------------
    ## Validate chromosome-level coverage
    ##
    ## Resolution should redistribute ownership of bases but must
    ## not add or remove repeat-covered genomic sequence.
    ## ----------------------------------------------------------

    original_union_chr <- IRanges::reduce(
      chr_repeats,
      ignore.strand = TRUE
    )

    original_union_bp_chr <- sum(
      IRanges::width(original_union_chr)
    )

    resolved_bp_chr <- sum(
      IRanges::width(resolved_chr)
    )

    if (resolved_bp_chr != original_union_bp_chr) {
      stop(
        "Coverage validation failed while resolving chromosome ",
        as.character(GenomeInfoDb::seqnames(chr_repeats)[1]),
        "."
      )
    }


    ## The resolved annotation set itself must contain no overlaps.
    resolved_union_chr <- IRanges::reduce(
      resolved_chr,
      ignore.strand = TRUE
    )

    if (
      sum(IRanges::width(resolved_union_chr)) !=
      resolved_bp_chr
    ) {
      stop(
        "Resolved annotations still overlap on chromosome ",
        as.character(GenomeInfoDb::seqnames(chr_repeats)[1]),
        "."
      )
    }


    ## ----------------------------------------------------------
    ## Chromosome-level diagnostics
    ## ----------------------------------------------------------

    retained_original_ids <- unique(
      S4Vectors::mcols(resolved_chr)$original_id
    )

    chr_name <- as.character(
      GenomeInfoDb::seqnames(chr_repeats)[1]
    )

    diagnostics <- data.frame(
      chromosome = chr_name,
      input_annotations = length(chr_repeats),
      retained_annotations = length(retained_original_ids),
      removed_annotations =
        length(chr_repeats) - length(retained_original_ids),
      output_fragments = length(resolved_chr),
      raw_annotation_bp = sum(IRanges::width(chr_repeats)),
      unique_repeat_bp = original_union_bp_chr,
      redundant_overlap_bp =
        sum(IRanges::width(chr_repeats)) -
        original_union_bp_chr,
      resolved_bp = resolved_bp_chr,
      stringsAsFactors = FALSE
    )


    ## Optional repeat-family richness diagnostics.
    if (
      family_col %in%
      names(S4Vectors::mcols(chr_repeats))
    ) {

      input_families <- unique(
        as.character(
          S4Vectors::mcols(chr_repeats)[[family_col]]
        )
      )

      resolved_families <- unique(
        as.character(
          S4Vectors::mcols(resolved_chr)[[family_col]]
        )
      )

      diagnostics$input_families <-
        length(input_families)

      diagnostics$retained_families <-
        length(resolved_families)

      diagnostics$removed_families <-
        length(
          base::setdiff(
            input_families,
            resolved_families
          )
        )
    }


    list(
      resolved = resolved_chr,
      diagnostics = diagnostics
    )
  }


  ## ============================================================
  ## Split genome into chromosome-specific problems
  ## ============================================================

  chr_names <- as.character(
    GenomeInfoDb::seqnames(repeats)
  )

  repeats_by_chr <- base::split(
    repeats,
    chr_names
  )

  if (isTRUE(verbose)) {
    message(
      "Resolving ",
      length(repeats_by_chr),
      " chromosomes using ",
      mc.cores,
      " core",
      if (mc.cores == 1L) "." else "s."
    )
  }


  ## ============================================================
  ## Resolve chromosomes
  ##
  ## mclapply() works by forking on macOS/Linux.
  ## On Windows we fall back to ordinary lapply().
  ## ============================================================

  if (mc.cores > 1L && .Platform$OS.type != "windows") {

    chr_results <- parallel::mclapply(
      repeats_by_chr,
      resolve_one_chr,
      mc.cores = mc.cores
    )

  } else {

    chr_results <- base::lapply(
      repeats_by_chr,
      resolve_one_chr
    )
  }


  ## ============================================================
  ## Recombine chromosome results
  ## ============================================================

  resolved_list <- base::lapply(
    chr_results,
    function(x) x$resolved
  )

  resolved <- do.call(
    c,
    unname(resolved_list)
  )

  resolved_order <- base::order(
    as.character(GenomeInfoDb::seqnames(resolved)),
    BiocGenerics::start(resolved),
    BiocGenerics::end(resolved)
  )

  resolved <- resolved[resolved_order]


  ## ============================================================
  ## Combine chromosome diagnostics
  ## ============================================================

  diagnostics_by_chr <- do.call(
    rbind,
    base::lapply(
      chr_results,
      function(x) x$diagnostics
    )
  )

  rownames(diagnostics_by_chr) <- NULL


  ## ============================================================
  ## Genome-wide validation
  ## ============================================================

  resolved_bp <- sum(
    IRanges::width(resolved)
  )

  if (resolved_bp != input_union_bp) {
    stop(
      "Genome-wide validation failed: resolved coverage (",
      resolved_bp,
      " bp) does not equal original unique coverage (",
      input_union_bp,
      " bp)."
    )
  }


  resolved_union <- IRanges::reduce(
    resolved,
    ignore.strand = TRUE
  )

  if (
    sum(IRanges::width(resolved_union)) !=
    resolved_bp
  ) {
    stop(
      "Genome-wide validation failed: final annotations overlap."
    )
  }


  ## ============================================================
  ## Genome-wide diagnostics
  ## ============================================================

  retained_ids <- unique(
    S4Vectors::mcols(resolved)$original_id
  )

  diagnostics_total <- list(
    input_annotations = input_annotation_count,
    retained_annotations = length(retained_ids),
    removed_annotations =
      input_annotation_count - length(retained_ids),
    output_fragments = length(resolved),
    raw_annotation_bp = input_raw_bp,
    unique_repeat_bp = input_union_bp,
    redundant_overlap_bp =
      input_raw_bp - input_union_bp,
    resolved_bp = resolved_bp
  )


  if (
    family_col %in%
    names(S4Vectors::mcols(repeats))
  ) {

    input_families <- unique(
      as.character(
        S4Vectors::mcols(repeats)[[family_col]]
      )
    )

    resolved_families <- unique(
      as.character(
        S4Vectors::mcols(resolved)[[family_col]]
      )
    )

    diagnostics_total$input_families <-
      length(input_families)

    diagnostics_total$retained_families <-
      length(resolved_families)

    diagnostics_total$removed_families <-
      length(
        base::setdiff(
          input_families,
          resolved_families
        )
      )
  }


  ## ============================================================
  ## Store diagnostics and settings with returned GRanges
  ## ============================================================

  output_metadata <- list(
    overlap_resolution = diagnostics_total,
    overlap_resolution_by_chromosome =
      diagnostics_by_chr,
    overlap_resolution_settings = list(
      score_col = score_col,
      family_col = family_col,
      mc.cores = mc.cores,
      priority = paste(
        "lower divergence;",
        "longer original annotation;",
        "lower original_id"
      )
    )
  )

  resolved <- S4Vectors::`metadata<-`(
    resolved,
    value = output_metadata
  )


  ## ============================================================
  ## Console summary
  ## ============================================================

  if (isTRUE(verbose)) {

    message("Overlap resolution complete.")

    message(
      diagnostics_total$input_annotations,
      " original annotations -> ",
      diagnostics_total$output_fragments,
      " non-overlapping output fragments."
    )

    message(
      diagnostics_total$removed_annotations,
      " original annotations were completely removed."
    )

    message(
      format(
        diagnostics_total$redundant_overlap_bp,
        big.mark = ",",
        scientific = FALSE
      ),
      " bp of redundant overlapping annotation were resolved."
    )

    message(
      "Final unique repeat coverage: ",
      format(
        diagnostics_total$resolved_bp,
        big.mark = ",",
        scientific = FALSE
      ),
      " bp."
    )
  }

  resolved
}
