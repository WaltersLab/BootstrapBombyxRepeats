#' Build genomic block data for repeat bootstrap analyses
#'
#' Constructs fixed genomic blocks and summarizes repeat coverage and
#' repeat-family occurrence within each block.
#'
#' The input repeat annotations are expected to have already been filtered
#' and resolved with [resolve_repeat_overlaps()], so that no genomic position
#' belongs to more than one repeat annotation.
#'
#' @param repeats A `GenomicRanges::GRanges` object containing resolved,
#'   non-overlapping repeat annotations.
#'
#' @param chr_lengths Named numeric vector containing chromosome lengths in
#'   base pairs. Names must correspond to sequence names in `repeats`.
#'
#' @param chromosome_map Optional named character vector mapping assembly
#'   sequence identifiers to biological chromosome labels. If `NULL`,
#'   sequence identifiers themselves are used.
#'
#' @param assembly Single character string identifying the genome assembly
#'   or taxon.
#'
#' @param target_width Desired approximate genomic block width in base pairs.
#'   Default is 100000.
#'
#' @param family_col Character string naming the metadata column in `repeats`
#'   containing repeat-family identity. Default is `"repeat_family"`.
#'
#' @param repeat_classes Optional data frame containing columns
#'   `repeat_family` and `repeat_class`. Each repeat family must have no more
#'   than one class assignment.
#'
#' @return A list containing:
#'   \describe{
#'     \item{blocks}{The genomic blocks as a `GRanges` object.}
#'     \item{block_summary}{Data frame with one row per block and total
#'       repeat coverage.}
#'     \item{block_family}{Data frame with one row per observed
#'       block-by-repeat-family combination.}
#'     \item{observed}{Whole-chromosome observed repeat coverage and
#'       richness.}
#'     \item{settings}{Analysis settings used to construct the object.}
#'   }
#'
#' @export
build_block_data <- function(
    repeats,
    chr_lengths,
    chromosome_map = NULL,
    assembly,
    target_width = 100000,
    family_col = "repeat_family",
    repeat_classes = NULL) {

  ## ============================================================
  ## Validate repeat input
  ## ============================================================

  if (!inherits(repeats, "GRanges")) {
    stop("'repeats' must be a GRanges object.")
  }

  if (length(repeats) == 0L) {
    stop("'repeats' contains no annotations.")
  }

  if (!(family_col %in% names(S4Vectors::mcols(repeats)))) {
    stop(
      "The repeats GRanges must contain metadata column '",
      family_col,
      "'."
    )
  }

  repeat_family <- as.character(
    S4Vectors::mcols(repeats)[[family_col]]
  )

  if (anyNA(repeat_family) || any(repeat_family == "")) {
    stop("Every repeat annotation must have a repeat-family identity.")
  }


  ## ============================================================
  ## Validate chromosome lengths
  ## ============================================================

  if (!is.numeric(chr_lengths) ||
      is.null(names(chr_lengths)) ||
      any(names(chr_lengths) == "")) {
    stop("'chr_lengths' must be a named numeric vector.")
  }

  if (anyDuplicated(names(chr_lengths))) {
    stop("Names in 'chr_lengths' must be unique.")
  }

  if (anyNA(chr_lengths) ||
      any(!is.finite(chr_lengths)) ||
      any(chr_lengths <= 0)) {
    stop("All chromosome lengths must be positive finite values.")
  }


  ## ============================================================
  ## Validate assembly
  ## ============================================================

  if (length(assembly) != 1L || is.na(assembly)) {
    stop("'assembly' must be a single non-missing value.")
  }

  assembly <- as.character(assembly)


  ## ============================================================
  ## Validate sequence names and coordinates
  ## ============================================================

  repeat_seqnames <- unique(
    as.character(
      GenomeInfoDb::seqnames(repeats)
    )
  )

  missing_lengths <- base::setdiff(
    repeat_seqnames,
    names(chr_lengths)
  )

  if (length(missing_lengths) > 0L) {
    stop(
      "No chromosome length supplied for: ",
      paste(missing_lengths, collapse = ", ")
    )
  }

  repeat_limits <- unname(
    chr_lengths[
      as.character(
        GenomeInfoDb::seqnames(repeats)
      )
    ]
  )

  if (any(BiocGenerics::start(repeats) < 1L)) {
    stop("Some repeat annotations start before position 1.")
  }

  if (any(BiocGenerics::end(repeats) > repeat_limits)) {
    stop("Some repeat annotations extend beyond chromosome lengths.")
  }


  ## ============================================================
  ## Confirm annotations have already been overlap-resolved
  ## ============================================================

  repeat_union <- IRanges::reduce(
    repeats,
    ignore.strand = TRUE
  )

  annotation_bp <- sum(
    IRanges::width(repeats)
  )

  union_bp <- sum(
    IRanges::width(repeat_union)
  )

  if (annotation_bp != union_bp) {
    stop(
      "'repeats' contains overlapping annotations. ",
      "Run resolve_repeat_overlaps() before build_block_data()."
    )
  }


  ## ============================================================
  ## Construct genomic blocks
  ## ============================================================

  blocks <- make_blocks(
    chr_lengths = chr_lengths,
    chromosome_map = chromosome_map,
    target_width = target_width,
    assembly = assembly
  )


  ## ============================================================
  ## Block summary table
  ## ============================================================

  block_summary <- data.frame(
    block_row = seq_along(blocks),
    assembly = as.character(
      S4Vectors::mcols(blocks)$assembly
    ),
    seqname = as.character(
      GenomeInfoDb::seqnames(blocks)
    ),
    chromosome = as.character(
      S4Vectors::mcols(blocks)$chromosome
    ),
    block_index =
      S4Vectors::mcols(blocks)$block_index,
    block_id = as.character(
      S4Vectors::mcols(blocks)$block_id
    ),
    start = BiocGenerics::start(blocks),
    end = BiocGenerics::end(blocks),
    block_bp = IRanges::width(blocks),
    n_blocks =
      S4Vectors::mcols(blocks)$n_blocks,
    stringsAsFactors = FALSE
  )

  seq_levels <- names(chr_lengths)

  if (is.null(chromosome_map)) {
    chromosome_levels <- seq_levels
  } else {
    chromosome_levels <- as.character(
      chromosome_map[seq_levels]
    )
  }

  block_summary$seqname <- factor(
    block_summary$seqname,
    levels = seq_levels
  )

  block_summary$chromosome <- factor(
    block_summary$chromosome,
    levels = chromosome_levels
  )

  block_summary$repeat_bp <- 0L


  ## ============================================================
  ## Find block × annotation overlaps
  ##
  ## Because annotations are already mutually exclusive, these
  ## overlaps can be used for both total repeat coverage and
  ## repeat-family coverage.
  ## ============================================================

  hits <- GenomicRanges::findOverlaps(
    blocks,
    repeats,
    ignore.strand = TRUE
  )

  if (length(hits) > 0L) {

    overlap_ranges <- GenomicRanges::pintersect(
      blocks[S4Vectors::queryHits(hits)],
      repeats[S4Vectors::subjectHits(hits)],
      ignore.strand = TRUE
    )

    overlap_table <- data.frame(
      block_row = S4Vectors::queryHits(hits),
      repeat_family =
        repeat_family[S4Vectors::subjectHits(hits)],
      overlap_bp =
        IRanges::width(overlap_ranges),
      stringsAsFactors = FALSE
    )


    ## ----------------------------------------------------------
    ## Total repeat coverage by block
    ## ----------------------------------------------------------

    repeat_by_block <- stats::aggregate(
      overlap_bp ~ block_row,
      data = overlap_table,
      FUN = sum
    )

    block_summary$repeat_bp[
      repeat_by_block$block_row
    ] <- repeat_by_block$overlap_bp


    ## ----------------------------------------------------------
    ## Repeat-family coverage by block
    ##
    ## A family can have several annotations in the same block,
    ## so aggregate them into a single block × family record.
    ## ----------------------------------------------------------

    block_family <- stats::aggregate(
      overlap_bp ~ block_row + repeat_family,
      data = overlap_table,
      FUN = sum
    )



    ## Add block metadata.
    block_match <- match(
      block_family$block_row,
      block_summary$block_row
    )

    block_family$assembly <-
      block_summary$assembly[block_match]

    block_family$seqname <-
      block_summary$seqname[block_match]

    block_family$chromosome <-
      block_summary$chromosome[block_match]

    block_family$block_index <-
      block_summary$block_index[block_match]

    block_family$block_id <-
      block_summary$block_id[block_match]

    block_family$block_bp <-
      block_summary$block_bp[block_match]


    ## Put columns in a convenient order.
    block_family <- block_family[
      ,
      c(
        "block_row",
        "repeat_family",
        "overlap_bp",
        "assembly",
        "seqname",
        "chromosome",
        "block_index",
        "block_id",
        "block_bp"
      )
    ]

  } else {

    block_family <- data.frame(
      block_row = integer(),
      repeat_family = character(),
      overlap_bp = integer(),
      assembly = character(),
      seqname = character(),
      chromosome = character(),
      block_index = integer(),
      block_id = character(),
      block_bp = integer(),
      stringsAsFactors = FALSE
    )
  }


  ## ============================================================
  ## Repeat fraction per block
  ## ============================================================

  block_summary$repeat_fraction <-
    block_summary$repeat_bp /
    block_summary$block_bp


  ## ============================================================
  ## Optional repeat-class annotation
  ## ============================================================

  if (!is.null(repeat_classes)) {

    classes <- as.data.frame(
      repeat_classes,
      stringsAsFactors = FALSE
    )

    required <- c(
      "repeat_family",
      "repeat_class"
    )

    if (!all(required %in% names(classes))) {
      stop(
        "'repeat_classes' must contain columns ",
        "'repeat_family' and 'repeat_class'."
      )
    }

    classes <- classes[, required]

    classes$repeat_family <-
      as.character(classes$repeat_family)

    classes$repeat_class <-
      as.character(classes$repeat_class)


    ## Check whether a family maps to more than one class.
    class_split <- base::split(
      classes$repeat_class,
      classes$repeat_family
    )

    n_classes <- vapply(
      class_split,
      function(x) {
        length(unique(x))
      },
      integer(1)
    )

    if (any(n_classes > 1L)) {
      stop(
        "Some repeat families have more than one class assignment."
      )
    }


    ## Collapse exact duplicate family/class rows.
    classes <- unique(classes)


    missing_classes <- base::setdiff(
      unique(block_family$repeat_family),
      classes$repeat_family
    )

    if (length(missing_classes) > 0L) {
      stop(
        length(missing_classes),
        " repeat families have no class annotation. Examples: ",
        paste(
          utils::head(missing_classes, 10),
          collapse = ", "
        )
      )
    }


    class_match <- match(
      block_family$repeat_family,
      classes$repeat_family
    )

    block_family$repeat_class <-
      classes$repeat_class[class_match]
  }


  ## ============================================================
  ## Whole-chromosome observed statistics
  ## ============================================================

  chr_groups <- base::split(
    seq_len(nrow(block_summary)),
    interaction(
      block_summary$assembly,
      block_summary$seqname,
      block_summary$chromosome,
      drop = TRUE
    )
  )


  observed_list <- base::lapply(
    chr_groups,
    function(idx) {

      total_bp <- sum(
        block_summary$block_bp[idx]
      )

      repeat_bp <- sum(
        block_summary$repeat_bp[idx]
      )

      data.frame(
        assembly =
          block_summary$assembly[idx[1]],
        seqname =
          block_summary$seqname[idx[1]],
        chromosome =
          block_summary$chromosome[idx[1]],
        chromosome_bp = total_bp,
        repeat_bp = repeat_bp,
        repeat_fraction =
          repeat_bp / total_bp,
        repeat_percent =
          100 * repeat_bp / total_bp,
        stringsAsFactors = FALSE
      )
    }
  )


  observed <- do.call(
    rbind,
    observed_list
  )

  observed$seqname <- factor(
    observed$seqname,
    levels = seq_levels
  )

  observed$chromosome <- factor(
    observed$chromosome,
    levels = chromosome_levels
  )

  observed <- observed[
    order(observed$seqname),
    ,
    drop = FALSE
  ]

  rownames(observed) <- NULL


  ## ============================================================
  ## Whole-chromosome repeat-family richness
  ## ============================================================

  observed$richness <- 0L

  if (nrow(block_family) > 0L) {

    richness_key <- interaction(
      block_family$assembly,
      block_family$seqname,
      block_family$chromosome,
      drop = TRUE
    )

    richness_list <- base::split(
      block_family$repeat_family,
      richness_key
    )

    richness_values <- vapply(
      richness_list,
      function(x) {
        length(unique(x))
      },
      integer(1)
    )


    observed_key <- interaction(
      observed$assembly,
      observed$seqname,
      observed$chromosome,
      drop = TRUE
    )

    richness_match <- match(
      observed_key,
      names(richness_values)
    )

    has_richness <- !is.na(richness_match)

    observed$richness[has_richness] <-
      richness_values[
        richness_match[has_richness]
      ]
  }


  ## ============================================================
  ## Annotation coverage diagnostic
  ##
  ## Because input annotations are resolved, annotation_bp_sum
  ## should equal repeat_bp for each chromosome.
  ## ============================================================

  annotation_table <- data.frame(
    seqname = as.character(
      GenomeInfoDb::seqnames(repeats)
    ),
    annotation_bp =
      IRanges::width(repeats),
    stringsAsFactors = FALSE
  )

  annotation_summary <- stats::aggregate(
    annotation_bp ~ seqname,
    data = annotation_table,
    FUN = sum
  )

  annotation_match <- match(
    observed$seqname,
    annotation_summary$seqname
  )

  observed$annotation_bp_sum <- 0

  found <- !is.na(annotation_match)

  observed$annotation_bp_sum[found] <-
    annotation_summary$annotation_bp[
      annotation_match[found]
    ]

  observed$overlapping_annotation_bp <-
    observed$annotation_bp_sum -
    observed$repeat_bp


  ## ============================================================
  ## Return analysis object
  ## ============================================================

  list(
    blocks = blocks,
    block_summary = block_summary,
    block_family = block_family,
    observed = observed,
    settings = list(
      assembly = assembly,
      target_width = target_width,
      family_col = family_col
    )
  )
}
