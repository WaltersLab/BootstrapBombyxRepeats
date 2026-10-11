#' Divide chromosomes into approximately equal genomic blocks
#'
#' Divides each chromosome into a chromosome-specific number of contiguous,
#' non-overlapping blocks whose widths are as close as possible to
#' `target_width`. The complete chromosome is represented: there are no gaps
#' between blocks and no chromosome sequence is discarded.
#'
#' The number of blocks for a chromosome of length `L` is approximately
#' `L / target_width`, rounded to the nearest integer with a minimum of one
#' block. Once the number of blocks is determined, the chromosome is divided
#' into blocks of nearly equal size. Block widths within a chromosome therefore
#' differ by at most one base pair.
#'
#' @param chr_lengths Named numeric vector containing chromosome lengths in
#'   base pairs. Names are the sequence identifiers that will be used as
#'   `seqnames` in the returned `GRanges`.
#'
#' @param chromosome_map Optional named character vector mapping sequence
#'   identifiers to biological chromosome labels. Names must correspond to
#'   names in `chr_lengths`. If `NULL`, sequence identifiers themselves are
#'   used as chromosome labels.
#'
#' @param target_width Positive numeric value giving the desired approximate
#'   block width in base pairs. Default is 100000.
#'
#' @param assembly Single character string identifying the genome assembly or
#'   taxon. Stored as metadata for every block. Default is `NA_character_`.
#'
#' @return A `GenomicRanges::GRanges` object containing one range per genomic
#'   block. Metadata columns include:
#'
#'   \describe{
#'     \item{assembly}{Assembly identifier supplied by the user.}
#'     \item{chromosome}{Biological chromosome label.}
#'     \item{block_index}{Sequential block number within the chromosome.}
#'     \item{block_id}{Unique identifier formed from sequence name and block
#'       index.}
#'     \item{n_blocks}{Total number of blocks for that chromosome.}
#'   }
#'
#' @export
make_blocks <- function(chr_lengths,
                        chromosome_map = NULL,
                        target_width = 100000,
                        assembly = NA_character_) {

  ## ============================================================
  ## Validate chromosome lengths
  ## ============================================================

  if (!is.numeric(chr_lengths)) {
    stop("'chr_lengths' must be a named numeric vector.")
  }

  seq_ids <- names(chr_lengths)

  if (is.null(seq_ids) || any(seq_ids == "")) {
    stop("'chr_lengths' must have non-empty names.")
  }

  if (anyDuplicated(seq_ids)) {
    stop("Names in 'chr_lengths' must be unique.")
  }

  if (anyNA(chr_lengths) ||
      any(!is.finite(chr_lengths)) ||
      any(chr_lengths <= 0)) {
    stop("All chromosome lengths must be positive finite values.")
  }

  if (any(chr_lengths != floor(chr_lengths))) {
    stop("Chromosome lengths must be whole numbers of base pairs.")
  }

  chr_lengths <- stats::setNames(
    as.numeric(chr_lengths),
    seq_ids
  )


  ## ============================================================
  ## Validate target width
  ## ============================================================

  if (!is.numeric(target_width) ||
      length(target_width) != 1L ||
      is.na(target_width) ||
      !is.finite(target_width) ||
      target_width <= 0) {
    stop("'target_width' must be a single positive finite number.")
  }


  ## ============================================================
  ## Validate assembly identifier
  ## ============================================================

  if (length(assembly) != 1L) {
    stop("'assembly' must be a single character value.")
  }

  assembly <- as.character(assembly)


  ## ============================================================
  ## Set biological chromosome labels
  ## ============================================================

  if (is.null(chromosome_map)) {

    chromosome_map <- stats::setNames(
      seq_ids,
      seq_ids
    )

  } else {

    if (is.null(names(chromosome_map))) {
      stop("'chromosome_map' must be a named vector.")
    }

    missing_map <- base::setdiff(
      seq_ids,
      names(chromosome_map)
    )

    if (length(missing_map) > 0L) {
      stop(
        "Missing chromosome labels for: ",
        paste(missing_map, collapse = ", ")
      )
    }

    chromosome_map <- chromosome_map[seq_ids]

    if (anyNA(chromosome_map) ||
        any(as.character(chromosome_map) == "")) {
      stop("'chromosome_map' contains missing or empty chromosome labels.")
    }

    chromosome_map <- as.character(chromosome_map)
    names(chromosome_map) <- seq_ids
  }


  ## ============================================================
  ## Construct blocks chromosome by chromosome
  ## ============================================================

  block_tables <- base::lapply(
    seq_ids,
    function(seq_id) {

      L <- chr_lengths[[seq_id]]

      ## Number of blocks approximately target_width bp each.
      ##
      ## floor(x + 0.5) is used rather than round() so that values
      ## exactly halfway between integers always round upward.
      n_blocks <- max(
        1L,
        as.integer(
          floor(L / target_width + 0.5)
        )
      )

      ## Integer boundaries partitioning the chromosome exactly.
      bounds <- floor(
        (0:n_blocks) * L / n_blocks
      )

      ## Explicitly force the final boundary to chromosome length.
      bounds[n_blocks + 1L] <- L

      starts <- bounds[seq_len(n_blocks)] + 1
      ends <- bounds[seq_len(n_blocks) + 1L]

      block_index <- seq_len(n_blocks)

      data.frame(
        seqname = rep(seq_id, n_blocks),
        chromosome = rep(
          chromosome_map[[seq_id]],
          n_blocks
        ),
        block_index = block_index,
        start = starts,
        end = ends,
        n_blocks = rep(n_blocks, n_blocks),
        block_id = sprintf(
          "%s:%04d",
          seq_id,
          block_index
        ),
        stringsAsFactors = FALSE
      )
    }
  )


  block_table <- do.call(
    rbind,
    block_tables
  )

  rownames(block_table) <- NULL


  ## ============================================================
  ## Convert to GRanges
  ## ============================================================

  blocks <- GenomicRanges::GRanges(
    seqnames = block_table$seqname,
    ranges = IRanges::IRanges(
      start = block_table$start,
      end = block_table$end
    ),
    strand = "*",
    assembly = rep(
      assembly,
      nrow(block_table)
    ),
    chromosome = block_table$chromosome,
    block_index = block_table$block_index,
    block_id = block_table$block_id,
    n_blocks = block_table$n_blocks
  )


  ## Record complete chromosome lengths in the GRanges seqinfo.
  GenomeInfoDb::seqlengths(blocks)[seq_ids] <-
    chr_lengths[seq_ids]


  blocks
}
