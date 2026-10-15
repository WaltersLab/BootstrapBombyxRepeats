  #' Generate chromosome-wise block-bootstrap resamples
  #'
  #' Generates bootstrap samples of genomic blocks independently within each
  #' chromosome. The function operates on the fixed genomic blocks produced by
  #' [build_block_data()] and records the identities of the blocks selected in
  #' each bootstrap replicate.
  #'
  #' For a chromosome containing \eqn{N} blocks, each bootstrap replicate samples
  #' exactly \eqn{N} blocks with replacement from the \eqn{N} observed blocks.
  #' Consequently, individual blocks may occur zero, one, or multiple times in a
  #' replicate. Chromosomes are resampled independently, and the number of draws
  #' for each chromosome is equal to its observed number of blocks.
  #'
  #' This function performs only the resampling step. It does not calculate
  #' bootstrap estimates of repeat fraction, repeat-family richness, or other
  #' statistics. Instead, it returns a reusable set of block selections that can
  #' subsequently be passed to summary functions. This allows multiple statistics
  #' to be calculated from the same bootstrap replicates.
  #'
  #' The bootstrap is conditional on the genomic assembly and its fixed block
  #' partition. It therefore represents spatial resampling of regions within an
  #' assembled chromosome rather than sampling among individuals, haplotypes, or
  #' independently assembled chromosomes.
  #'
  #' @param block_data A list returned by [build_block_data()]. The
  #'   `block_summary` component must contain one row per genomic block and the
  #'   columns `block_row`, `assembly`, `chromosome`, `block_index`, `block_id`,
  #'   and `block_bp`.
  #'
  #' @param n_boot Positive integer giving the number of bootstrap replicates to
  #'   generate. Default is `1000`.
  #'
  #' @param seed Optional integer random-number seed. If supplied, calling the
  #'   function with the same input data, `n_boot`, and `seed` will reproduce the
  #'   same block selections. If `NULL`, the current R random-number state is
  #'   used.
  #'
  #' @return An object of class `"block_bootstrap"`, implemented as a list with
  #'   the following components:
  #'
  #'   \describe{
  #'
  #'   \item{`assembly`}{
  #'   Character scalar giving the assembly identifier obtained from
  #'   `block_data$block_summary`. If more than one assembly identifier is present,
  #'   this value is `NA_character_`.
  #'   }
  #'
  #'   \item{`n_boot`}{
  #'   Integer giving the number of bootstrap replicates.
  #'   }
  #'
  #'   \item{`seed`}{
  #'   The random-number seed supplied to the function, or `NULL` if no seed was
  #'   supplied.
  #'   }
  #'
  #'   \item{`chromosome_info`}{
  #'   A data frame with one row per chromosome. It contains:
  #'   \itemize{
  #'     \item `chromosome`: chromosome identifier;
  #'     \item `n_blocks`: number of fixed genomic blocks on that chromosome and
  #'       therefore the number of block draws made in each bootstrap replicate;
  #'     \item `chromosome_bp`: total number of base pairs represented by those
  #'       blocks.
  #'   }
  #'   }
  #'
  #'   \item{`draws`}{
  #'   A named list with one element per chromosome. Each element is an integer
  #'   matrix with `n_boot` rows and `n_blocks` columns. Rows correspond to
  #'   bootstrap replicates and columns correspond to successive draws within a
  #'   replicate. Matrix entries are values of `block_row` from
  #'   `block_data$block_summary`.
  #'
  #'   Because sampling is performed with replacement, a `block_row` value may
  #'   appear multiple times within a matrix row, while other blocks may be absent
  #'   from that replicate. The matrix therefore preserves the multiplicity of
  #'   sampled blocks, which is required for statistics such as total repeat
  #'   fraction.
  #'
  #'   The `block_row` identifiers also provide the link to other components of
  #'   the object returned by [build_block_data()], particularly `block_summary`
  #'   and `block_family`. They can therefore be used to reconstruct repeat
  #'   coverage, repeat-family incidence, repeat-class composition, and other
  #'   chromosome-level statistics for each bootstrap replicate.
  #'   }
  #'
  #'   }
  #'
  #' @details
  #' The genomic blocks themselves are not regenerated during bootstrapping.
  #' [build_block_data()] first defines a fixed tiling of each chromosome, and this
  #' function repeatedly samples from those same block identities. Thus all
  #' stochasticity in the bootstrap comes from resampling blocks, not from changing
  #' block boundaries.
  #'
  #' Block resampling is stratified by chromosome. Blocks from one chromosome are
  #' never sampled into another chromosome. A chromosome containing \eqn{N} blocks
  #' contributes exactly \eqn{N} draws to every replicate, preserving its nominal
  #' genomic sampling effort.
  #'
  #' The returned draw matrices deliberately store only integer `block_row`
  #' identifiers rather than expanded copies of the block data. This keeps the
  #' bootstrap object relatively compact and permits the same draws to be reused
  #' for several downstream statistics.
  #'
  #' @examples
  #' \dontrun{
  #' boot <- bootstrap_block_draws(
  #'   moriBlocks,
  #'   n_boot = 1000,
  #'   seed = 1234
  #' )
  #'
  #' # Information about the chromosome-specific bootstrap design
  #' boot$chromosome_info
  #'
  #' # First five bootstrap replicates for ChrW
  #' boot$draws$ChrW[1:5, ]
  #'
  #' # Recover the blocks sampled in the first ChrW replicate
  #' idx <- boot$draws$ChrW[1, ]
  #' sampled_blocks <- moriBlocks$block_summary[
  #'   match(idx, moriBlocks$block_summary$block_row),
  #' ]
  #' }
  #'
  #' @export
bootstrap_block_draws <- function(block_data,
                                  n_boot = 1000L,
                                  seed = NULL) {

  ## ---- validation -------------------------------------------------------

  if (!is.list(block_data) ||
      is.null(block_data$block_summary)) {
    stop("block_data must be an object returned by build_block_data().")
  }

  block_summary <- block_data$block_summary

  required_cols <- c(
    "block_row",
    "assembly",
    "chromosome",
    "block_index",
    "block_id",
    "block_bp"
  )

  missing_cols <- setdiff(required_cols, names(block_summary))

  if (length(missing_cols) > 0L) {
    stop(
      "block_summary is missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  if (length(n_boot) != 1L ||
      !is.finite(n_boot) ||
      n_boot < 1 ||
      n_boot != as.integer(n_boot)) {
    stop("n_boot must be a positive integer.")
  }

  n_boot <- as.integer(n_boot)

  if (!is.null(seed)) {
    if (length(seed) != 1L ||
        !is.finite(seed) ||
        seed != as.integer(seed)) {
      stop("seed must be NULL or a single integer.")
    }

    set.seed(as.integer(seed))
  }

  ## ---- identify chromosomes --------------------------------------------

  chromosome <- as.character(block_summary$chromosome)

  chromosome_levels <- if (is.factor(block_summary$chromosome)) {
    levels(block_summary$chromosome)
  } else {
    unique(chromosome)
  }

  ## Retain only chromosomes actually present
  chromosome_levels <- chromosome_levels[
    chromosome_levels %in% chromosome
  ]

  ## ---- resample ---------------------------------------------------------

  draws <- stats::setNames(
    vector("list", length(chromosome_levels)),
    chromosome_levels
  )

  chromosome_info <- vector(
    "list",
    length(chromosome_levels)
  )

  for (i in seq_along(chromosome_levels)) {

    chr <- chromosome_levels[i]

    chr_rows <- which(chromosome == chr)

    block_rows <- block_summary$block_row[chr_rows]

    n_blocks <- length(block_rows)

    ## Each row = one bootstrap replicate
    ## Each column = one sampled block
    draws[[chr]] <- matrix(
      sample(
        block_rows,
        size = n_boot * n_blocks,
        replace = TRUE
      ),
      nrow = n_boot,
      ncol = n_blocks,
      byrow = TRUE
    )

    chromosome_info[[i]] <- data.frame(
      chromosome = chr,
      n_blocks = n_blocks,
      chromosome_bp = sum(block_summary$block_bp[chr_rows]),
      stringsAsFactors = FALSE
    )
  }

  chromosome_info <- do.call(rbind, chromosome_info)
  rownames(chromosome_info) <- NULL

  assembly <- unique(as.character(block_summary$assembly))

  if (length(assembly) != 1L) {
    assembly <- NA_character_
  }

  ## ---- return -----------------------------------------------------------

  result <- list(
    assembly = assembly,
    n_boot = n_boot,
    seed = seed,
    chromosome_info = chromosome_info,
    draws = draws
  )

  class(result) <- "block_bootstrap"

  result
}
