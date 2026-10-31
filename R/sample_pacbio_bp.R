#' Internal PacBio base-pair sampling engine
#'
#' Randomly orders reads without replacement and retains reads until cumulative
#' sequence length first reaches or exceeds `target_bp`.
#'
#' This internal function performs no input validation. It assumes that:
#'
#' * `inventory` contains valid, unique `read_row` values;
#' * `read_length` contains positive finite numeric values;
#' * `target_bp` is positive and does not exceed the available sequence length;
#' * `inventory` represents the intended taxon-by-chromosome sampling group.
#'
#' Input validation for standalone use is performed by [sample_pacbio_bp()].
#' High-level package functions may call this internal function after validating
#' their inputs once, avoiding repeated validation during large resampling
#' analyses.
#'
#' @param inventory A validated PacBio inventory subset containing at least
#'   `read_row` and `read_length`.
#'
#' @param target_bp Positive numeric target sequence depth.
#'
#' @return A list containing sampled `read_rows`, requested `target_bp`,
#'   actual `sampled_bp`, and `n_reads`.
#'
#' @keywords internal
.sample_pacbio_bp_core <- function(
    inventory,
    target_bp
) {

  order_idx <- sample.int(
    nrow(inventory),
    size = nrow(inventory),
    replace = FALSE
  )

  cumulative_bp <- cumsum(
    inventory$read_length[order_idx]
  )

  n_keep <- which(
    cumulative_bp >= target_bp
  )[1]

  selected_idx <- order_idx[
    seq_len(n_keep)
  ]

  list(
    read_rows = inventory$read_row[
      selected_idx
    ],
    target_bp = target_bp,
    sampled_bp = sum(
      inventory$read_length[
        selected_idx
      ]
    ),
    n_reads = n_keep
  )
}


#' Sample PacBio reads to a target sequence depth
#'
#' Randomly subsamples PacBio reads without replacement until the cumulative
#' read length first reaches or exceeds a specified target number of base
#' pairs.
#'
#' The input should represent a single taxon-by-chromosome group from the
#' inventory component of a `pacbio_data` object created by
#' [build_pacbio_data()].
#'
#' Reads are randomly ordered without replacement. Reads are then retained
#' sequentially until their cumulative length is greater than or equal to
#' `target_bp`. Because whole reads are sampled, the resulting sequence depth
#' will generally exceed `target_bp` by less than approximately one read
#' length.
#'
#' This exported function performs complete input validation before delegating
#' the actual sampling operation to the internal
#' `.sample_pacbio_bp_core()` function.
#'
#' @param inventory A data frame representing one taxon-by-chromosome subset
#'   of a PacBio inventory. It must contain `read_row` and `read_length`.
#'
#' @param target_bp Positive numeric value giving the target number of sampled
#'   base pairs.
#'
#' @param seed Optional integer random seed. If `NULL`, the current random
#'   number generator state is used.
#'
#' @return A list containing:
#'
#' \describe{
#'   \item{`read_rows`}{
#'   Integer `read_row` identifiers for sampled reads.
#'   }
#'
#'   \item{`target_bp`}{
#'   Requested target sequence depth.
#'   }
#'
#'   \item{`sampled_bp`}{
#'   Total sequence length represented by sampled reads.
#'   }
#'
#'   \item{`n_reads`}{
#'   Number of sampled reads.
#'   }
#' }
#'
#' @export
sample_pacbio_bp <- function(
    inventory,
    target_bp,
    seed = NULL
) {

  ## ---- validate inventory ----------------------------------------------

  if (!is.data.frame(inventory)) {
    stop("inventory must be a data frame.")
  }

  required <- c(
    "read_row",
    "read_length"
  )

  missing_cols <- setdiff(
    required,
    names(inventory)
  )

  if (length(missing_cols) > 0L) {
    stop(
      "inventory is missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  if (nrow(inventory) == 0L) {
    stop("inventory contains no reads.")
  }

  if (anyDuplicated(inventory$read_row)) {
    stop(
      "inventory$read_row must contain unique values."
    )
  }

  if (!is.numeric(inventory$read_length)) {
    stop(
      "inventory$read_length must be numeric."
    )
  }

  if (anyNA(inventory$read_length) ||
      any(!is.finite(inventory$read_length))) {
    stop(
      "inventory$read_length must contain finite, non-missing values."
    )
  }

  if (any(inventory$read_length <= 0)) {
    stop(
      "inventory$read_length must contain positive values."
    )
  }

  ## ---- validate sampling target ----------------------------------------

  if (!is.numeric(target_bp) ||
      length(target_bp) != 1L ||
      is.na(target_bp) ||
      !is.finite(target_bp) ||
      target_bp <= 0) {
    stop(
      "target_bp must be a single positive finite numeric value."
    )
  }

  ## ---- validate grouping -----------------------------------------------

  if ("taxon" %in% names(inventory) &&
      length(unique(inventory$taxon)) != 1L) {
    stop(
      "inventory must contain exactly one taxon."
    )
  }

  if ("chromosome" %in% names(inventory) &&
      length(unique(inventory$chromosome)) != 1L) {
    stop(
      "inventory must contain exactly one chromosome."
    )
  }

  ## ---- validate available sequence -------------------------------------

  available_bp <- sum(
    inventory$read_length
  )

  if (target_bp > available_bp) {
    stop(
      "target_bp exceeds the total available sequence length."
    )
  }

  ## ---- seed ------------------------------------------------------------

  if (!is.null(seed)) {
    set.seed(seed)
  }

  ## ---- sample ----------------------------------------------------------

  .sample_pacbio_bp_core(
    inventory = inventory,
    target_bp = target_bp
  )
}
