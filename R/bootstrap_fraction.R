#' Calculate bootstrap estimates of repeat fraction
#'
#' Converts chromosome-wise block-bootstrap draws produced by
#' [bootstrap_block_draws()] into replicate-level estimates of repetitive DNA
#' content.
#'
#' By default, repeat fraction is calculated separately for each chromosome.
#' Alternatively, chromosomes can be combined into user-defined groups using
#' `chromosome_groups`. This is useful, for example, for combining all
#' autosomes while retaining the Z and W chromosomes as separate groups.
#'
#' For each bootstrap replicate and analysis group, the function sums repetitive
#' base pairs and total sampled base pairs across all sampled blocks assigned to
#' that group, then calculates:
#'
#' \deqn{
#'   F_b = \frac{\sum_i R_i}{\sum_i L_i}
#' }{
#'   F_b = sum(R_i) / sum(L_i)
#' }
#'
#' where \eqn{R_i} is the number of repetitive base pairs in sampled block
#' \eqn{i} and \eqn{L_i} is the length of that block.
#'
#' Bootstrap multiplicity is preserved: if a block is sampled more than once in
#' a replicate, it contributes multiple times to both the numerator and
#' denominator.
#'
#' When multiple chromosomes are assigned to the same group, their sampled base
#' pairs are pooled before calculating repeat fraction. Thus grouped estimates
#' are weighted by sampled genomic length rather than obtained by averaging
#' chromosome-specific repeat fractions.
#'
#' This function returns bootstrap replicate estimates only. It does not
#' calculate confidence intervals or replace the observed repeat fraction.
#'
#' @param block_data A list returned by [build_block_data()].
#'
#' @param bootstrap_draws An object of class `"block_bootstrap"` returned by
#'   [bootstrap_block_draws()].
#'
#' @param chromosome_groups Optional named character vector assigning
#'   chromosomes to analysis groups. Names must correspond to chromosome
#'   identifiers present in `block_data$block_summary$chromosome`, and values
#'   give the group labels. For example,
#'   `c(Chr1 = "Z", Chr2 = "A", Chr3 = "A", ChrW = "W")`.
#'   If `NULL`, each chromosome is treated as a separate group.
#'
#' @return A data frame with one row for each analysis group and bootstrap
#'   replicate, containing:
#'
#'   \describe{
#'   \item{`assembly`}{
#'   Assembly identifier.
#'   }
#'
#'   \item{`level`}{
#'   Character value describing the analysis level. This is `"chromosome"` when
#'   `chromosome_groups = NULL` and `"chromosome_group"` when chromosome
#'   groupings are supplied.
#'   }
#'
#'   \item{`group`}{
#'   Chromosome identifier when operating at chromosome level, or the supplied
#'   chromosome-group label when grouped analysis is requested.
#'   }
#'
#'   \item{`replicate`}{
#'   Integer bootstrap replicate number.
#'   }
#'
#'   \item{`repeat_bp`}{
#'   Total repetitive base pairs across all sampled blocks assigned to the
#'   analysis group.
#'   }
#'
#'   \item{`block_bp`}{
#'   Total sampled base pairs across all blocks assigned to the analysis group.
#'   }
#'
#'   \item{`repeat_fraction`}{
#'   Bootstrap estimate of repetitive DNA fraction, calculated as
#'   `repeat_bp / block_bp`.
#'   }
#'
#'   \item{`repeat_percent`}{
#'   Repeat fraction expressed as a percentage.
#'   }
#'   }
#'
#' @export
bootstrap_fraction <- function(block_data,
                               bootstrap_draws,
                               chromosome_groups = NULL) {

  ## ---- validation -------------------------------------------------------

  if (!is.list(block_data) ||
      is.null(block_data$block_summary)) {
    stop("block_data must be an object returned by build_block_data().")
  }

  if (!inherits(bootstrap_draws, "block_bootstrap")) {
    stop(
      "bootstrap_draws must be an object returned by bootstrap_block_draws()."
    )
  }

  block_summary <- block_data$block_summary

  required_cols <- c(
    "block_row",
    "assembly",
    "chromosome",
    "block_bp",
    "repeat_bp"
  )

  missing_cols <- setdiff(required_cols, names(block_summary))

  if (length(missing_cols) > 0L) {
    stop(
      "block_summary is missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  if (anyDuplicated(block_summary$block_row)) {
    stop("block_summary$block_row must contain unique values.")
  }

  ## Assembly agreement
  block_assembly <- unique(as.character(block_summary$assembly))

  if (length(block_assembly) == 1L &&
      !is.na(bootstrap_draws$assembly) &&
      block_assembly != bootstrap_draws$assembly) {
    stop("Assembly identifiers in block_data and bootstrap_draws do not match.")
  }

  chromosomes <- names(bootstrap_draws$draws)

  ## ---- define chromosome groups ----------------------------------------

  if (is.null(chromosome_groups)) {

    chromosome_groups <- stats::setNames(
      chromosomes,
      chromosomes
    )

    level_name <- "chromosome"

  } else {

    if (!is.character(chromosome_groups) ||
        is.null(names(chromosome_groups))) {
      stop(
        "chromosome_groups must be NULL or a named character vector."
      )
    }

    if (anyDuplicated(names(chromosome_groups))) {
      stop("Names in chromosome_groups must be unique.")
    }

    missing_chr <- setdiff(chromosomes, names(chromosome_groups))

    if (length(missing_chr) > 0L) {
      stop(
        "chromosome_groups is missing chromosomes: ",
        paste(missing_chr, collapse = ", ")
      )
    }

    chromosome_groups <- chromosome_groups[chromosomes]

    if (anyNA(chromosome_groups) ||
        any(chromosome_groups == "")) {
      stop("chromosome_groups contains missing or empty group labels.")
    }

    level_name <- "chromosome_group"
  }

  group_levels <- unique(unname(chromosome_groups))

  ## ---- lookup block rows ------------------------------------------------

  block_lookup <- stats::setNames(
    seq_len(nrow(block_summary)),
    as.character(block_summary$block_row)
  )

  ## ---- calculate chromosome-level bootstrap totals ---------------------

  chromosome_results <- vector("list", length(chromosomes))

  for (i in seq_along(chromosomes)) {

    chr <- chromosomes[i]
    draw_matrix <- bootstrap_draws$draws[[chr]]

    if (!is.matrix(draw_matrix)) {
      stop("Bootstrap draws for ", chr, " are not stored as a matrix.")
    }

    sampled_ids <- as.character(draw_matrix)

    row_index <- unname(block_lookup[sampled_ids])

    if (anyNA(row_index)) {
      stop(
        "bootstrap_draws contains block_row values not present in ",
        "block_data$block_summary."
      )
    }

    row_index <- matrix(
      row_index,
      nrow = nrow(draw_matrix),
      ncol = ncol(draw_matrix)
    )

    repeat_matrix <- matrix(
      block_summary$repeat_bp[row_index],
      nrow = nrow(draw_matrix),
      ncol = ncol(draw_matrix)
    )

    bp_matrix <- matrix(
      block_summary$block_bp[row_index],
      nrow = nrow(draw_matrix),
      ncol = ncol(draw_matrix)
    )

    chromosome_results[[i]] <- data.frame(
      chromosome = chr,
      group = unname(chromosome_groups[chr]),
      replicate = seq_len(nrow(draw_matrix)),
      repeat_bp = rowSums(repeat_matrix),
      block_bp = rowSums(bp_matrix),
      stringsAsFactors = FALSE
    )
  }

  chromosome_results <- do.call(
    rbind,
    chromosome_results
  )

  rownames(chromosome_results) <- NULL

  ## ---- pool chromosomes within groups ----------------------------------

  group_key <- interaction(
    chromosome_results$group,
    chromosome_results$replicate,
    drop = TRUE,
    lex.order = TRUE
  )

  split_rows <- split(
    seq_len(nrow(chromosome_results)),
    group_key
  )

  result <- lapply(
    split_rows,
    function(idx) {

      data.frame(
        assembly = bootstrap_draws$assembly,
        level = level_name,
        group = chromosome_results$group[idx[1]],
        replicate = chromosome_results$replicate[idx[1]],
        repeat_bp = sum(chromosome_results$repeat_bp[idx]),
        block_bp = sum(chromosome_results$block_bp[idx]),
        stringsAsFactors = FALSE
      )
    }
  )

  result <- do.call(rbind, result)
  rownames(result) <- NULL

  ## ---- derived statistics ----------------------------------------------

  result$repeat_fraction <-
    result$repeat_bp / result$block_bp

  result$repeat_percent <-
    100 * result$repeat_fraction

  ## Preserve requested group ordering
  result$group <- factor(
    result$group,
    levels = group_levels
  )

  result <- result[
    order(result$group, result$replicate),
    ,
    drop = FALSE
  ]

  rownames(result) <- NULL

  result
}
