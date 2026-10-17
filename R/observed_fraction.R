#' Calculate observed repeat fraction
#'
#' Calculates observed repetitive DNA content from the complete genomic block
#' data produced by [build_block_data()].
#'
#' By default, repeat fraction is calculated separately for each chromosome.
#' Alternatively, chromosomes can be combined into user-defined groups using
#' `chromosome_groups`. This is useful, for example, for calculating observed
#' repeat fraction separately for the W chromosome, Z chromosome, and all
#' autosomes combined.
#'
#' For each analysis group, repetitive base pairs and total block lengths are
#' summed across all blocks in the group, and repeat fraction is calculated as:
#'
#' \deqn{
#'   F = \frac{\sum_i R_i}{\sum_i L_i}
#' }{
#'   F = sum(R_i) / sum(L_i)
#' }
#'
#' where \eqn{R_i} is the number of repetitive base pairs in block \eqn{i} and
#' \eqn{L_i} is the length of that block.
#'
#' When multiple chromosomes are assigned to the same group, their base-pair
#' totals are pooled before calculating repeat fraction. Thus grouped estimates
#' are weighted by genomic length rather than obtained by averaging
#' chromosome-specific repeat fractions.
#'
#' @param block_data A list returned by [build_block_data()]. The
#'   `block_summary` component must contain the columns `assembly`,
#'   `chromosome`, `block_bp`, and `repeat_bp`.
#'
#' @param chromosome_groups Optional named character vector assigning
#'   chromosomes to analysis groups. Names must correspond to chromosome
#'   identifiers present in `block_data$block_summary$chromosome`, and values
#'   give the group labels. For example,
#'   `c(Chr1 = "Z", Chr2 = "A", Chr3 = "A", ChrW = "W")`.
#'   If `NULL`, each chromosome is treated as a separate group.
#'
#' @return A data frame with one row per analysis group containing:
#'
#'   \describe{
#'   \item{`assembly`}{
#'   Assembly identifier.
#'   }
#'
#'   \item{`level`}{
#'   `"chromosome"` when `chromosome_groups = NULL`, or
#'   `"chromosome_group"` when chromosome groups are supplied.
#'   }
#'
#'   \item{`group`}{
#'   Chromosome identifier or supplied chromosome-group label.
#'   }
#'
#'   \item{`repeat_bp`}{
#'   Total repetitive base pairs across all blocks in the analysis group.
#'   }
#'
#'   \item{`block_bp`}{
#'   Total base pairs across all blocks in the analysis group.
#'   }
#'
#'   \item{`repeat_fraction`}{
#'   Observed repeat fraction, calculated as `repeat_bp / block_bp`.
#'   }
#'
#'   \item{`repeat_percent`}{
#'   Observed repeat fraction expressed as a percentage.
#'   }
#'   }
#'
#' @export
observed_fraction <- function(block_data,
                              chromosome_groups = NULL) {

  ## ---- validation -------------------------------------------------------

  if (!is.list(block_data) ||
      is.null(block_data$block_summary)) {
    stop("block_data must be an object returned by build_block_data().")
  }

  block_summary <- block_data$block_summary

  required_cols <- c(
    "assembly",
    "chromosome",
    "block_bp",
    "repeat_bp"
  )

  missing_cols <- setdiff(
    required_cols,
    names(block_summary)
  )

  if (length(missing_cols) > 0L) {
    stop(
      "block_summary is missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  if (!is.numeric(block_summary$block_bp) ||
      !is.numeric(block_summary$repeat_bp)) {
    stop("block_bp and repeat_bp must be numeric.")
  }

  if (anyNA(block_summary$block_bp) ||
      anyNA(block_summary$repeat_bp)) {
    stop("block_bp and repeat_bp may not contain missing values.")
  }

  if (any(block_summary$block_bp <= 0)) {
    stop("block_bp must contain positive values.")
  }

  ## Validate that this block_data object represents exactly one assembly
  assemblies <- unique(
    as.character(block_summary$assembly)
  )

  assemblies <- assemblies[
    !is.na(assemblies)
  ]

  if (length(assemblies) != 1L) {
    stop("block_data must contain exactly one assembly.")
  }

  assembly <- assemblies[1]

  ## Determine chromosome ordering
  chromosomes <- unique(
    as.character(block_summary$chromosome)
  )

  if (is.factor(block_summary$chromosome)) {
    chromosomes <- levels(block_summary$chromosome)

    chromosomes <- chromosomes[
      chromosomes %in% as.character(block_summary$chromosome)
    ]
  }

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

    missing_chr <- setdiff(
      chromosomes,
      names(chromosome_groups)
    )

    if (length(missing_chr) > 0L) {
      stop(
        "chromosome_groups is missing chromosomes: ",
        paste(missing_chr, collapse = ", ")
      )
    }

    chromosome_groups <- chromosome_groups[
      chromosomes
    ]

    if (anyNA(chromosome_groups) ||
        any(chromosome_groups == "")) {
      stop(
        "chromosome_groups contains missing or empty group labels."
      )
    }

    level_name <- "chromosome_group"
  }

  group_levels <- unique(
    unname(chromosome_groups)
  )

  ## ---- assign blocks to analysis groups --------------------------------

  block_chr <- as.character(
    block_summary$chromosome
  )

  block_group <- unname(
    chromosome_groups[block_chr]
  )

  ## ---- summarize observed totals ---------------------------------------

  result <- lapply(
    group_levels,
    function(group_name) {

      idx <- which(
        block_group == group_name
      )

      repeat_bp <- sum(
        block_summary$repeat_bp[idx]
      )

      block_bp <- sum(
        block_summary$block_bp[idx]
      )

      data.frame(
        assembly = assembly,
        level = level_name,
        group = group_name,
        repeat_bp = repeat_bp,
        block_bp = block_bp,
        repeat_fraction = repeat_bp / block_bp,
        repeat_percent = 100 * repeat_bp / block_bp,
        stringsAsFactors = FALSE
      )
    }
  )

  result <- do.call(
    rbind,
    result
  )

  rownames(result) <- NULL

  result$group <- factor(
    result$group,
    levels = group_levels
  )

  result
}
