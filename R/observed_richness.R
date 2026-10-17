#' Calculate observed repeat-family richness
#'
#' Calculates observed repeat-family richness from the complete genomic block
#' data produced by [build_block_data()].
#'
#' By default, richness is calculated separately for each chromosome.
#' Alternatively, chromosomes can be combined into user-defined groups using
#' `chromosome_groups`. This is useful, for example, for calculating observed
#' richness separately for the W chromosome, Z chromosome, and all autosomes
#' combined.
#'
#' Richness is defined as the number of distinct repeat families represented
#' in the complete set of blocks belonging to an analysis group. When multiple
#' chromosomes are combined into the same group, a repeat family occurring on
#' more than one chromosome is counted only once.
#'
#' The total genomic length represented by each analysis group is returned as
#' `block_bp`, and the total number of base pairs annotated as repetitive is
#' returned as `repeat_bp`.
#'
#' Unlike [bootstrap_richness()], this function does not apply an
#' inclusion-probability correction. It operates on the complete observed block
#' data and therefore reports the directly observed number of distinct repeat
#' families. This observed richness is intended to serve as the point estimate
#' when bootstrap confidence intervals are calculated from corrected bootstrap
#' richness estimates.
#'
#' @param block_data A list returned by [build_block_data()]. It must contain
#'   `block_summary` and `block_family` components. The `block_summary`
#'   component must contain `block_row`, `assembly`, `chromosome`, `block_bp`,
#'   and `repeat_bp`.
#'
#' @param chromosome_groups Optional named character vector assigning
#'   chromosomes to analysis groups. Names must correspond to chromosome
#'   identifiers present in `block_data$block_summary$chromosome`, and values
#'   give the group labels. For example,
#'   `c(Chr1 = "Z", Chr2 = "A", Chr3 = "A", ChrW = "W")`.
#'   If `NULL`, each chromosome is treated as a separate group.
#'
#' @param family_col Character string giving the repeat-family column in
#'   `block_data$block_family`. Default is `"repeat_family"`.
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
#'   \item{`block_bp`}{
#'   Total number of base pairs represented by all genomic blocks in the
#'   analysis group.
#'   }
#'
#'   \item{`repeat_bp`}{
#'   Total number of repetitive base pairs across all genomic blocks in the
#'   analysis group.
#'   }
#'
#'   \item{`richness`}{
#'   Number of distinct repeat families observed across all blocks in the
#'   analysis group.
#'   }
#'   }
#'
#' @export
observed_richness <- function(block_data,
                              chromosome_groups = NULL,
                              family_col = "repeat_family") {

  ## ---- validation -------------------------------------------------------

  if (!is.list(block_data) ||
      is.null(block_data$block_summary) ||
      is.null(block_data$block_family)) {
    stop(
      "block_data must be an object returned by build_block_data() ",
      "containing block_summary and block_family."
    )
  }

  block_summary <- block_data$block_summary
  block_family <- block_data$block_family

  required_summary <- c(
    "block_row",
    "assembly",
    "chromosome",
    "block_bp",
    "repeat_bp"
  )

  missing_summary <- setdiff(
    required_summary,
    names(block_summary)
  )

  if (length(missing_summary) > 0L) {
    stop(
      "block_summary is missing required columns: ",
      paste(missing_summary, collapse = ", ")
    )
  }

  if (!("block_row" %in% names(block_family))) {
    stop("block_family must contain a block_row column.")
  }

  if (!(family_col %in% names(block_family))) {
    stop(
      "family_col '",
      family_col,
      "' is not present in block_data$block_family."
    )
  }

  if (anyDuplicated(block_summary$block_row)) {
    stop("block_summary$block_row must contain unique values.")
  }

  if (anyNA(block_family[[family_col]])) {
    stop("Repeat-family identifiers may not contain missing values.")
  }

  if (!is.numeric(block_summary$block_bp)) {
    stop("block_summary$block_bp must be numeric.")
  }

  if (!is.numeric(block_summary$repeat_bp)) {
    stop("block_summary$repeat_bp must be numeric.")
  }

  if (anyNA(block_summary$block_bp)) {
    stop("block_summary$block_bp may not contain missing values.")
  }

  if (anyNA(block_summary$repeat_bp)) {
    stop("block_summary$repeat_bp may not contain missing values.")
  }

  if (any(block_summary$block_bp <= 0)) {
    stop("block_summary$block_bp must contain positive values.")
  }

  if (any(block_summary$repeat_bp < 0)) {
    stop("block_summary$repeat_bp may not contain negative values.")
  }

  ## ---- validate assembly ------------------------------------------------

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

  ## ---- determine chromosome ordering -----------------------------------

  chromosomes <- unique(
    as.character(block_summary$chromosome)
  )

  if (is.factor(block_summary$chromosome)) {

    chromosomes <- levels(
      block_summary$chromosome
    )

    chromosomes <- chromosomes[
      chromosomes %in%
        as.character(block_summary$chromosome)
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

  block_group <- unname(
    chromosome_groups[
      as.character(block_summary$chromosome)
    ]
  )

  ## ---- connect block_family records to chromosomes ---------------------

  block_chr <- stats::setNames(
    as.character(block_summary$chromosome),
    as.character(block_summary$block_row)
  )

  family_block <- as.character(
    block_family$block_row
  )

  if (any(!family_block %in% names(block_chr))) {
    stop(
      "block_family contains block_row values not present in block_summary."
    )
  }

  family_chr <- unname(
    block_chr[family_block]
  )

  family_group <- unname(
    chromosome_groups[family_chr]
  )

  family_name <- as.character(
    block_family[[family_col]]
  )

  ## ---- calculate observed richness -------------------------------------

  result <- lapply(
    group_levels,
    function(group_name) {

      family_idx <- which(
        family_group == group_name
      )

      block_idx <- which(
        block_group == group_name
      )

      richness <- length(
        unique(family_name[family_idx])
      )

      block_bp <- sum(
        block_summary$block_bp[block_idx]
      )

      repeat_bp <- sum(
        block_summary$repeat_bp[block_idx]
      )

      data.frame(
        assembly = assembly,
        level = level_name,
        group = group_name,
        block_bp = block_bp,
        repeat_bp = repeat_bp,
        richness = richness,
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
