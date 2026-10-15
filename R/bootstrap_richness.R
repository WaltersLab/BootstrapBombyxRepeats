#' Calculate bootstrap estimates of repeat-family richness
#'
#' Converts chromosome-wise block-bootstrap draws produced by
#' [bootstrap_block_draws()] into replicate-level estimates of repeat-family
#' richness.
#'
#' By default, richness is calculated separately for each chromosome.
#' Alternatively, chromosomes can be combined into user-defined groups using
#' `chromosome_groups`. This is useful, for example, for estimating richness
#' separately for the W chromosome, Z chromosome, and all autosomes combined.
#'
#' Because ordinary bootstrap resampling omits some of the original genomic
#' blocks from each replicate, the number of repeat families detected in a
#' bootstrap replicate is expected to be lower than the observed richness.
#' This function therefore calculates both the raw number of detected families
#' and an incidence-corrected richness estimate based on inverse inclusion
#' probabilities.
#'
#' For a single chromosome containing \eqn{N} blocks, if repeat family
#' \eqn{f} occurs in \eqn{k_f} blocks, its probability of being detected at
#' least once in a bootstrap replicate of \eqn{N} draws is:
#'
#' \deqn{
#'   \pi_f = 1 - (1 - k_f/N)^N
#' }{
#'   pi_f = 1 - (1 - k_f/N)^N
#' }
#'
#' A detected family therefore contributes \eqn{1/\pi_f} to the corrected
#' richness estimate.
#'
#' When several chromosomes are combined into a group, chromosomes remain
#' independently resampled according to the bootstrap design. If family
#' \eqn{f} occurs in \eqn{k_{fc}} of the \eqn{N_c} blocks on chromosome
#' \eqn{c}, its probability of being detected somewhere in the chromosome
#' group is:
#'
#' \deqn{
#'   \pi_f =
#'   1 -
#'   \prod_c (1 - k_{fc}/N_c)^{N_c}
#' }{
#'   pi_f = 1 - product((1 - k_fc/N_c)^N_c)
#' }
#'
#' Thus a family occurring on multiple chromosomes contributes only once to
#' the richness of the combined chromosome group.
#'
#' Bootstrap multiplicity does not increase richness: a family is considered
#' detected if it occurs in at least one sampled block, regardless of how many
#' times that block or family is represented in the bootstrap sample.
#'
#' This function returns bootstrap replicate estimates only. The observed
#' repeat-family richness should be calculated from the complete observed
#' chromosome or chromosome group and used as the point estimate when
#' constructing confidence intervals.
#'
#' @param block_data A list returned by [build_block_data()]. It must contain
#'   `block_summary` and `block_family` components.
#'
#' @param bootstrap_draws An object of class `"block_bootstrap"` returned by
#'   [bootstrap_block_draws()].
#'
#' @param chromosome_groups Optional named character vector assigning
#'   chromosomes to analysis groups. Names must correspond to chromosome
#'   identifiers present in the bootstrap draws, and values give the group
#'   labels. For example,
#'   `c(Chr1 = "Z", Chr2 = "A", Chr3 = "A", ChrW = "W")`.
#'   If `NULL`, each chromosome is treated as a separate group.
#'
#' @param family_col Character string giving the repeat-family column in
#'   `block_data$block_family`. Default is `"repeat_family"`.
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
#'   `"chromosome"` when `chromosome_groups = NULL`, or
#'   `"chromosome_group"` when chromosome groups are supplied.
#'   }
#'
#'   \item{`group`}{
#'   Chromosome identifier or supplied chromosome-group label.
#'   }
#'
#'   \item{`replicate`}{
#'   Integer bootstrap replicate number.
#'   }
#'
#'   \item{`richness_detected`}{
#'   Number of distinct repeat families detected in the sampled blocks of the
#'   bootstrap replicate.
#'   }
#'
#'   \item{`richness_corrected`}{
#'   Incidence-corrected richness estimate obtained by summing
#'   \eqn{1/\pi_f} over all families detected in the bootstrap replicate.
#'   }
#'   }
#'
#' @export
bootstrap_richness <- function(block_data,
                               bootstrap_draws,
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

  if (!inherits(bootstrap_draws, "block_bootstrap")) {
    stop(
      "bootstrap_draws must be an object returned by bootstrap_block_draws()."
    )
  }

  block_summary <- block_data$block_summary
  block_family <- block_data$block_family

  required_summary <- c(
    "block_row",
    "assembly",
    "chromosome"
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

  if (!(family_col %in% names(block_family))) {
    stop(
      "family_col '",
      family_col,
      "' is not present in block_data$block_family."
    )
  }

  if (!("block_row" %in% names(block_family))) {
    stop("block_family must contain a block_row column.")
  }

  if (anyDuplicated(block_summary$block_row)) {
    stop("block_summary$block_row must contain unique values.")
  }

  if (anyNA(block_family[[family_col]])) {
    stop("Repeat-family identifiers may not contain missing values.")
  }

  ## Assembly agreement
  block_assembly <- unique(as.character(block_summary$assembly))

  if (length(block_assembly) == 1L &&
      !is.na(bootstrap_draws$assembly) &&
      block_assembly != bootstrap_draws$assembly) {
    stop(
      "Assembly identifiers in block_data and bootstrap_draws do not match."
    )
  }

  chromosomes <- names(bootstrap_draws$draws)

  if (is.null(chromosomes) || length(chromosomes) == 0L) {
    stop("bootstrap_draws does not contain named chromosome draws.")
  }

  ## All chromosomes should contain the same number of bootstrap replicates.
  n_boot_chr <- vapply(
    bootstrap_draws$draws,
    nrow,
    integer(1)
  )

  if (length(unique(n_boot_chr)) != 1L) {
    stop(
      "All chromosomes in bootstrap_draws must contain the same ",
      "number of bootstrap replicates."
    )
  }

  n_boot <- unique(n_boot_chr)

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

    chromosome_groups <- chromosome_groups[chromosomes]

    if (anyNA(chromosome_groups) ||
        any(chromosome_groups == "")) {
      stop(
        "chromosome_groups contains missing or empty group labels."
      )
    }

    level_name <- "chromosome_group"
  }

  group_levels <- unique(unname(chromosome_groups))

  ## ---- connect blocks to chromosomes -----------------------------------

  block_chr <- stats::setNames(
    as.character(block_summary$chromosome),
    as.character(block_summary$block_row)
  )

  bf_block <- as.character(block_family$block_row)

  if (any(!bf_block %in% names(block_chr))) {
    stop(
      "block_family contains block_row values not present in block_summary."
    )
  }

  bf_chr <- unname(block_chr[bf_block])
  bf_family <- as.character(block_family[[family_col]])

  ## Only presence/absence of a family within a block matters for richness.
  ## Remove duplicate block-family combinations if present.
  family_pairs <- unique(
    data.frame(
      block_row = bf_block,
      chromosome = bf_chr,
      family = bf_family,
      stringsAsFactors = FALSE
    )
  )

  ## ---- integer family identifiers --------------------------------------

  family_levels <- unique(family_pairs$family)

  family_id <- stats::setNames(
    seq_along(family_levels),
    family_levels
  )

  family_pairs$family_id <- unname(
    family_id[family_pairs$family]
  )

  ## Store the families found in each genomic block. Integer IDs make the
  ## replicate-level operations substantially lighter than repeated strings.
  families_by_block <- split(
    family_pairs$family_id,
    family_pairs$block_row
  )

  ## ---- process each chromosome group -----------------------------------

  results <- vector(
    "list",
    length(group_levels)
  )

  for (g in seq_along(group_levels)) {

    group_name <- group_levels[g]

    group_chromosomes <- chromosomes[
      chromosome_groups[chromosomes] == group_name
    ]

    ## Number of blocks actually drawn per chromosome. This directly reflects
    ## the bootstrap sampling design.
    n_blocks <- vapply(
      bootstrap_draws$draws[group_chromosomes],
      ncol,
      integer(1)
    )

    ## Families occurring anywhere in this chromosome group.
    group_pairs <- family_pairs[
      family_pairs$chromosome %in% group_chromosomes,
      ,
      drop = FALSE
    ]

    group_family_ids <- sort(
      unique(group_pairs$family_id)
    )

    ## ---- inclusion probabilities ---------------------------------------

    ## k_fc = number of blocks on chromosome c containing family f.
    ##
    ## Each row of the table is a chromosome; each column is a repeat family.

    chr_factor <- factor(
      group_pairs$chromosome,
      levels = group_chromosomes
    )

    family_factor <- factor(
      group_pairs$family_id,
      levels = group_family_ids
    )

    k_fc <- table(
      chr_factor,
      family_factor
    )

    ## Probability that a family is missed from every sampled block on every
    ## chromosome in the group.
    miss_probability <- apply(
      k_fc,
      2L,
      function(k) {

        prod(
          (1 - k / n_blocks)^n_blocks
        )
      }
    )

    inclusion_probability <- 1 - miss_probability

    if (any(inclusion_probability <= 0 |
            inclusion_probability > 1)) {
      stop(
        "Invalid repeat-family inclusion probabilities were calculated."
      )
    }

    group_weights <- stats::setNames(
      1 / inclusion_probability,
      group_family_ids
    )

    ## ---- bootstrap replicate richness ----------------------------------

    richness_detected <- integer(n_boot)
    richness_corrected <- numeric(n_boot)

    for (b in seq_len(n_boot)) {

      ## Combine sampled blocks from every chromosome in the group.
      ## unique() is appropriate here because block multiplicity affects
      ## coverage statistics but not whether a repeat family was detected.
      sampled_blocks <- unique(
        unlist(
          lapply(
            group_chromosomes,
            function(chr) {
              bootstrap_draws$draws[[chr]][b, ]
            }
          ),
          use.names = FALSE
        )
      )

      ## Retrieve all families occurring in at least one sampled block.
      detected_family_ids <- unique(
        unlist(
          families_by_block[
            as.character(sampled_blocks)
          ],
          use.names = FALSE
        )
      )

      ## Blocks without annotated repeats can produce an empty family set.
      if (length(detected_family_ids) == 0L) {

        richness_detected[b] <- 0L
        richness_corrected[b] <- 0

      } else {

        richness_detected[b] <-
          length(detected_family_ids)

        weights <- group_weights[
          as.character(detected_family_ids)
        ]

        if (anyNA(weights)) {
          stop(
            "A detected repeat family does not have a calculated ",
            "inclusion probability."
          )
        }

        richness_corrected[b] <-
          sum(weights)
      }
    }

    results[[g]] <- data.frame(
      assembly = bootstrap_draws$assembly,
      level = level_name,
      group = group_name,
      replicate = seq_len(n_boot),
      richness_detected = richness_detected,
      richness_corrected = richness_corrected,
      stringsAsFactors = FALSE
    )
  }

  ## ---- combine groups ---------------------------------------------------

  result <- do.call(
    rbind,
    results
  )

  rownames(result) <- NULL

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
