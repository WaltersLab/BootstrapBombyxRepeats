#' Calculate observed repeat sharing between two assemblies
#'
#' Compares repeat-family composition between two assemblies on chromosomes
#' having the same chromosome name in both datasets.
#'
#' The function is intended for pairwise comparison of homologous chromosomes
#' between two taxa or assemblies. Chromosomes are matched by chromosome name.
#' Only chromosome names present in both datasets are analyzed; chromosomes
#' present in only one dataset are omitted.
#'
#' For each shared chromosome, the function calculates both presence/absence
#' similarity and abundance-based compositional similarity of repeat families.
#'
#' @section Chromosome matching:
#'
#' Chromosomes are compared using the intersection of chromosome names in the
#' two `block_data` objects. For example, `"Chr1"` in `block_data_1` is compared
#' with `"Chr1"` in `block_data_2`.
#'
#' Chromosomes lacking an identically named chromosome in the other dataset are
#' not analyzed. This deliberately restricts the analysis to simple one-to-one
#' chromosome comparisons. More complex homology relationships, such as
#' chromosome fusions or fissions, are not reconstructed by this function.
#'
#' Informational messages report chromosomes omitted from either dataset.
#'
#' @section Repeat-family identity:
#'
#' Repeat families are matched between datasets using the values in
#' `family_col`. The analysis therefore assumes that identical family labels in
#' the two datasets refer to the same biological repeat family. The function
#' does not attempt to reconcile synonyms, alternative naming conventions, or
#' taxon-specific family identifiers.
#'
#' @section Jaccard similarity:
#'
#' Jaccard similarity compares repeat-family presence or absence between the
#' two chromosomes. Let \eqn{F_1} and \eqn{F_2} be the sets of repeat families
#' observed on a chromosome in assemblies 1 and 2. Jaccard similarity is
#'
#' \deqn{
#' J = \frac{|F_1 \cap F_2|}{|F_1 \cup F_2|}
#' }
#'
#' where the numerator is the number of repeat families observed in both
#' assemblies and the denominator is the number observed in either assembly.
#'
#' Jaccard similarity ranges from 0 to 1. A value of 1 means that the two
#' chromosomes contain exactly the same set of repeat families, regardless of
#' their genomic abundance. A value of 0 means that no repeat family is shared.
#'
#' Because Jaccard similarity uses only presence or absence, a repeat family
#' occupying a few base pairs contributes equally to the statistic as a family
#' occupying several megabases. It therefore measures conservation of
#' repeat-family membership rather than conservation of repeat abundance.
#'
#' @section Bray-Curtis similarity:
#'
#' Bray-Curtis similarity incorporates the genomic abundance of each repeat
#' family. For each chromosome and assembly, the base pairs assigned to each
#' repeat family are first converted to proportions of all repetitive sequence
#' on that chromosome:
#'
#' \deqn{
#' p_{if} =
#' \frac{\mathrm{bp}_{if}}
#'      {\sum_f \mathrm{bp}_{if}}
#' }
#'
#' where \eqn{p_{if}} is the fraction of repetitive sequence assigned to family
#' \eqn{f} in assembly \eqn{i}.
#'
#' Using these normalized repeat compositions, Bray-Curtis dissimilarity is
#'
#' \deqn{
#' BC_D =
#' \frac{1}{2}
#' \sum_f |p_{1f} - p_{2f}|
#' }
#'
#' and Bray-Curtis similarity is
#'
#' \deqn{
#' BC_S = 1 - BC_D.
#' }
#'
#' Because the family abundances are normalized separately within each
#' chromosome, this statistic compares the composition of the repetitive
#' fraction rather than the absolute amount of repetitive DNA. Thus a
#' chromosome that is 95 percent repetitive can still have high Bray-Curtis
#' similarity to a chromosome that is 80 percent repetitive if the relative
#' contributions of repeat families are similar.
#'
#' For normalized compositions, Bray-Curtis similarity is equivalently
#'
#' \deqn{
#' BC_S = \sum_f \min(p_{1f}, p_{2f}),
#' }
#'
#' which can be interpreted as the fraction of repeat composition that can be
#' matched between the two chromosomes by repeat-family identity.
#'
#' Bray-Curtis similarity also ranges from 0 to 1. A value of 1 indicates
#' identical relative repeat-family composition, whereas 0 indicates that the
#' two chromosomes share no repeat-family abundance.
#'
#' Jaccard and Bray-Curtis therefore provide complementary measures:
#'
#' \itemize{
#'   \item Jaccard asks whether the same repeat families are present.
#'   \item Bray-Curtis asks whether repeat families occur in similar relative
#'   abundances.
#' }
#'
#' @param block_data_1 A list returned by [build_block_data()] for the first
#'   assembly. It must contain `block_summary` and `block_family` components.
#'
#' @param block_data_2 A list returned by [build_block_data()] for the second
#'   assembly.
#'
#' @param family_col Character string giving the repeat-family column in each
#'   `block_family` table. Default is `"repeat_family"`.
#'
#' @return A data frame with one row for each chromosome name shared between
#'   the two assemblies. Columns are:
#'
#'   \describe{
#'
#'   \item{`assembly_1`}{
#'   Assembly identifier for `block_data_1`.
#'   }
#'
#'   \item{`assembly_2`}{
#'   Assembly identifier for `block_data_2`.
#'   }
#'
#'   \item{`chromosome`}{
#'   Shared chromosome identifier.
#'   }
#'
#'   \item{`block_bp_1`, `block_bp_2`}{
#'   Total genomic base pairs represented by the chromosome in each assembly.
#'   }
#'
#'   \item{`repeat_bp_1`, `repeat_bp_2`}{
#'   Total base pairs annotated as repetitive on the chromosome in each
#'   assembly.
#'   }
#'
#'   \item{`richness_1`, `richness_2`}{
#'   Number of distinct repeat families observed on the chromosome in each
#'   assembly.
#'   }
#'
#'   \item{`shared`}{
#'   Number of repeat families observed in both assemblies.
#'   }
#'
#'   \item{`unique_1`, `unique_2`}{
#'   Number of repeat families observed only in assembly 1 or assembly 2,
#'   respectively.
#'   }
#'
#'   \item{`union`}{
#'   Number of distinct repeat families observed in either assembly.
#'   }
#'
#'   \item{`jaccard`}{
#'   Jaccard similarity of repeat-family presence/absence.
#'   }
#'
#'   \item{`bray_curtis_dissimilarity`}{
#'   Bray-Curtis dissimilarity calculated from normalized repeat-family
#'   abundances.
#'   }
#'
#'   \item{`bray_curtis_similarity`}{
#'   One minus Bray-Curtis dissimilarity.
#'   }
#'   }
#'
#' If either chromosome contains no repetitive sequence,
#' `bray_curtis_dissimilarity` and `bray_curtis_similarity` are returned as
#' `NA`, because a relative repeat composition cannot be defined.
#'
#' @export
observed_shared <- function(block_data_1,
                            block_data_2,
                            family_col = "repeat_family") {

  ## ---- helper validation ------------------------------------------------

  validate_block_data <- function(x, label) {

    if (!is.list(x) ||
        is.null(x$block_summary) ||
        is.null(x$block_family)) {
      stop(
        label,
        " must be an object returned by build_block_data() ",
        "containing block_summary and block_family."
      )
    }

    required_summary <- c(
      "block_row",
      "assembly",
      "chromosome",
      "block_bp",
      "repeat_bp"
    )

    missing_summary <- setdiff(
      required_summary,
      names(x$block_summary)
    )

    if (length(missing_summary) > 0L) {
      stop(
        label,
        "$block_summary is missing required columns: ",
        paste(missing_summary, collapse = ", ")
      )
    }

    required_family <- c(
      "block_row",
      family_col,
      "overlap_bp"
    )

    missing_family <- setdiff(
      required_family,
      names(x$block_family)
    )

    if (length(missing_family) > 0L) {
      stop(
        label,
        "$block_family is missing required columns: ",
        paste(missing_family, collapse = ", ")
      )
    }

    if (anyDuplicated(x$block_summary$block_row)) {
      stop(
        label,
        "$block_summary$block_row must contain unique values."
      )
    }

    if (anyNA(x$block_family[[family_col]])) {
      stop(
        label,
        " contains missing repeat-family identifiers."
      )
    }

    if (!is.numeric(x$block_summary$block_bp) ||
        !is.numeric(x$block_summary$repeat_bp)) {
      stop(
        label,
        "$block_summary block_bp and repeat_bp columns must be numeric."
      )
    }

    if (!is.numeric(x$block_family$overlap_bp)) {
      stop(
        label,
        "$block_family$overlap_bp must be numeric."
      )
    }

    if (anyNA(x$block_summary$block_bp) ||
        anyNA(x$block_summary$repeat_bp)) {
      stop(
        label,
        "$block_summary block_bp and repeat_bp may not contain missing values."
      )
    }

    if (anyNA(x$block_family$overlap_bp)) {
      stop(
        label,
        "$block_family$overlap_bp may not contain missing values."
      )
    }

    if (any(x$block_summary$block_bp <= 0)) {
      stop(
        label,
        "$block_summary$block_bp must contain positive values."
      )
    }

    if (any(x$block_summary$repeat_bp < 0)) {
      stop(
        label,
        "$block_summary$repeat_bp may not contain negative values."
      )
    }

    if (any(x$block_family$overlap_bp <= 0)) {
      stop(
        label,
        "$block_family$overlap_bp must contain positive values."
      )
    }

    family_blocks <- as.character(
      x$block_family$block_row
    )

    summary_blocks <- as.character(
      x$block_summary$block_row
    )

    if (any(!family_blocks %in% summary_blocks)) {
      stop(
        label,
        "$block_family contains block_row values not present in block_summary."
      )
    }

    assemblies <- unique(
      as.character(x$block_summary$assembly)
    )

    assemblies <- assemblies[
      !is.na(assemblies)
    ]

    if (length(assemblies) != 1L) {
      stop(
        label,
        " must contain exactly one assembly."
      )
    }

    assemblies[1]
  }

  assembly_1 <- validate_block_data(
    block_data_1,
    "block_data_1"
  )

  assembly_2 <- validate_block_data(
    block_data_2,
    "block_data_2"
  )

  summary_1 <- block_data_1$block_summary
  summary_2 <- block_data_2$block_summary

  family_1 <- block_data_1$block_family
  family_2 <- block_data_2$block_family

  ## ---- determine chromosome order --------------------------------------

  chromosomes_1 <- unique(
    as.character(summary_1$chromosome)
  )

  if (is.factor(summary_1$chromosome)) {

    chromosomes_1 <- levels(
      summary_1$chromosome
    )

    chromosomes_1 <- chromosomes_1[
      chromosomes_1 %in%
        as.character(summary_1$chromosome)
    ]
  }

  chromosomes_2 <- unique(
    as.character(summary_2$chromosome)
  )

  shared_chromosomes <- chromosomes_1[
    chromosomes_1 %in% chromosomes_2
  ]

  if (length(shared_chromosomes) == 0L) {
    stop(
      "block_data_1 and block_data_2 have no chromosome names in common."
    )
  }

  excluded_1 <- setdiff(
    chromosomes_1,
    shared_chromosomes
  )

  excluded_2 <- setdiff(
    chromosomes_2,
    shared_chromosomes
  )

  if (length(excluded_1) > 0L) {
    message(
      "Excluded from block_data_1 because no matching chromosome name ",
      "was present in block_data_2: ",
      paste(excluded_1, collapse = ", ")
    )
  }

  if (length(excluded_2) > 0L) {
    message(
      "Excluded from block_data_2 because no matching chromosome name ",
      "was present in block_data_1: ",
      paste(excluded_2, collapse = ", ")
    )
  }

  ## ---- map block-family records to chromosomes -------------------------

  block_chr_1 <- stats::setNames(
    as.character(summary_1$chromosome),
    as.character(summary_1$block_row)
  )

  block_chr_2 <- stats::setNames(
    as.character(summary_2$chromosome),
    as.character(summary_2$block_row)
  )

  family_chr_1 <- unname(
    block_chr_1[
      as.character(family_1$block_row)
    ]
  )

  family_chr_2 <- unname(
    block_chr_2[
      as.character(family_2$block_row)
    ]
  )

  family_name_1 <- as.character(
    family_1[[family_col]]
  )

  family_name_2 <- as.character(
    family_2[[family_col]]
  )

  ## ---- calculate chromosome-level sharing ------------------------------

  result <- lapply(
    shared_chromosomes,
    function(chr) {

      ## Summary quantities

      summary_idx_1 <- which(
        as.character(summary_1$chromosome) == chr
      )

      summary_idx_2 <- which(
        as.character(summary_2$chromosome) == chr
      )

      block_bp_1 <- sum(
        summary_1$block_bp[summary_idx_1]
      )

      block_bp_2 <- sum(
        summary_2$block_bp[summary_idx_2]
      )

      repeat_bp_1 <- sum(
        summary_1$repeat_bp[summary_idx_1]
      )

      repeat_bp_2 <- sum(
        summary_2$repeat_bp[summary_idx_2]
      )

      ## Repeat-family records on this chromosome

      family_idx_1 <- which(
        family_chr_1 == chr
      )

      family_idx_2 <- which(
        family_chr_2 == chr
      )

      families_1 <- unique(
        family_name_1[family_idx_1]
      )

      families_2 <- unique(
        family_name_2[family_idx_2]
      )

      richness_1 <- length(families_1)
      richness_2 <- length(families_2)

      shared_families <- intersect(
        families_1,
        families_2
      )

      union_families <- union(
        families_1,
        families_2
      )

      shared <- length(
        shared_families
      )

      union_n <- length(
        union_families
      )

      unique_1 <- length(
        setdiff(families_1, families_2)
      )

      unique_2 <- length(
        setdiff(families_2, families_1)
      )

      if (union_n > 0L) {
        jaccard <- shared / union_n
      } else {
        jaccard <- NA_real_
      }

      ## ---- Bray-Curtis composition --------------------------------------

      if (repeat_bp_1 > 0 &&
          repeat_bp_2 > 0 &&
          union_n > 0L) {

        family_bp_1 <- tapply(
          family_1$overlap_bp[family_idx_1],
          family_name_1[family_idx_1],
          sum
        )

        family_bp_2 <- tapply(
          family_2$overlap_bp[family_idx_2],
          family_name_2[family_idx_2],
          sum
        )

        abundance_1 <- stats::setNames(
          rep(0, union_n),
          union_families
        )

        abundance_2 <- stats::setNames(
          rep(0, union_n),
          union_families
        )

        abundance_1[names(family_bp_1)] <- family_bp_1
        abundance_2[names(family_bp_2)] <- family_bp_2

        proportion_1 <- abundance_1 /
          sum(abundance_1)

        proportion_2 <- abundance_2 /
          sum(abundance_2)

        bray_curtis_dissimilarity <-
          sum(
            abs(
              proportion_1 -
                proportion_2
            )
          ) / 2

        bray_curtis_similarity <-
          1 - bray_curtis_dissimilarity

      } else {

        bray_curtis_dissimilarity <- NA_real_
        bray_curtis_similarity <- NA_real_
      }

      data.frame(
        assembly_1 = assembly_1,
        assembly_2 = assembly_2,
        chromosome = chr,
        block_bp_1 = block_bp_1,
        block_bp_2 = block_bp_2,
        repeat_bp_1 = repeat_bp_1,
        repeat_bp_2 = repeat_bp_2,
        richness_1 = richness_1,
        richness_2 = richness_2,
        shared = shared,
        unique_1 = unique_1,
        unique_2 = unique_2,
        union = union_n,
        jaccard = jaccard,
        bray_curtis_dissimilarity =
          bray_curtis_dissimilarity,
        bray_curtis_similarity =
          bray_curtis_similarity,
        stringsAsFactors = FALSE
      )
    }
  )

  result <- do.call(
    rbind,
    result
  )

  rownames(result) <- NULL

  result$chromosome <- factor(
    result$chromosome,
    levels = shared_chromosomes
  )

  result
}
