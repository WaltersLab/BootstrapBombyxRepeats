#' Calculate observed PacBio repeat-family Jaccard similarity
#'
#' Calculates chromosome-specific repeat-family similarity between two taxa
#' using all available PacBio reads in each shared chromosome.
#'
#' Repeat families are treated as present or absent within each
#' taxon-by-chromosome group. Multiple detections of the same repeat family do
#' not increase its weight.
#'
#' Similarity is quantified using the Jaccard index:
#'
#' \deqn{
#' J = \frac{|F_1 \cap F_2|}{|F_1 \cup F_2|}.
#' }
#'
#' Unlike [subsample_pacbio_jaccard()], this function performs no matched-depth
#' subsampling. It uses all available reads for each taxon and chromosome.
#' Consequently, the two taxa may contribute different total sequence depths.
#'
#' @param pacbio A `"pacbio_data"` object returned by
#'   [build_pacbio_data()].
#'
#' @param taxa Optional character vector of exactly two taxon names. If
#'   `NULL`, `pacbio` must contain exactly two taxa.
#'
#' @return A data frame with one row per shared chromosome containing:
#'
#' \describe{
#'   \item{`taxon_1`, `taxon_2`}{
#'   Taxa being compared.
#'   }
#'
#'   \item{`chromosome`}{
#'   Chromosome identifier.
#'   }
#'
#'   \item{`total_bp_1`, `total_bp_2`}{
#'   Total available PacBio sequence length for each taxon.
#'   }
#'
#'   \item{`n_reads_1`, `n_reads_2`}{
#'   Total numbers of available reads for each taxon.
#'   }
#'
#'   \item{`richness_1`, `richness_2`}{
#'   Numbers of distinct repeat families detected in each taxon.
#'   }
#'
#'   \item{`shared`}{
#'   Number of repeat families detected in both taxa.
#'   }
#'
#'   \item{`unique_1`, `unique_2`}{
#'   Numbers of repeat families detected only in taxon 1 or taxon 2.
#'   }
#'
#'   \item{`union`}{
#'   Number of repeat families detected in either taxon.
#'   }
#'
#'   \item{`jaccard`}{
#'   Jaccard similarity, `shared / union`.
#'   }
#' }
#'
#' @export
observed_pacbio_jaccard <- function(
    pacbio,
    taxa = NULL
) {

  ## ---- validate PacBio object ------------------------------------------

  if (!inherits(pacbio, "pacbio_data")) {
    stop(
      "pacbio must be a pacbio_data object returned by build_pacbio_data()."
    )
  }

  if (is.null(pacbio$inventory) ||
      is.null(pacbio$incidence)) {
    stop(
      "pacbio must contain inventory and incidence components."
    )
  }

  inventory <- pacbio$inventory
  incidence <- pacbio$incidence

  if (!is.data.frame(inventory)) {
    stop("pacbio$inventory must be a data frame.")
  }

  if (!is.data.frame(incidence)) {
    stop("pacbio$incidence must be a data frame.")
  }

  required_inventory <- c(
    "read_row",
    "chromosome",
    "taxon",
    "read_length"
  )

  required_incidence <- c(
    "read_row",
    "repeat_family"
  )

  missing_inventory <- setdiff(
    required_inventory,
    names(inventory)
  )

  missing_incidence <- setdiff(
    required_incidence,
    names(incidence)
  )

  if (length(missing_inventory) > 0L) {
    stop(
      "pacbio$inventory is missing required columns: ",
      paste(missing_inventory, collapse = ", ")
    )
  }

  if (length(missing_incidence) > 0L) {
    stop(
      "pacbio$incidence is missing required columns: ",
      paste(missing_incidence, collapse = ", ")
    )
  }

  if (nrow(inventory) == 0L) {
    stop("pacbio$inventory contains no reads.")
  }

  if (anyDuplicated(inventory$read_row)) {
    stop(
      "pacbio$inventory$read_row must contain unique values."
    )
  }

  if (!is.numeric(inventory$read_length)) {
    stop(
      "pacbio$inventory$read_length must be numeric."
    )
  }

  if (anyNA(inventory$read_length) ||
      any(!is.finite(inventory$read_length))) {
    stop(
      "pacbio$inventory$read_length must contain finite, non-missing values."
    )
  }

  if (any(inventory$read_length <= 0)) {
    stop(
      "pacbio$inventory$read_length must contain positive values."
    )
  }

  if (anyNA(inventory$taxon) ||
      any(as.character(inventory$taxon) == "")) {
    stop(
      "pacbio$inventory contains missing or empty taxon identifiers."
    )
  }

  if (anyNA(inventory$chromosome) ||
      any(as.character(inventory$chromosome) == "")) {
    stop(
      "pacbio$inventory contains missing or empty chromosome identifiers."
    )
  }

  if (anyNA(incidence$read_row)) {
    stop(
      "pacbio$incidence$read_row may not contain missing values."
    )
  }

  if (any(!incidence$read_row %in% inventory$read_row)) {
    stop(
      "pacbio$incidence contains read_row values not present in inventory."
    )
  }

  if (anyNA(incidence$repeat_family) ||
      any(as.character(incidence$repeat_family) == "")) {
    stop(
      "pacbio$incidence contains missing or empty repeat-family identifiers."
    )
  }

  ## ---- taxa ------------------------------------------------------------

  available_taxa <- unique(
    as.character(inventory$taxon)
  )

  if (is.null(taxa)) {

    if (length(available_taxa) != 2L) {
      stop(
        "pacbio contains ",
        length(available_taxa),
        " taxa. Specify exactly two taxa using the taxa argument."
      )
    }

    taxa <- available_taxa

  } else {

    if (!is.character(taxa) ||
        length(taxa) != 2L ||
        anyNA(taxa) ||
        any(taxa == "") ||
        length(unique(taxa)) != 2L) {
      stop(
        "taxa must contain exactly two distinct taxon names."
      )
    }

    missing_taxa <- setdiff(
      taxa,
      available_taxa
    )

    if (length(missing_taxa) > 0L) {
      stop(
        "Requested taxa are not present in pacbio: ",
        paste(missing_taxa, collapse = ", ")
      )
    }
  }

  taxon_1 <- taxa[1]
  taxon_2 <- taxa[2]

  ## ---- select taxa -----------------------------------------------------

  inventory_1 <- inventory[
    as.character(inventory$taxon) == taxon_1,
    ,
    drop = FALSE
  ]

  inventory_2 <- inventory[
    as.character(inventory$taxon) == taxon_2,
    ,
    drop = FALSE
  ]

  ## ---- shared chromosomes ---------------------------------------------

  chromosomes_1 <- unique(
    as.character(inventory_1$chromosome)
  )

  chromosomes_2 <- unique(
    as.character(inventory_2$chromosome)
  )

  shared_chromosomes <- chromosomes_1[
    chromosomes_1 %in% chromosomes_2
  ]

  if (length(shared_chromosomes) == 0L) {
    stop(
      "The selected taxa have no chromosome names in common."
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
      "Excluded from ",
      taxon_1,
      " because no matching chromosome was present in ",
      taxon_2,
      ": ",
      paste(excluded_1, collapse = ", ")
    )
  }

  if (length(excluded_2) > 0L) {
    message(
      "Excluded from ",
      taxon_2,
      " because no matching chromosome was present in ",
      taxon_1,
      ": ",
      paste(excluded_2, collapse = ", ")
    )
  }

  ## ---- integer family representation ----------------------------------

  family_levels <- unique(
    as.character(incidence$repeat_family)
  )

  family_id <- match(
    as.character(incidence$repeat_family),
    family_levels
  )

  max_read_row <- max(
    inventory$read_row
  )

  family_by_read <- vector(
    "list",
    max_read_row
  )

  split_families <- split(
    family_id,
    incidence$read_row
  )

  split_rows <- as.integer(
    names(split_families)
  )

  family_by_read[
    split_rows
  ] <- split_families

  ## ---- chromosome calculations ----------------------------------------

  chromosome_results <- vector(
    "list",
    length(shared_chromosomes)
  )

  for (c in seq_along(shared_chromosomes)) {

    chr <- shared_chromosomes[c]

    chr_inventory_1 <- inventory_1[
      as.character(inventory_1$chromosome) == chr,
      ,
      drop = FALSE
    ]

    chr_inventory_2 <- inventory_2[
      as.character(inventory_2$chromosome) == chr,
      ,
      drop = FALSE
    ]

    read_rows_1 <- chr_inventory_1$read_row
    read_rows_2 <- chr_inventory_2$read_row

    families_1 <- unlist(
      family_by_read[
        read_rows_1
      ],
      use.names = FALSE
    )

    families_2 <- unlist(
      family_by_read[
        read_rows_2
      ],
      use.names = FALSE
    )

    families_1 <- unique(
      families_1
    )

    families_2 <- unique(
      families_2
    )

    richness_1 <- length(
      families_1
    )

    richness_2 <- length(
      families_2
    )

    shared_n <- length(
      intersect(
        families_1,
        families_2
      )
    )

    union_n <- length(
      union(
        families_1,
        families_2
      )
    )

    unique_1_n <- richness_1 -
      shared_n

    unique_2_n <- richness_2 -
      shared_n

    if (union_n > 0L) {

      jaccard <- shared_n /
        union_n

    } else {

      jaccard <- NA_real_
    }

    chromosome_results[[c]] <- data.frame(
      taxon_1 = taxon_1,
      taxon_2 = taxon_2,
      chromosome = chr,
      total_bp_1 = sum(
        chr_inventory_1$read_length
      ),
      total_bp_2 = sum(
        chr_inventory_2$read_length
      ),
      n_reads_1 = nrow(
        chr_inventory_1
      ),
      n_reads_2 = nrow(
        chr_inventory_2
      ),
      richness_1 = richness_1,
      richness_2 = richness_2,
      shared = shared_n,
      unique_1 = unique_1_n,
      unique_2 = unique_2_n,
      union = union_n,
      jaccard = jaccard,
      stringsAsFactors = FALSE
    )
  }

  ## ---- combine ---------------------------------------------------------

  result <- do.call(
    rbind,
    chromosome_results
  )

  rownames(result) <- NULL

  result$chromosome <- factor(
    result$chromosome,
    levels = shared_chromosomes
  )

  result
}
