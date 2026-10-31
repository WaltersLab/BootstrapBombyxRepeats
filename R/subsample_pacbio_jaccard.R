#' Repeated bp-matched subsampling of PacBio repeat-family similarity
#'
#' Estimates chromosome-specific repeat-family similarity between two taxa by
#' repeatedly subsampling approximately equal amounts of PacBio sequence from
#' each taxon.
#'
#' For each chromosome and replicate, PacBio reads are independently sampled
#' without replacement from each taxon. Reads are sampled until cumulative
#' sequence length first reaches or exceeds `target_bp`.
#'
#' Repeat families detected on any sampled read are then treated as present for
#' that taxon/chromosome replicate. Similarity between the two resulting family
#' sets is quantified using the Jaccard index:
#'
#' \deqn{
#' J = \frac{|F_1 \cap F_2|}{|F_1 \cup F_2|}.
#' }
#'
#' This procedure is repeated subsampling (or rarefaction), rather than a
#' conventional bootstrap, because reads are sampled without replacement and
#' sequencing effort is deliberately standardized between taxa.
#'
#' Reads without detected repeats remain part of the sampling universe because
#' sampling is performed from the complete inventory produced by
#' [build_pacbio_data()]. Such reads contribute sampled sequence length but no
#' repeat families.
#'
#' Repeat-family incidence is binary for purposes of Jaccard similarity.
#' Multiple detections of the same repeat family among sampled reads do not
#' increase its weight.
#'
#' Input validity is checked once before repeated sampling. The internal
#' `.sample_pacbio_bp_core()` sampling engine is then used within replicate
#' loops to avoid repeating invariant validation thousands of times.
#'
#' Internally, repeat-family names are converted to integer identifiers and
#' indexed directly by `read_row`. This avoids repeated character matching and
#' set construction during subsampling and does not alter the statistical
#' procedure.
#'
#' @param pacbio A `"pacbio_data"` object returned by
#'   [build_pacbio_data()].
#'
#' @param target_bp Target amount of sequence to sample from each taxon for
#'   each chromosome. May be either a single positive numeric value used for
#'   every chromosome, or a named numeric vector giving a separate target for
#'   each chromosome.
#'
#' @param taxa Optional character vector of exactly two taxon names. If
#'   `NULL`, `pacbio` must contain exactly two taxa.
#'
#' @param n_rep Positive integer giving the number of repeated subsampling
#'   replicates. Default is 1000.
#'
#' @param seed Optional integer random seed controlling the complete analysis.
#'
#' @return A data frame with one row per chromosome and replicate containing:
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
#'   \item{`replicate`}{
#'   Subsampling replicate number.
#'   }
#'
#'   \item{`target_bp`}{
#'   Requested sequence depth.
#'   }
#'
#'   \item{`sampled_bp_1`, `sampled_bp_2`}{
#'   Actual sampled sequence lengths.
#'   }
#'
#'   \item{`n_reads_1`, `n_reads_2`}{
#'   Numbers of reads required to reach the target in each taxon.
#'   }
#'
#'   \item{`richness_1`, `richness_2`}{
#'   Numbers of distinct repeat families detected in each sampled taxon.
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
subsample_pacbio_jaccard <- function(
    pacbio,
    target_bp,
    taxa = NULL,
    n_rep = 1000L,
    seed = NULL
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

  ## ---- validate permanent inventory invariants -------------------------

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

  ## ---- validate incidence ----------------------------------------------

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

  ## ---- number of replicates -------------------------------------------

  if (!is.numeric(n_rep) ||
      length(n_rep) != 1L ||
      is.na(n_rep) ||
      !is.finite(n_rep) ||
      n_rep <= 0 ||
      n_rep != floor(n_rep)) {
    stop(
      "n_rep must be a single positive integer."
    )
  }

  n_rep <- as.integer(n_rep)

  ## ---- seed ------------------------------------------------------------

  if (!is.null(seed)) {

    if (!is.numeric(seed) ||
        length(seed) != 1L ||
        is.na(seed) ||
        !is.finite(seed)) {
      stop(
        "seed must be NULL or a single finite numeric value."
      )
    }

    set.seed(seed)
  }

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

  ## ---- target bp -------------------------------------------------------

  if (!is.numeric(target_bp) ||
      length(target_bp) < 1L ||
      anyNA(target_bp) ||
      any(!is.finite(target_bp)) ||
      any(target_bp <= 0)) {
    stop(
      "target_bp must contain positive finite numeric values."
    )
  }

  if (length(target_bp) == 1L) {

    target_by_chr <- rep(
      target_bp,
      length(shared_chromosomes)
    )

    names(target_by_chr) <- shared_chromosomes

  } else {

    if (is.null(names(target_bp)) ||
        any(names(target_bp) == "") ||
        anyDuplicated(names(target_bp))) {
      stop(
        "When target_bp has multiple values it must be a uniquely named vector."
      )
    }

    missing_targets <- setdiff(
      shared_chromosomes,
      names(target_bp)
    )

    unknown_targets <- setdiff(
      names(target_bp),
      shared_chromosomes
    )

    if (length(missing_targets) > 0L) {
      stop(
        "target_bp is missing values for shared chromosomes: ",
        paste(missing_targets, collapse = ", ")
      )
    }

    if (length(unknown_targets) > 0L) {
      stop(
        "target_bp contains chromosome names not shared between selected taxa: ",
        paste(unknown_targets, collapse = ", ")
      )
    }

    target_by_chr <- target_bp[
      shared_chromosomes
    ]
  }

  ## ---- integer family representation ----------------------------------

  family_levels <- unique(
    as.character(incidence$repeat_family)
  )

  n_families <- length(
    family_levels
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

  ## ---- chromosome analyses --------------------------------------------

  chromosome_results <- vector(
    "list",
    length(shared_chromosomes)
  )

  for (c in seq_along(shared_chromosomes)) {

    chr <- shared_chromosomes[c]
    target <- target_by_chr[[chr]]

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

    ## ---- validate chromosome/taxon subsets once ------------------------

    if (nrow(chr_inventory_1) == 0L) {
      stop(
        "No reads available for ",
        taxon_1,
        " on chromosome ",
        chr,
        "."
      )
    }

    if (nrow(chr_inventory_2) == 0L) {
      stop(
        "No reads available for ",
        taxon_2,
        " on chromosome ",
        chr,
        "."
      )
    }

    if (length(unique(chr_inventory_1$taxon)) != 1L ||
        as.character(chr_inventory_1$taxon[1]) != taxon_1) {
      stop(
        "Internal taxon subset validation failed for ",
        taxon_1,
        " on chromosome ",
        chr,
        "."
      )
    }

    if (length(unique(chr_inventory_2$taxon)) != 1L ||
        as.character(chr_inventory_2$taxon[1]) != taxon_2) {
      stop(
        "Internal taxon subset validation failed for ",
        taxon_2,
        " on chromosome ",
        chr,
        "."
      )
    }

    if (length(unique(chr_inventory_1$chromosome)) != 1L ||
        as.character(chr_inventory_1$chromosome[1]) != chr) {
      stop(
        "Internal chromosome subset validation failed for ",
        taxon_1,
        " on chromosome ",
        chr,
        "."
      )
    }

    if (length(unique(chr_inventory_2$chromosome)) != 1L ||
        as.character(chr_inventory_2$chromosome[1]) != chr) {
      stop(
        "Internal chromosome subset validation failed for ",
        taxon_2,
        " on chromosome ",
        chr,
        "."
      )
    }

    if (anyDuplicated(chr_inventory_1$read_row) ||
        anyDuplicated(chr_inventory_2$read_row)) {
      stop(
        "Duplicate read_row values detected in chromosome subset ",
        chr,
        "."
      )
    }

    available_bp_1 <- sum(
      chr_inventory_1$read_length
    )

    available_bp_2 <- sum(
      chr_inventory_2$read_length
    )

    if (target > available_bp_1) {
      stop(
        "target_bp for ",
        chr,
        " exceeds available sequence for ",
        taxon_1,
        ". Target = ",
        target,
        "; available = ",
        available_bp_1,
        "."
      )
    }

    if (target > available_bp_2) {
      stop(
        "target_bp for ",
        chr,
        " exceeds available sequence for ",
        taxon_2,
        ". Target = ",
        target,
        "; available = ",
        available_bp_2,
        "."
      )
    }

    ## ---- family-presence marker vectors --------------------------------

    seen_1 <- integer(
      n_families
    )

    seen_2 <- integer(
      n_families
    )

    ## ---- preallocate output --------------------------------------------

    result_chr <- data.frame(
      taxon_1 = rep(taxon_1, n_rep),
      taxon_2 = rep(taxon_2, n_rep),
      chromosome = rep(chr, n_rep),
      replicate = seq_len(n_rep),
      target_bp = rep(target, n_rep),
      sampled_bp_1 = numeric(n_rep),
      sampled_bp_2 = numeric(n_rep),
      n_reads_1 = integer(n_rep),
      n_reads_2 = integer(n_rep),
      richness_1 = integer(n_rep),
      richness_2 = integer(n_rep),
      shared = integer(n_rep),
      unique_1 = integer(n_rep),
      unique_2 = integer(n_rep),
      union = integer(n_rep),
      jaccard = numeric(n_rep),
      stringsAsFactors = FALSE
    )

    ## ---- repeated sampling ---------------------------------------------

    for (b in seq_len(n_rep)) {

      sample_1 <- .sample_pacbio_bp_core(
        inventory = chr_inventory_1,
        target_bp = target
      )

      sample_2 <- .sample_pacbio_bp_core(
        inventory = chr_inventory_2,
        target_bp = target
      )

      ## Retrieve integer repeat-family IDs for sampled reads.

      families_1 <- unlist(
        family_by_read[
          sample_1$read_rows
        ],
        use.names = FALSE
      )

      families_2 <- unlist(
        family_by_read[
          sample_2$read_rows
        ],
        use.names = FALSE
      )

      ## Mark detected families for this replicate.

      if (length(families_1) > 0L) {
        seen_1[
          families_1
        ] <- b
      }

      if (length(families_2) > 0L) {
        seen_2[
          families_2
        ] <- b
      }

      present_1 <- seen_1 == b
      present_2 <- seen_2 == b

      richness_1 <- sum(
        present_1
      )

      richness_2 <- sum(
        present_2
      )

      shared_n <- sum(
        present_1 &
          present_2
      )

      union_n <- sum(
        present_1 |
          present_2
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

      ## ---- record replicate --------------------------------------------

      result_chr$sampled_bp_1[b] <-
        sample_1$sampled_bp

      result_chr$sampled_bp_2[b] <-
        sample_2$sampled_bp

      result_chr$n_reads_1[b] <-
        sample_1$n_reads

      result_chr$n_reads_2[b] <-
        sample_2$n_reads

      result_chr$richness_1[b] <-
        richness_1

      result_chr$richness_2[b] <-
        richness_2

      result_chr$shared[b] <-
        shared_n

      result_chr$unique_1[b] <-
        unique_1_n

      result_chr$unique_2[b] <-
        unique_2_n

      result_chr$union[b] <-
        union_n

      result_chr$jaccard[b] <-
        jaccard
    }

    chromosome_results[[c]] <- result_chr
  }

  ## ---- combine chromosome results -------------------------------------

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
