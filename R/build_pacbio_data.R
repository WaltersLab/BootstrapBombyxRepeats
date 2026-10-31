#' Build a PacBio read/repeat incidence dataset
#'
#' Constructs and validates the PacBio sequencing data object used for
#' chromosome-specific repeat-family subsampling analyses.
#'
#' The input consists of two tables:
#'
#' \describe{
#'   \item{`inventory`}{
#'   One row per chromosome-assigned PacBio read. The inventory defines the
#'   complete sampling universe and therefore should include reads for which
#'   no repeat was detected.
#'   }
#'
#'   \item{`incidence`}{
#'   One row per detected read-by-repeat-family combination. Reads may occur
#'   multiple times because an individual read can contain multiple repeat
#'   families.
#'   }
#' }
#'
#' Reads are uniquely identified by the combination of taxon and read
#' identifier. Thus, the same read identifier may occur in different taxa,
#' but it may not occur more than once within a taxon in `inventory`.
#'
#' Chromosome and taxon columns are required in both input tables. Although
#' these values are redundant in `incidence`, retaining them provides an
#' opportunity to verify that repeat annotations are associated with the same
#' taxon and chromosome as the corresponding inventory record.
#'
#' Duplicate occurrences of the same taxon, read, and repeat family in
#' `incidence` are collapsed to a single incidence record. This reflects the
#' intended downstream use of repeat annotations as binary family incidence:
#' a repeat family is either detected or not detected on a given read.
#'
#' Internally, reads are assigned an integer `read_row` identifier. The
#' returned incidence table uses this identifier rather than repeatedly storing
#' chromosome and taxon metadata, providing a compact representation for later
#' resampling.
#'
#' @param inventory A data frame containing one row per PacBio read.
#'
#' @param incidence A data frame containing repeat-family detections on PacBio
#'   reads.
#'
#' @param read_col Character string giving the read identifier column present
#'   in both input tables. Default is `"readID"`.
#'
#' @param chromosome_col Character string giving the chromosome assignment
#'   column present in both input tables. Default is `"chromosome"`.
#'
#' @param taxon_col Character string giving the taxon column present in both
#'   input tables. Default is `"taxon"`.
#'
#' @param length_col Character string giving the read-length column in
#'   `inventory`. Lengths must be finite positive numeric values and are
#'   interpreted as base pairs. Default is `"read_length"`.
#'
#' @param family_col Character string giving the repeat-family column in
#'   `incidence`. Default is `"family"`.
#'
#' @return A list of class `"pacbio_data"` containing:
#'
#' \describe{
#'   \item{`inventory`}{
#'   Standardized read inventory with columns `read_row`, `read_id`,
#'   `chromosome`, `taxon`, and `read_length`.
#'   }
#'
#'   \item{`incidence`}{
#'   Nonredundant repeat-family incidence table with columns `read_row` and
#'   `repeat_family`.
#'   }
#'
#'   \item{`group_summary`}{
#'   Summary by taxon and chromosome containing the number of reads, total
#'   sequenced base pairs, number and fraction of repeat-positive reads, and
#'   number of distinct repeat families detected.
#'   }
#' }
#'
#' @importFrom rlang .data
#'
#' @export
build_pacbio_data <- function(
    inventory,
    incidence,
    read_col = "readID",
    chromosome_col = "chromosome",
    taxon_col = "taxon",
    length_col = "read_length",
    family_col = "family"
) {

  ## ---- basic input validation ------------------------------------------

  if (!is.data.frame(inventory)) {
    stop("inventory must be a data frame.")
  }

  if (!is.data.frame(incidence)) {
    stop("incidence must be a data frame.")
  }

  inventory_required <- c(
    read_col,
    chromosome_col,
    taxon_col,
    length_col
  )

  incidence_required <- c(
    read_col,
    chromosome_col,
    taxon_col,
    family_col
  )

  missing_inventory <- setdiff(
    inventory_required,
    names(inventory)
  )

  missing_incidence <- setdiff(
    incidence_required,
    names(incidence)
  )

  if (length(missing_inventory) > 0L) {
    stop(
      "inventory is missing required columns: ",
      paste(missing_inventory, collapse = ", ")
    )
  }

  if (length(missing_incidence) > 0L) {
    stop(
      "incidence is missing required columns: ",
      paste(missing_incidence, collapse = ", ")
    )
  }

  ## ---- extract and standardize inventory -------------------------------

  inventory_std <- data.frame(
    read_id = as.character(
      inventory[[read_col]]
    ),
    chromosome = as.character(
      inventory[[chromosome_col]]
    ),
    taxon = as.character(
      inventory[[taxon_col]]
    ),
    read_length = inventory[[length_col]],
    stringsAsFactors = FALSE
  )

  if (anyNA(inventory_std$read_id) ||
      any(inventory_std$read_id == "")) {
    stop(
      "inventory contains missing or empty read identifiers."
    )
  }

  if (anyNA(inventory_std$chromosome) ||
      any(inventory_std$chromosome == "")) {
    stop(
      "inventory contains missing or empty chromosome assignments."
    )
  }

  if (anyNA(inventory_std$taxon) ||
      any(inventory_std$taxon == "")) {
    stop(
      "inventory contains missing or empty taxon identifiers."
    )
  }

  if (!is.numeric(inventory_std$read_length)) {
    stop(
      "inventory read lengths must be numeric."
    )
  }

  if (anyNA(inventory_std$read_length) ||
      any(!is.finite(inventory_std$read_length))) {
    stop(
      "inventory read lengths must be finite and non-missing."
    )
  }

  if (any(inventory_std$read_length <= 0)) {
    stop(
      "inventory read lengths must be positive."
    )
  }

  ## Reads are unique within taxon, but the same read ID may occur
  ## in different taxa.

  duplicate_reads <- duplicated(
    inventory_std[c("taxon", "read_id")]
  )

  if (any(duplicate_reads)) {
    stop(
      "inventory contains duplicate reads within taxon. ",
      "The combination of taxon and read identifier must be unique."
    )
  }

  inventory_std$read_row <- seq_len(
    nrow(inventory_std)
  )

  inventory_std <- inventory_std[
    ,
    c(
      "read_row",
      "read_id",
      "chromosome",
      "taxon",
      "read_length"
    )
  ]

  ## ---- standardize incidence table -------------------------------------

  incidence_std <- data.frame(
    incidence_row = seq_len(
      nrow(incidence)
    ),
    read_id = as.character(
      incidence[[read_col]]
    ),
    chromosome_incidence = as.character(
      incidence[[chromosome_col]]
    ),
    taxon = as.character(
      incidence[[taxon_col]]
    ),
    repeat_family = as.character(
      incidence[[family_col]]
    ),
    stringsAsFactors = FALSE
  )

  if (anyNA(incidence_std$read_id) ||
      any(incidence_std$read_id == "")) {
    stop(
      "incidence contains missing or empty read identifiers."
    )
  }

  if (anyNA(incidence_std$chromosome_incidence) ||
      any(incidence_std$chromosome_incidence == "")) {
    stop(
      "incidence contains missing or empty chromosome assignments."
    )
  }

  if (anyNA(incidence_std$taxon) ||
      any(incidence_std$taxon == "")) {
    stop(
      "incidence contains missing or empty taxon identifiers."
    )
  }

  if (anyNA(incidence_std$repeat_family) ||
      any(incidence_std$repeat_family == "")) {
    stop(
      "incidence contains missing or empty repeat-family identifiers."
    )
  }

  ## ---- associate incidence records with inventory ----------------------

  inventory_lookup <- inventory_std[
    ,
    c(
      "read_row",
      "read_id",
      "taxon",
      "chromosome"
    )
  ]

  names(inventory_lookup)[
    names(inventory_lookup) == "chromosome"
  ] <- "chromosome_inventory"

  incidence_joined <- merge(
    incidence_std,
    inventory_lookup,
    by = c("taxon", "read_id"),
    all.x = TRUE,
    sort = FALSE
  )

  ## Restore original incidence-table ordering after merge.

  incidence_joined <- incidence_joined[
    order(incidence_joined$incidence_row),
    ,
    drop = FALSE
  ]

  if (anyNA(incidence_joined$read_row)) {

    missing_reads <- unique(
      incidence_joined$read_id[
        is.na(incidence_joined$read_row)
      ]
    )

    stop(
      "incidence contains reads not present in inventory. ",
      "Examples: ",
      paste(
        utils::head(missing_reads, 5L),
        collapse = ", "
      )
    )
  }

  chromosome_mismatch <-
    incidence_joined$chromosome_incidence !=
    incidence_joined$chromosome_inventory

  if (any(chromosome_mismatch)) {

    mismatch_reads <- unique(
      incidence_joined$read_id[
        chromosome_mismatch
      ]
    )

    stop(
      "Chromosome assignments disagree between inventory and incidence. ",
      "Examples: ",
      paste(
        utils::head(mismatch_reads, 5L),
        collapse = ", "
      )
    )
  }

  ## ---- collapse duplicate read-family incidences -----------------------

  incidence_final <- incidence_joined[
    ,
    c(
      "read_row",
      "repeat_family"
    )
  ]

  incidence_final <- unique(
    incidence_final
  )

  rownames(incidence_final) <- NULL

  ## ---- group summaries --------------------------------------------------

  inventory_summary <- inventory_std |>
    dplyr::group_by(
      .data$taxon,
      .data$chromosome
    ) |>
    dplyr::summarise(
      n_reads = dplyr::n(),
      total_bp = sum(.data$read_length),
      .groups = "drop"
    )

  repeat_positive <- incidence_final |>
    dplyr::distinct(.data$read_row) |>
    dplyr::left_join(
      inventory_std[
        ,
        c(
          "read_row",
          "taxon",
          "chromosome"
        )
      ],
      by = "read_row"
    ) |>
    dplyr::group_by(
      .data$taxon,
      .data$chromosome
    ) |>
    dplyr::summarise(
      n_repeat_positive_reads = dplyr::n(),
      .groups = "drop"
    )

  family_summary <- incidence_final |>
    dplyr::left_join(
      inventory_std[
        ,
        c(
          "read_row",
          "taxon",
          "chromosome"
        )
      ],
      by = "read_row"
    ) |>
    dplyr::group_by(
      .data$taxon,
      .data$chromosome
    ) |>
    dplyr::summarise(
      n_families = dplyr::n_distinct(
        .data$repeat_family
      ),
      .groups = "drop"
    )

  group_summary <- inventory_summary |>
    dplyr::left_join(
      repeat_positive,
      by = c(
        "taxon",
        "chromosome"
      )
    ) |>
    dplyr::left_join(
      family_summary,
      by = c(
        "taxon",
        "chromosome"
      )
    )

  group_summary$n_repeat_positive_reads[
    is.na(group_summary$n_repeat_positive_reads)
  ] <- 0L

  group_summary$n_families[
    is.na(group_summary$n_families)
  ] <- 0L

  group_summary$fraction_repeat_positive_reads <-
    group_summary$n_repeat_positive_reads /
    group_summary$n_reads

  group_summary <- group_summary[
    ,
    c(
      "taxon",
      "chromosome",
      "n_reads",
      "total_bp",
      "n_repeat_positive_reads",
      "fraction_repeat_positive_reads",
      "n_families"
    )
  ]

  ## ---- return -----------------------------------------------------------

  result <- list(
    inventory = inventory_std,
    incidence = incidence_final,
    group_summary = group_summary
  )

  class(result) <- "pacbio_data"

  result
}

