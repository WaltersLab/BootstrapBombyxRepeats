#' Summarize bootstrap distributions and calculate confidence intervals
#'
#' Calculates percentile confidence intervals and descriptive statistics from
#' replicate-level bootstrap estimates returned by functions such as
#' [bootstrap_fraction()] and [bootstrap_richness()].
#'
#' Bootstrap estimates are summarized independently for each combination of
#' `assembly`, `level`, and `group`. The statistic to summarize is specified by
#' `value`.
#'
#' Confidence intervals are calculated using the percentile method. For a
#' confidence level \eqn{1-\alpha}, the lower and upper limits are the
#' \eqn{\alpha/2} and \eqn{1-\alpha/2} quantiles of the bootstrap replicate
#' distribution.
#'
#' Observed point estimates may optionally be supplied as a data frame using
#' `observed`. Observed values are matched to bootstrap summaries by
#' `assembly`, `level`, and `group`. The column containing the observed
#' statistic is specified by `observed_value`.
#'
#' The observed point estimate is not inferred from the bootstrap distribution
#' and is not replaced by the bootstrap mean or median.
#'
#' @param bootstrap_data A data frame containing replicate-level bootstrap
#'   estimates. It must contain the columns `assembly`, `level`, `group`, and
#'   `replicate`, together with the numeric column specified by `value`.
#'
#' @param value Character string giving the name of the numeric bootstrap
#'   estimate column to summarize, such as `"repeat_fraction"` or
#'   `"richness_corrected"`.
#'
#' @param conf Numeric scalar between 0 and 1 giving the confidence level.
#'   Default is `0.95`.
#'
#' @param observed Optional data frame containing observed point estimates.
#'   It must contain the columns `assembly`, `level`, and `group`, together
#'   with the numeric column specified by `observed_value`. Objects returned
#'   by [observed_fraction()] and [observed_richness()] can be supplied
#'   directly. If `NULL`, no observed-value column is included in the result.
#'
#' @param observed_value Character string giving the name of the numeric column
#'   in `observed` containing the observed point estimate. By default this is
#'   the same column name supplied to `value`.
#'
#' @return A data frame with one row per combination of assembly, analysis
#'   level, and analysis group containing:
#'
#'   \describe{
#'   \item{`assembly`}{
#'   Assembly identifier.
#'   }
#'
#'   \item{`level`}{
#'   Analysis level inherited from `bootstrap_data`.
#'   }
#'
#'   \item{`group`}{
#'   Chromosome or chromosome-group identifier.
#'   }
#'
#'   \item{`statistic`}{
#'   Name of the bootstrap statistic summarized.
#'   }
#'
#'   \item{`n_boot`}{
#'   Number of bootstrap replicates contributing to the summary.
#'   }
#'
#'   \item{`bootstrap_mean`}{
#'   Mean of the bootstrap replicate estimates.
#'   }
#'
#'   \item{`bootstrap_median`}{
#'   Median of the bootstrap replicate estimates.
#'   }
#'
#'   \item{`bootstrap_sd`}{
#'   Standard deviation of the bootstrap replicate estimates.
#'   }
#'
#'   \item{`ci_lower`}{
#'   Lower percentile confidence limit.
#'   }
#'
#'   \item{`ci_upper`}{
#'   Upper percentile confidence limit.
#'   }
#'
#'   \item{`observed`}{
#'   Observed point estimate when `observed` is supplied.
#'   }
#'   }
#'
#' @export
bootstrap_ci <- function(bootstrap_data,
                         value,
                         conf = 0.95,
                         observed = NULL,
                         observed_value = value) {

  ## ---- validation: bootstrap data ---------------------------------------

  if (!is.data.frame(bootstrap_data)) {
    stop("bootstrap_data must be a data frame.")
  }

  required_cols <- c(
    "assembly",
    "level",
    "group",
    "replicate"
  )

  missing_cols <- setdiff(
    required_cols,
    names(bootstrap_data)
  )

  if (length(missing_cols) > 0L) {
    stop(
      "bootstrap_data is missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  if (length(value) != 1L ||
      !is.character(value) ||
      !(value %in% names(bootstrap_data))) {
    stop(
      "value must be the name of a column in bootstrap_data."
    )
  }

  if (!is.numeric(bootstrap_data[[value]])) {
    stop("The column specified by value must be numeric.")
  }

  if (anyNA(bootstrap_data[[value]])) {
    stop("Bootstrap estimates may not contain missing values.")
  }

  if (length(conf) != 1L ||
      !is.numeric(conf) ||
      !is.finite(conf) ||
      conf <= 0 ||
      conf >= 1) {
    stop("conf must be a single numeric value between 0 and 1.")
  }

  ## ---- preserve analysis-group ordering ---------------------------------

  group_order <- unique(
    as.character(bootstrap_data$group)
  )

  ## ---- identify bootstrap groups ----------------------------------------

  key <- interaction(
    as.character(bootstrap_data$assembly),
    as.character(bootstrap_data$level),
    as.character(bootstrap_data$group),
    drop = TRUE,
    lex.order = TRUE
  )

  split_rows <- split(
    seq_len(nrow(bootstrap_data)),
    key
  )

  alpha <- 1 - conf

  ## ---- summarize bootstrap distributions -------------------------------

  result <- lapply(
    split_rows,
    function(idx) {

      x <- bootstrap_data[[value]][idx]

      ci <- stats::quantile(
        x,
        probs = c(
          alpha / 2,
          1 - alpha / 2
        ),
        names = FALSE,
        type = 7
      )

      data.frame(
        assembly = as.character(
          bootstrap_data$assembly[idx[1]]
        ),
        level = as.character(
          bootstrap_data$level[idx[1]]
        ),
        group = as.character(
          bootstrap_data$group[idx[1]]
        ),
        statistic = value,
        n_boot = length(x),
        bootstrap_mean = mean(x),
        bootstrap_median = stats::median(x),
        bootstrap_sd = stats::sd(x),
        ci_lower = ci[1],
        ci_upper = ci[2],
        stringsAsFactors = FALSE
      )
    }
  )

  result <- do.call(
    rbind,
    result
  )

  rownames(result) <- NULL

  ## ---- attach observed values ------------------------------------------

  if (!is.null(observed)) {

    if (!is.data.frame(observed)) {
      stop("observed must be NULL or a data frame.")
    }

    observed_required <- c(
      "assembly",
      "level",
      "group"
    )

    missing_observed_cols <- setdiff(
      observed_required,
      names(observed)
    )

    if (length(missing_observed_cols) > 0L) {
      stop(
        "observed is missing required columns: ",
        paste(missing_observed_cols, collapse = ", ")
      )
    }

    if (length(observed_value) != 1L ||
        !is.character(observed_value) ||
        !(observed_value %in% names(observed))) {
      stop(
        "observed_value must be the name of a column in observed."
      )
    }

    if (!is.numeric(observed[[observed_value]])) {
      stop(
        "The column specified by observed_value must be numeric."
      )
    }

    if (anyNA(observed[[observed_value]])) {
      stop("Observed estimates may not contain missing values.")
    }

    ## Construct matching keys from assembly + level + group

    result_key <- interaction(
      as.character(result$assembly),
      as.character(result$level),
      as.character(result$group),
      drop = TRUE,
      lex.order = TRUE
    )

    observed_key <- interaction(
      as.character(observed$assembly),
      as.character(observed$level),
      as.character(observed$group),
      drop = TRUE,
      lex.order = TRUE
    )

    ## Each observed analysis group must be unique

    if (anyDuplicated(as.character(observed_key))) {
      stop(
        "observed must contain only one row for each combination of ",
        "assembly, level, and group."
      )
    }

    observed_match <- match(
      as.character(result_key),
      as.character(observed_key)
    )

    if (anyNA(observed_match)) {

      missing_groups <- paste(
        result$assembly[is.na(observed_match)],
        result$level[is.na(observed_match)],
        result$group[is.na(observed_match)],
        sep = "/"
      )

      stop(
        "observed is missing matching values for: ",
        paste(missing_groups, collapse = ", ")
      )
    }

    result$observed <-
      observed[[observed_value]][observed_match]
  }

  ## ---- restore analysis-group ordering ---------------------------------

  result$group <- factor(
    result$group,
    levels = group_order
  )

  result <- result[
    order(
      result$assembly,
      result$level,
      result$group
    ),
    ,
    drop = FALSE
  ]

  rownames(result) <- NULL

  result
}
