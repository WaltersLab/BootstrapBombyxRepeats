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
#' The observed point estimate may optionally be supplied using `observed`.
#' The observed value is not inferred from the bootstrap distribution and is
#' not replaced by the bootstrap mean or median.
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
#' @param observed Optional numeric vector containing observed point estimates.
#'   If more than one analysis group is present, the vector must be named using
#'   the values in `bootstrap_data$group`. A single unnamed value is permitted
#'   when only one group is present. If `NULL`, no observed-value column is
#'   included in the result.
#'
#' @return A data frame with one row per analysis group containing:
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
#'   Observed point estimate, when supplied using `observed`.
#'   }
#'   }
#'
#' @export
bootstrap_ci <- function(bootstrap_data,
                         value,
                         conf = 0.95,
                         observed = NULL) {

  ## ---- validation -------------------------------------------------------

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

  ## ---- identify groups --------------------------------------------------

  group_order <- unique(
    as.character(bootstrap_data$group)
  )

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
        probs = c(alpha / 2, 1 - alpha / 2),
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

    if (!is.numeric(observed)) {
      stop("observed must be NULL or a numeric vector.")
    }

    result_groups <- as.character(result$group)

    if (length(result_groups) == 1L &&
        length(observed) == 1L &&
        is.null(names(observed))) {

      result$observed <- observed

    } else {

      if (is.null(names(observed))) {
        stop(
          "observed must be a named numeric vector when more than ",
          "one analysis group is present."
        )
      }

      if (anyDuplicated(names(observed))) {
        stop("Names of observed values must be unique.")
      }

      missing_observed <- setdiff(
        result_groups,
        names(observed)
      )

      if (length(missing_observed) > 0L) {
        stop(
          "observed is missing values for groups: ",
          paste(missing_observed, collapse = ", ")
        )
      }

      result$observed <- unname(
        observed[result_groups]
      )
    }
  }

  ## ---- restore analysis-group ordering ---------------------------------

  result$group <- factor(
    result$group,
    levels = group_order
  )

  result <- result[
    order(result$group),
    ,
    drop = FALSE
  ]

  rownames(result) <- NULL

  result
}
