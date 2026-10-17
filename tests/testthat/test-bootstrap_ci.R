make_ci_test_data <- function() {

  data.frame(
    assembly = rep("test_assembly", 8),
    level = rep("chromosome", 8),
    group = factor(
      rep(c("Chr1", "Chr2"), each = 4),
      levels = c("Chr1", "Chr2")
    ),
    replicate = rep(1:4, 2),
    estimate = c(
      1, 2, 3, 4,      # Chr1
      10, 20, 30, 40   # Chr2
    )
  )
}


test_that("bootstrap_ci calculates correct summary statistics and percentile intervals", {

  x <- make_ci_test_data()

  out <- bootstrap_ci(
    x,
    value = "estimate",
    conf = 0.50
  )

  chr1 <- out[
    out$group == "Chr1",
    ,
    drop = FALSE
  ]

  ## For x = 1,2,3,4:
  ## mean = 2.5
  ## median = 2.5
  ## 50% percentile interval uses q25 and q75
  expected_ci <- stats::quantile(
    c(1, 2, 3, 4),
    probs = c(0.25, 0.75),
    names = FALSE,
    type = 7
  )

  expect_equal(chr1$n_boot, 4L)
  expect_equal(chr1$bootstrap_mean, 2.5)
  expect_equal(chr1$bootstrap_median, 2.5)
  expect_equal(
    chr1$bootstrap_sd,
    stats::sd(c(1, 2, 3, 4))
  )
  expect_equal(chr1$ci_lower, expected_ci[1])
  expect_equal(chr1$ci_upper, expected_ci[2])
})


test_that("bootstrap_ci summarizes analysis groups independently", {

  x <- make_ci_test_data()

  out <- bootstrap_ci(
    x,
    value = "estimate",
    conf = 0.50
  )

  expect_equal(nrow(out), 2L)

  chr1 <- out[
    out$group == "Chr1",
    ,
    drop = FALSE
  ]

  chr2 <- out[
    out$group == "Chr2",
    ,
    drop = FALSE
  ]

  expect_equal(chr1$bootstrap_mean, 2.5)
  expect_equal(chr2$bootstrap_mean, 25)

  expect_equal(chr1$n_boot, 4L)
  expect_equal(chr2$n_boot, 4L)
})


test_that("bootstrap_ci attaches observed values from a data frame correctly", {

  x <- make_ci_test_data()

  observed <- data.frame(
    assembly = c("test_assembly", "test_assembly"),
    level = c("chromosome", "chromosome"),
    group = c("Chr1", "Chr2"),
    estimate = c(2.25, 27.5),
    stringsAsFactors = FALSE
  )

  out <- bootstrap_ci(
    x,
    value = "estimate",
    observed = observed
  )

  expect_equal(
    out$observed[
      out$group == "Chr1"
    ],
    2.25
  )

  expect_equal(
    out$observed[
      out$group == "Chr2"
    ],
    27.5
  )
})



test_that("bootstrap_ci accepts an observed data frame for a single group", {

  x <- make_ci_test_data()

  x <- x[
    x$group == "Chr1",
    ,
    drop = FALSE
  ]

  observed <- data.frame(
    assembly = "test_assembly",
    level = "chromosome",
    group = "Chr1",
    estimate = 2.25,
    stringsAsFactors = FALSE
  )

  out <- bootstrap_ci(
    x,
    value = "estimate",
    observed = observed
  )

  expect_equal(
    out$observed,
    2.25
  )
})


test_that("bootstrap_ci works without observed values", {

  x <- make_ci_test_data()

  out <- bootstrap_ci(
    x,
    value = "estimate"
  )

  expect_false(
    "observed" %in% names(out)
  )
})



test_that("bootstrap_ci records the summarized statistic", {

  x <- make_ci_test_data()

  out <- bootstrap_ci(
    x,
    value = "estimate"
  )

  expect_true(
    all(out$statistic == "estimate")
  )
})


test_that("bootstrap_ci preserves analysis-group order", {

  x <- make_ci_test_data()

  x$group <- factor(
    x$group,
    levels = c("Chr2", "Chr1")
  )

  ## Reorder rows so first appearance follows factor ordering
  x <- x[
    order(x$group, x$replicate),
    ,
    drop = FALSE
  ]

  out <- bootstrap_ci(
    x,
    value = "estimate"
  )

  expect_identical(
    levels(out$group),
    c("Chr2", "Chr1")
  )
})


test_that("bootstrap_ci rejects invalid confidence levels", {

  x <- make_ci_test_data()

  expect_error(
    bootstrap_ci(x, value = "estimate", conf = 0),
    "between 0 and 1"
  )

  expect_error(
    bootstrap_ci(x, value = "estimate", conf = 1),
    "between 0 and 1"
  )

  expect_error(
    bootstrap_ci(x, value = "estimate", conf = -0.1),
    "between 0 and 1"
  )

  expect_error(
    bootstrap_ci(x, value = "estimate", conf = 1.1),
    "between 0 and 1"
  )
})

test_that("bootstrap_ci rejects missing or nonnumeric value columns", {

  x <- make_ci_test_data()

  expect_error(
    bootstrap_ci(
      x,
      value = "not_a_column"
    ),
    "name of a column"
  )

  x$bad <- letters[1:nrow(x)]

  expect_error(
    bootstrap_ci(
      x,
      value = "bad"
    ),
    "must be numeric"
  )
})


test_that("bootstrap_ci rejects missing bootstrap estimates", {

  x <- make_ci_test_data()

  x$estimate[1] <- NA_real_

  expect_error(
    bootstrap_ci(
      x,
      value = "estimate"
    ),
    "may not contain missing"
  )
})


test_that("bootstrap_ci requires observed to be a data frame", {

  x <- make_ci_test_data()

  expect_error(
    bootstrap_ci(
      x,
      value = "estimate",
      observed = c(2.25, 27.5)
    ),
    "NULL or a data frame"
  )
})

test_that("bootstrap_ci rejects observed data missing analysis groups", {

  x <- make_ci_test_data()

  observed <- data.frame(
    assembly = "test_assembly",
    level = "chromosome",
    group = "Chr1",
    estimate = 2.25,
    stringsAsFactors = FALSE
  )

  expect_error(
    bootstrap_ci(
      x,
      value = "estimate",
      observed = observed
    ),
    "missing matching values"
  )
})


test_that("bootstrap_ci rejects duplicate observed analysis groups", {

  x <- make_ci_test_data()

  observed <- data.frame(
    assembly = c(
      "test_assembly",
      "test_assembly",
      "test_assembly"
    ),
    level = c(
      "chromosome",
      "chromosome",
      "chromosome"
    ),
    group = c(
      "Chr1",
      "Chr1",
      "Chr2"
    ),
    estimate = c(
      2.25,
      2.50,
      27.5
    ),
    stringsAsFactors = FALSE
  )

  expect_error(
    bootstrap_ci(
      x,
      value = "estimate",
      observed = observed
    ),
    "only one row for each combination"
  )
})



test_that("bootstrap_ci keeps assemblies separate", {

  x <- make_ci_test_data()

  y <- x
  y$assembly <- "other_assembly"
  y$estimate <- y$estimate * 10

  z <- rbind(x, y)

  out <- bootstrap_ci(
    z,
    value = "estimate"
  )

  expect_equal(nrow(out), 4L)

  expect_true(
    all(
      c("test_assembly", "other_assembly") %in%
        out$assembly
    )
  )
})




test_that("bootstrap_ci can use a different observed statistic column", {

  x <- make_ci_test_data()

  observed <- data.frame(
    assembly = c("test_assembly", "test_assembly"),
    level = c("chromosome", "chromosome"),
    group = c("Chr1", "Chr2"),
    richness = c(2.25, 27.5),
    stringsAsFactors = FALSE
  )

  out <- bootstrap_ci(
    x,
    value = "estimate",
    observed = observed,
    observed_value = "richness"
  )

  expect_equal(
    out$observed[
      out$group == "Chr1"
    ],
    2.25
  )

  expect_equal(
    out$observed[
      out$group == "Chr2"
    ],
    27.5
  )
})


test_that("bootstrap_ci matches observed values by assembly level and group", {

  x <- make_ci_test_data()

  y <- x
  y$assembly <- "other_assembly"
  y$estimate <- y$estimate * 10

  z <- rbind(x, y)

  observed <- data.frame(
    assembly = c(
      "test_assembly",
      "test_assembly",
      "other_assembly",
      "other_assembly"
    ),
    level = rep("chromosome", 4),
    group = c(
      "Chr1",
      "Chr2",
      "Chr1",
      "Chr2"
    ),
    estimate = c(
      2.25,
      27.5,
      22.5,
      275
    ),
    stringsAsFactors = FALSE
  )

  out <- bootstrap_ci(
    z,
    value = "estimate",
    observed = observed
  )

  expect_equal(
    out$observed[
      out$assembly == "test_assembly" &
        out$group == "Chr1"
    ],
    2.25
  )

  expect_equal(
    out$observed[
      out$assembly == "other_assembly" &
        out$group == "Chr1"
    ],
    22.5
  )
})


test_that("bootstrap_ci rejects invalid observed statistic columns", {

  x <- make_ci_test_data()

  observed <- data.frame(
    assembly = c("test_assembly", "test_assembly"),
    level = c("chromosome", "chromosome"),
    group = c("Chr1", "Chr2"),
    estimate = c(2.25, 27.5),
    stringsAsFactors = FALSE
  )

  expect_error(
    bootstrap_ci(
      x,
      value = "estimate",
      observed = observed,
      observed_value = "not_a_column"
    ),
    "name of a column in observed"
  )

  observed$bad <- c("a", "b")

  expect_error(
    bootstrap_ci(
      x,
      value = "estimate",
      observed = observed,
      observed_value = "bad"
    ),
    "must be numeric"
  )
})


