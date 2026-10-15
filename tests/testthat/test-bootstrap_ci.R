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


test_that("bootstrap_ci attaches named observed values correctly", {

  x <- make_ci_test_data()

  observed <- c(
    Chr1 = 2.25,
    Chr2 = 27.5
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



test_that("bootstrap_ci accepts one unnamed observed value for one group", {

  x <- make_ci_test_data()

  x <- x[
    x$group == "Chr1",
    ,
    drop = FALSE
  ]

  out <- bootstrap_ci(
    x,
    value = "estimate",
    observed = 2.25
  )

  expect_equal(out$observed, 2.25)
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


test_that("bootstrap_ci requires named observed values for multiple groups", {

  x <- make_ci_test_data()

  expect_error(
    bootstrap_ci(
      x,
      value = "estimate",
      observed = c(2.25, 27.5)
    ),
    "named numeric vector"
  )
})

test_that("bootstrap_ci rejects incomplete observed values", {

  x <- make_ci_test_data()

  observed <- c(
    Chr1 = 2.25
  )

  expect_error(
    bootstrap_ci(
      x,
      value = "estimate",
      observed = observed
    ),
    "missing values for groups"
  )
})

test_that("bootstrap_ci rejects duplicate observed names", {

  x <- make_ci_test_data()

  observed <- c(
    Chr1 = 2.25,
    Chr1 = 2.50,
    Chr2 = 27.5
  )

  expect_error(
    bootstrap_ci(
      x,
      value = "estimate",
      observed = observed
    ),
    "must be unique"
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
