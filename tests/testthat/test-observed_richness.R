make_observed_richness_test_data <- function() {

  block_summary <- data.frame(
    block_row = c(11L, 12L, 21L, 22L),
    assembly = rep("test_assembly", 4),
    chromosome = factor(
      c("Chr1", "Chr1", "Chr2", "Chr2"),
      levels = c("Chr1", "Chr2")
    ),
    block_bp = c(
      100L, 100L,   # Chr1 total = 200
      100L, 200L    # Chr2 total = 300
    ),
    repeat_bp = c(
      20L, 60L,     # Chr1 total repeat_bp = 80
      10L, 100L     # Chr2 total repeat_bp = 110
    )
  )

  ## Family incidences:
  ##
  ## Chr1:
  ##   block 11: A, B
  ##   block 12: B
  ##
  ## Chr2:
  ##   block 21: A, C
  ##   block 22: C
  ##
  ## Therefore:
  ##   Chr1 richness = 2; block_bp = 200; repeat_bp = 80
  ##   Chr2 richness = 2; block_bp = 300; repeat_bp = 110
  ##   Combined richness = 3; block_bp = 500; repeat_bp = 190

  block_family <- data.frame(
    block_row = c(
      11L, 11L, 12L,
      21L, 21L, 22L
    ),
    repeat_family = c(
      "A", "B", "B",
      "A", "C", "C"
    ),
    stringsAsFactors = FALSE
  )

  list(
    block_summary = block_summary,
    block_family = block_family
  )
}


test_that("observed_richness returns chromosome-level richness by default", {

  x <- make_observed_richness_test_data()

  out <- observed_richness(x)

  expect_equal(
    names(out),
    c(
      "assembly",
      "level",
      "group",
      "block_bp",
      "repeat_bp",
      "richness"
    )
  )

  expect_true(
    all(out$level == "chromosome")
  )

  expect_equal(
    levels(out$group),
    c("Chr1", "Chr2")
  )

  expect_equal(nrow(out), 2L)

  expect_equal(
    out$block_bp[out$group == "Chr1"],
    200
  )

  expect_equal(
    out$block_bp[out$group == "Chr2"],
    300
  )

  expect_equal(
    out$repeat_bp[out$group == "Chr1"],
    80
  )

  expect_equal(
    out$repeat_bp[out$group == "Chr2"],
    110
  )

  expect_equal(
    out$richness[out$group == "Chr1"],
    2L
  )

  expect_equal(
    out$richness[out$group == "Chr2"],
    2L
  )
})


test_that("observed_richness counts shared families once within chromosome groups", {

  x <- make_observed_richness_test_data()

  groups <- c(
    Chr1 = "A",
    Chr2 = "A"
  )

  out <- observed_richness(
    x,
    chromosome_groups = groups
  )

  expect_equal(nrow(out), 1L)

  expect_true(
    all(out$level == "chromosome_group")
  )

  expect_equal(
    levels(out$group),
    "A"
  )

  ## Total genomic length
  expect_equal(
    out$block_bp,
    500
  )

  ## Total repetitive bases
  expect_equal(
    out$repeat_bp,
    190
  )

  ## Families across both chromosomes are A, B, C.
  ## A occurs on both chromosomes but counts only once.
  expect_equal(
    out$richness,
    3L
  )
})


test_that("duplicate family records do not inflate observed richness", {

  x <- make_observed_richness_test_data()

  ## Duplicate family A twice in block 11
  x$block_family <- rbind(
    x$block_family,
    data.frame(
      block_row = c(11L, 11L),
      repeat_family = c("A", "A")
    )
  )

  out <- observed_richness(x)

  expect_equal(
    out$richness[out$group == "Chr1"],
    2L
  )
})



test_that("observed_richness supports multiple chromosome groups", {

  x <- make_observed_richness_test_data()

  groups <- c(
    Chr1 = "Z",
    Chr2 = "A"
  )

  out <- observed_richness(
    x,
    chromosome_groups = groups
  )

  expect_equal(
    levels(out$group),
    c("Z", "A")
  )

  expect_equal(
    out$richness[out$group == "Z"],
    2L
  )

  expect_equal(
    out$richness[out$group == "A"],
    2L
  )
})


test_that("observed_richness rejects incomplete chromosome mappings", {

  x <- make_observed_richness_test_data()

  groups <- c(
    Chr1 = "Z"
  )

  expect_error(
    observed_richness(
      x,
      chromosome_groups = groups
    ),
    "missing chromosomes"
  )
})


test_that("observed_richness rejects unnamed chromosome groups", {

  x <- make_observed_richness_test_data()

  groups <- c("Z", "A")

  expect_error(
    observed_richness(
      x,
      chromosome_groups = groups
    ),
    "named character vector"
  )
})


test_that("observed_richness rejects duplicate chromosome names in group map", {

  x <- make_observed_richness_test_data()

  groups <- c(
    Chr1 = "Z",
    Chr1 = "A",
    Chr2 = "A"
  )

  expect_error(
    observed_richness(
      x,
      chromosome_groups = groups
    ),
    "must be unique"
  )
})


test_that("observed_richness requires exactly one assembly", {

  x <- make_observed_richness_test_data()

  x$block_summary$assembly[1] <- "other_assembly"

  expect_error(
    observed_richness(x),
    "exactly one assembly"
  )
})


test_that("observed_richness rejects block_family rows not found in block_summary", {

  x <- make_observed_richness_test_data()

  x$block_family$block_row[1] <- 999L

  expect_error(
    observed_richness(x),
    "not present in block_summary"
  )
})



test_that("observed_richness rejects missing family identifiers", {

  x <- make_observed_richness_test_data()

  x$block_family$repeat_family[1] <- NA_character_

  expect_error(
    observed_richness(x),
    "may not contain missing"
  )
})

test_that("observed_richness requires block_bp in block_summary", {

  x <- make_observed_richness_test_data()

  x$block_summary$block_bp <- NULL

  expect_error(
    observed_richness(x),
    "missing required columns"
  )
})

test_that("observed_richness rejects nonnumeric block_bp", {

  x <- make_observed_richness_test_data()

  x$block_summary$block_bp <- as.character(
    x$block_summary$block_bp
  )

  expect_error(
    observed_richness(x),
    "must be numeric"
  )
})

test_that("observed_richness rejects missing or nonpositive block_bp", {

  x <- make_observed_richness_test_data()

  x$block_summary$block_bp[1] <- NA_real_

  expect_error(
    observed_richness(x),
    "may not contain missing"
  )

  x <- make_observed_richness_test_data()

  x$block_summary$block_bp[1] <- 0

  expect_error(
    observed_richness(x),
    "must contain positive values"
  )
})



test_that("observed_richness requires repeat_bp in block_summary", {

  x <- make_observed_richness_test_data()

  x$block_summary$repeat_bp <- NULL

  expect_error(
    observed_richness(x),
    "missing required columns"
  )
})

test_that("observed_richness rejects nonnumeric repeat_bp", {

  x <- make_observed_richness_test_data()

  x$block_summary$repeat_bp <- as.character(
    x$block_summary$repeat_bp
  )

  expect_error(
    observed_richness(x),
    "must be numeric"
  )
})


test_that("observed_richness rejects missing or negative repeat_bp", {

  x <- make_observed_richness_test_data()

  x$block_summary$repeat_bp[1] <- NA_real_

  expect_error(
    observed_richness(x),
    "may not contain missing"
  )

  x <- make_observed_richness_test_data()

  x$block_summary$repeat_bp[1] <- -1

  expect_error(
    observed_richness(x),
    "may not contain negative"
  )
})



