make_observed_richness_test_data <- function() {

  block_summary <- data.frame(
    block_row = c(11L, 12L, 21L, 22L),
    assembly = rep("test_assembly", 4),
    chromosome = factor(
      c("Chr1", "Chr1", "Chr2", "Chr2"),
      levels = c("Chr1", "Chr2")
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
  ##   Chr1 richness = 2 (A, B)
  ##   Chr2 richness = 2 (A, C)
  ##   Combined richness = 3 (A, B, C)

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



