make_observed_shared_test_data <- function() {

  block_summary_1 <- data.frame(
    block_row = c(11L, 12L, 21L),
    assembly = "asm1",
    chromosome = factor(
      c("Chr1", "Chr1", "Chr2"),
      levels = c("Chr1", "Chr2")
    ),
    block_bp = c(100L, 100L, 100L),
    repeat_bp = c(40L, 60L, 50L)
  )

  block_family_1 <- data.frame(
    block_row = c(11L, 11L, 12L, 21L),
    repeat_family = c("A", "B", "B", "D"),
    overlap_bp = c(20L, 20L, 60L, 50L),
    stringsAsFactors = FALSE
  )

  block_summary_2 <- data.frame(
    block_row = c(31L, 32L, 41L),
    assembly = "asm2",
    chromosome = factor(
      c("Chr1", "Chr1", "Chr3"),
      levels = c("Chr1", "Chr3")
    ),
    block_bp = c(100L, 100L, 100L),
    repeat_bp = c(50L, 50L, 30L)
  )

  block_family_2 <- data.frame(
    block_row = c(31L, 31L, 32L, 41L),
    repeat_family = c("A", "C", "C", "E"),
    overlap_bp = c(50L, 10L, 40L, 30L),
    stringsAsFactors = FALSE
  )

  list(
    data1 = list(
      block_summary = block_summary_1,
      block_family = block_family_1
    ),
    data2 = list(
      block_summary = block_summary_2,
      block_family = block_family_2
    )
  )
}


test_that("observed_shared calculates expected sharing statistics", {

  x <- make_observed_shared_test_data()

  out <- suppressMessages(
    observed_shared(
      x$data1,
      x$data2
    )
  )

  expect_equal(nrow(out), 1L)

  expect_equal(
    as.character(out$chromosome),
    "Chr1"
  )

  expect_equal(out$assembly_1, "asm1")
  expect_equal(out$assembly_2, "asm2")

  expect_equal(out$block_bp_1, 200)
  expect_equal(out$block_bp_2, 200)

  expect_equal(out$repeat_bp_1, 100)
  expect_equal(out$repeat_bp_2, 100)

  expect_equal(out$richness_1, 2L)
  expect_equal(out$richness_2, 2L)

  expect_equal(out$shared, 1L)
  expect_equal(out$unique_1, 1L)
  expect_equal(out$unique_2, 1L)
  expect_equal(out$union, 3L)

  expect_equal(
    out$jaccard,
    1 / 3
  )

  expect_equal(
    out$bray_curtis_dissimilarity,
    0.8
  )

  expect_equal(
    out$bray_curtis_similarity,
    0.2
  )
})


test_that("observed_shared compares only shared chromosome names", {

  x <- make_observed_shared_test_data()

  expect_message(
    expect_message(
      out <- observed_shared(
        x$data1,
        x$data2
      ),
      "Excluded from block_data_1"
    ),
    "Excluded from block_data_2"
  )

  expect_equal(
    as.character(out$chromosome),
    "Chr1"
  )
})


test_that("observed_shared aggregates repeat-family base pairs across blocks", {

  x <- make_observed_shared_test_data()

  out <- suppressMessages(
    observed_shared(
      x$data1,
      x$data2
    )
  )

  ## B appears in two asm1 blocks but is one family with 80 bp total.
  expect_equal(out$richness_1, 2L)

  expect_equal(
    out$bray_curtis_similarity,
    0.2
  )
})



test_that("observed_shared returns zero similarity when no families are shared", {

  x <- make_observed_shared_test_data()

  x$data2$block_family$repeat_family[
    x$data2$block_family$repeat_family == "A"
  ] <- "X"

  out <- suppressMessages(
    observed_shared(
      x$data1,
      x$data2
    )
  )

  expect_equal(out$shared, 0L)
  expect_equal(out$jaccard, 0)
  expect_equal(out$bray_curtis_similarity, 0)
  expect_equal(out$bray_curtis_dissimilarity, 1)
})



test_that("observed_shared rejects datasets with no shared chromosome names", {

  x <- make_observed_shared_test_data()

  x$data2$block_summary$chromosome <-
    factor(c("Chr3", "Chr3", "Chr4"))

  expect_error(
    observed_shared(
      x$data1,
      x$data2
    ),
    "no chromosome names in common"
  )
})


test_that("observed_shared rejects missing family columns", {

  x <- make_observed_shared_test_data()

  x$data1$block_family$repeat_family <- NULL

  expect_error(
    observed_shared(
      x$data1,
      x$data2
    ),
    "missing required columns"
  )
})


test_that("observed_shared rejects nonnumeric overlap_bp", {

  x <- make_observed_shared_test_data()

  x$data1$block_family$overlap_bp <-
    as.character(
      x$data1$block_family$overlap_bp
    )

  expect_error(
    observed_shared(
      x$data1,
      x$data2
    ),
    "overlap_bp must be numeric"
  )
})


test_that("observed_shared rejects block_family rows absent from block_summary", {

  x <- make_observed_shared_test_data()

  x$data1$block_family$block_row[1] <- 999L

  expect_error(
    observed_shared(
      x$data1,
      x$data2
    ),
    "not present in block_summary"
  )
})


test_that("observed_shared returns NA Bray-Curtis values when a chromosome has no repeats", {

  x <- make_observed_shared_test_data()

  chr1_blocks <- x$data2$block_summary$chromosome == "Chr1"

  x$data2$block_summary$repeat_bp[chr1_blocks] <- 0

  x$data2$block_family <- x$data2$block_family[
    !(x$data2$block_family$block_row %in% c(31L, 32L)),
    ,
    drop = FALSE
  ]

  out <- suppressMessages(
    observed_shared(
      x$data1,
      x$data2
    )
  )

  expect_true(
    is.na(out$bray_curtis_dissimilarity)
  )

  expect_true(
    is.na(out$bray_curtis_similarity)
  )
})


