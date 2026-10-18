make_bootstrap_shared_test_data <- function() {

  block_summary_1 <- data.frame(
    block_row = c(11L, 12L),
    assembly = "asm1",
    chromosome = factor(
      c("Chr1", "Chr1"),
      levels = "Chr1"
    )
  )

  block_family_1 <- data.frame(
    block_row = c(11L, 12L),
    repeat_family = c("A", "B"),
    overlap_bp = c(10L, 30L),
    stringsAsFactors = FALSE
  )

  block_summary_2 <- data.frame(
    block_row = c(21L, 22L),
    assembly = "asm2",
    chromosome = factor(
      c("Chr1", "Chr1"),
      levels = "Chr1"
    )
  )

  block_family_2 <- data.frame(
    block_row = c(21L, 22L),
    repeat_family = c("A", "C"),
    overlap_bp = c(20L, 20L),
    stringsAsFactors = FALSE
  )

  data1 <- list(
    block_summary = block_summary_1,
    block_family = block_family_1
  )

  data2 <- list(
    block_summary = block_summary_2,
    block_family = block_family_2
  )

  boot1 <- list(
    n_boot = 2L,
    draws = list(
      Chr1 = matrix(
        c(
          11L, 12L,
          11L, 11L
        ),
        nrow = 2,
        byrow = TRUE
      )
    )
  )

  boot2 <- list(
    n_boot = 2L,
    draws = list(
      Chr1 = matrix(
        c(
          21L, 22L,
          21L, 21L
        ),
        nrow = 2,
        byrow = TRUE
      )
    )
  )

  list(
    data1 = data1,
    data2 = data2,
    boot1 = boot1,
    boot2 = boot2
  )
}


test_that("bootstrap_shared calculates corrected Jaccard as expected", {

  x <- make_bootstrap_shared_test_data()

  out <- bootstrap_shared(
    x$data1,
    x$data2,
    x$boot1,
    x$boot2
  )

  r1 <- out[out$replicate == 1, ]

  expect_equal(r1$richness_detected_1, 2L)
  expect_equal(r1$richness_detected_2, 2L)

  expect_equal(r1$shared_detected, 1L)
  expect_equal(r1$union_detected, 3L)

  expect_equal(
    r1$jaccard_detected,
    1 / 3
  )

  expected_shared <-
    1 / (0.75 * 0.75)

  expected_union <-
    1 / 0.9375 +
    1 / 0.75 +
    1 / 0.75

  expect_equal(
    r1$shared_corrected,
    expected_shared
  )

  expect_equal(
    r1$union_corrected,
    expected_union
  )

  expect_equal(
    r1$jaccard_corrected,
    expected_shared / expected_union
  )
})



test_that("bootstrap_shared uses block multiplicity for Bray-Curtis", {

  x <- make_bootstrap_shared_test_data()

  out <- bootstrap_shared(
    x$data1,
    x$data2,
    x$boot1,
    x$boot2
  )

  r2 <- out[out$replicate == 2, ]

  ## replicate 2 samples block 11 twice and block 21 twice
  ## so both pseudochromosomes contain only family A

  expect_equal(
    r2$bray_curtis_similarity,
    1
  )

  expect_equal(
    r2$bray_curtis_dissimilarity,
    0
  )
})


test_that("bootstrap_shared distinguishes detected shared and union families", {

  x <- make_bootstrap_shared_test_data()

  out <- bootstrap_shared(
    x$data1,
    x$data2,
    x$boot1,
    x$boot2
  )

  r2 <- out[out$replicate == 2, ]

  expect_equal(r2$richness_detected_1, 1L)
  expect_equal(r2$richness_detected_2, 1L)

  expect_equal(r2$shared_detected, 1L)
  expect_equal(r2$union_detected, 1L)
  expect_equal(r2$jaccard_detected, 1)
})


test_that("bootstrap_shared returns one row per chromosome and replicate", {

  x <- make_bootstrap_shared_test_data()

  out <- bootstrap_shared(
    x$data1,
    x$data2,
    x$boot1,
    x$boot2
  )

  expect_equal(nrow(out), 2L)

  expect_equal(
    as.character(out$chromosome),
    c("Chr1", "Chr1")
  )

  expect_equal(
    out$replicate,
    c(1L, 2L)
  )
})


test_that("bootstrap_shared requires matching n_boot", {

  x <- make_bootstrap_shared_test_data()

  x$boot2$n_boot <- 3L

  expect_error(
    bootstrap_shared(
      x$data1,
      x$data2,
      x$boot1,
      x$boot2
    ),
    "same n_boot"
  )
})



test_that("bootstrap_shared rejects invalid block draws", {

  x <- make_bootstrap_shared_test_data()

  x$boot1$draws$Chr1[1, 1] <- 999L

  expect_error(
    bootstrap_shared(
      x$data1,
      x$data2,
      x$boot1,
      x$boot2
    ),
    "invalid block_row"
  )
})


test_that("bootstrap_shared rejects missing shared chromosome draws", {

  x <- make_bootstrap_shared_test_data()

  x$boot2$draws$Chr1 <- NULL

  expect_error(
    bootstrap_shared(
      x$data1,
      x$data2,
      x$boot1,
      x$boot2
    ),
    "missing shared chromosomes"
  )
})


test_that("bootstrap_shared rejects nonnumeric overlap_bp", {

  x <- make_bootstrap_shared_test_data()

  x$data1$block_family$overlap_bp <-
    as.character(x$data1$block_family$overlap_bp)

  expect_error(
    bootstrap_shared(
      x$data1,
      x$data2,
      x$boot1,
      x$boot2
    ),
    "overlap_bp must be numeric"
  )
})
