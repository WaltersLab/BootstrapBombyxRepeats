make_richness_test_data <- function() {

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
  ## Thus:
  ##   A occurs on both chromosomes
  ##   B only on Chr1
  ##   C only on Chr2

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


make_richness_test_bootstrap <- function() {

  draws <- list(

    Chr1 = matrix(
      c(
        11L, 12L,  # replicate 1
        11L, 11L   # replicate 2
      ),
      nrow = 2,
      byrow = TRUE
    ),

    Chr2 = matrix(
      c(
        21L, 22L,  # replicate 1
        22L, 22L   # replicate 2
      ),
      nrow = 2,
      byrow = TRUE
    )
  )

  x <- list(
    assembly = "test_assembly",
    n_boot = 2L,
    seed = 123L,
    chromosome_info = data.frame(
      chromosome = c("Chr1", "Chr2"),
      n_blocks = c(2L, 2L),
      chromosome_bp = c(200L, 200L)
    ),
    draws = draws
  )

  class(x) <- "block_bootstrap"

  x
}



test_that("bootstrap_richness returns chromosome-level estimates by default", {

  block_data <- make_richness_test_data()
  boot <- make_richness_test_bootstrap()

  out <- bootstrap_richness(
    block_data,
    boot
  )

  expect_equal(
    names(out),
    c(
      "assembly",
      "level",
      "group",
      "replicate",
      "richness_detected",
      "richness_corrected"
    )
  )

  expect_true(all(out$level == "chromosome"))

  expect_equal(
    levels(out$group),
    c("Chr1", "Chr2")
  )

  expect_equal(nrow(out), 4L)
})



test_that("bootstrap_richness applies chromosome-level inclusion correction", {

  block_data <- make_richness_test_data()
  boot <- make_richness_test_bootstrap()

  out <- bootstrap_richness(
    block_data,
    boot
  )

  chr1_rep1 <- out[
    out$group == "Chr1" &
      out$replicate == 1,
    ,
    drop = FALSE
  ]

  ## Replicate 1 samples blocks 11 and 12.
  ## Detected families: A, B
  ##
  ## A: k = 1, N = 2
  ## pi = 1 - (1 - 1/2)^2 = 0.75
  ## weight = 4/3
  ##
  ## B: k = 2, N = 2
  ## pi = 1
  ## weight = 1
  ##
  ## Corrected richness = 4/3 + 1 = 7/3

  expect_equal(chr1_rep1$richness_detected, 2L)

  expect_equal(
    chr1_rep1$richness_corrected,
    7 / 3,
    tolerance = 1e-12
  )
})

test_that("duplicate block draws do not double-count repeat families", {

  block_data <- make_richness_test_data()
  boot <- make_richness_test_bootstrap()

  out <- bootstrap_richness(
    block_data,
    boot
  )

  chr1_rep2 <- out[
    out$group == "Chr1" &
      out$replicate == 2,
    ,
    drop = FALSE
  ]

  ## Replicate 2 samples block 11 twice.
  ##
  ## Families present in block 11 are A and B.
  ## They are each detected once for richness purposes.

  expect_equal(
    chr1_rep2$richness_detected,
    2L
  )

  expect_equal(
    chr1_rep2$richness_corrected,
    7 / 3,
    tolerance = 1e-12
  )
})


test_that("bootstrap_richness handles incomplete family detection", {

  block_data <- make_richness_test_data()
  boot <- make_richness_test_bootstrap()

  out <- bootstrap_richness(
    block_data,
    boot
  )

  chr2_rep2 <- out[
    out$group == "Chr2" &
      out$replicate == 2,
    ,
    drop = FALSE
  ]

  ## C occurs in both Chr2 blocks, so pi_C = 1.
  ## Replicate 2 detects only C.

  expect_equal(
    chr2_rep2$richness_detected,
    1L
  )

  expect_equal(
    chr2_rep2$richness_corrected,
    1
  )
})


test_that("bootstrap_richness calculates group-level inclusion probabilities", {

  block_data <- make_richness_test_data()
  boot <- make_richness_test_bootstrap()

  groups <- c(
    Chr1 = "A",
    Chr2 = "A"
  )

  out <- bootstrap_richness(
    block_data,
    boot,
    chromosome_groups = groups
  )

  expect_true(
    all(out$level == "chromosome_group")
  )

  expect_equal(
    levels(out$group),
    "A"
  )

  expect_equal(nrow(out), 2L)

  rep1 <- out[
    out$replicate == 1,
    ,
    drop = FALSE
  ]

  ## Replicate 1 samples:
  ## Chr1: 11,12
  ## Chr2: 21,22
  ##
  ## Detected families: A, B, C
  ##
  ## B occurs in both blocks of Chr1:
  ##   pi_B = 1
  ##
  ## C occurs in both blocks of Chr2:
  ##   pi_C = 1
  ##
  ## A occurs in one of two blocks on Chr1
  ## and one of two blocks on Chr2.
  ##
  ## Probability A is missed on Chr1:
  ##   (1 - 1/2)^2 = 1/4
  ##
  ## Probability A is missed on Chr2:
  ##   1/4
  ##
  ## Probability A is missed from both:
  ##   1/4 * 1/4 = 1/16
  ##
  ## Therefore:
  ##   pi_A = 1 - 1/16 = 15/16
  ##   weight_A = 16/15
  ##
  ## Corrected group richness:
  ##   16/15 + 1 + 1 = 46/15

  expect_equal(
    rep1$richness_detected,
    3L
  )

  expect_equal(
    rep1$richness_corrected,
    46 / 15,
    tolerance = 1e-12
  )
})

test_that("grouped richness counts families once across chromosomes", {

  block_data <- make_richness_test_data()
  boot <- make_richness_test_bootstrap()

  groups <- c(
    Chr1 = "A",
    Chr2 = "A"
  )

  out <- bootstrap_richness(
    block_data,
    boot,
    chromosome_groups = groups
  )

  rep2 <- out[
    out$replicate == 2,
    ,
    drop = FALSE
  ]

  ## Replicate 2 samples:
  ## Chr1: 11,11 -> A,B
  ## Chr2: 22,22 -> C
  ##
  ## Detected families are still A,B,C.
  ##
  ## A occurs in the selected Chr1 block, but its group-level
  ## correction is still based on its probability of detection
  ## across the original grouped sampling design.

  expect_equal(
    rep2$richness_detected,
    3L
  )

  expect_equal(
    rep2$richness_corrected,
    46 / 15,
    tolerance = 1e-12
  )
})


test_that("duplicate block-family records do not affect richness", {

  block_data <- make_richness_test_data()
  boot <- make_richness_test_bootstrap()

  ## Add duplicate annotation records for A in block 11.
  block_data$block_family <- rbind(
    block_data$block_family,
    data.frame(
      block_row = c(11L, 11L),
      repeat_family = c("A", "A")
    )
  )

  out <- bootstrap_richness(
    block_data,
    boot
  )

  chr1_rep1 <- out[
    out$group == "Chr1" &
      out$replicate == 1,
    ,
    drop = FALSE
  ]

  expect_equal(
    chr1_rep1$richness_detected,
    2L
  )

  expect_equal(
    chr1_rep1$richness_corrected,
    7 / 3,
    tolerance = 1e-12
  )
})


test_that("bootstrap_richness rejects incomplete chromosome mappings", {

  block_data <- make_richness_test_data()
  boot <- make_richness_test_bootstrap()

  groups <- c(
    Chr1 = "Z"
  )

  expect_error(
    bootstrap_richness(
      block_data,
      boot,
      chromosome_groups = groups
    ),
    "missing chromosomes"
  )
})


test_that("bootstrap_richness rejects unnamed chromosome groups", {

  block_data <- make_richness_test_data()
  boot <- make_richness_test_bootstrap()

  groups <- c("Z", "A")

  expect_error(
    bootstrap_richness(
      block_data,
      boot,
      chromosome_groups = groups
    ),
    "named character vector"
  )
})


test_that("bootstrap_richness rejects mismatched assemblies", {

  block_data <- make_richness_test_data()
  boot <- make_richness_test_bootstrap()

  boot$assembly <- "other_assembly"

  expect_error(
    bootstrap_richness(
      block_data,
      boot
    ),
    "do not match"
  )
})


test_that("bootstrap_richness rejects unknown block rows in block_family", {

  block_data <- make_richness_test_data()
  boot <- make_richness_test_bootstrap()

  block_data$block_family$block_row[1] <- 999L

  expect_error(
    bootstrap_richness(
      block_data,
      boot
    ),
    "not present in block_summary"
  )
})


