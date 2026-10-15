make_fraction_test_data <- function() {

  block_summary <- data.frame(
    block_row = c(11L, 12L, 21L, 22L),
    assembly = rep("test_assembly", 4),
    chromosome = factor(
      c("Chr1", "Chr1", "Chr2", "Chr2"),
      levels = c("Chr1", "Chr2")
    ),
    block_bp = c(100L, 100L, 100L, 200L),
    repeat_bp = c(20L, 60L, 10L, 100L)
  )

  list(
    block_summary = block_summary
  )
}


make_fraction_test_bootstrap <- function() {

  draws <- list(
    Chr1 = matrix(
      c(
        11L, 12L,   # replicate 1
        11L, 11L    # replicate 2
      ),
      nrow = 2,
      byrow = TRUE
    ),

    Chr2 = matrix(
      c(
        21L, 22L,   # replicate 1
        22L, 22L    # replicate 2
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
      chromosome_bp = c(200L, 300L)
    ),
    draws = draws
  )

  class(x) <- "block_bootstrap"

  x
}




test_that("bootstrap_fraction returns chromosome-level estimates by default", {

  block_data <- make_fraction_test_data()
  boot <- make_fraction_test_bootstrap()

  out <- bootstrap_fraction(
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
      "repeat_bp",
      "block_bp",
      "repeat_fraction",
      "repeat_percent"
    )
  )

  expect_true(all(out$level == "chromosome"))

  expect_equal(
    levels(out$group),
    c("Chr1", "Chr2")
  )

  expect_equal(nrow(out), 4L)
})



test_that("bootstrap_fraction calculates correct chromosome-level fractions", {

  block_data <- make_fraction_test_data()
  boot <- make_fraction_test_bootstrap()

  out <- bootstrap_fraction(
    block_data,
    boot
  )

  chr1_rep1 <- out[
    out$group == "Chr1" &
      out$replicate == 1,
    ,
    drop = FALSE
  ]

  ## Chr1 replicate 1:
  ## repeat_bp = 20 + 60 = 80
  ## block_bp  = 100 + 100 = 200
  expect_equal(chr1_rep1$repeat_bp, 80)
  expect_equal(chr1_rep1$block_bp, 200)
  expect_equal(chr1_rep1$repeat_fraction, 0.4)
  expect_equal(chr1_rep1$repeat_percent, 40)

  chr1_rep2 <- out[
    out$group == "Chr1" &
      out$replicate == 2,
    ,
    drop = FALSE
  ]

  ## Same block sampled twice
  expect_equal(chr1_rep2$repeat_bp, 40)
  expect_equal(chr1_rep2$block_bp, 200)
  expect_equal(chr1_rep2$repeat_fraction, 0.2)
})


test_that("bootstrap_fraction handles unequal block widths correctly", {

  block_data <- make_fraction_test_data()
  boot <- make_fraction_test_bootstrap()

  out <- bootstrap_fraction(
    block_data,
    boot
  )

  chr2_rep1 <- out[
    out$group == "Chr2" &
      out$replicate == 1,
    ,
    drop = FALSE
  ]

  ## repeat_bp = 10 + 100 = 110
  ## block_bp  = 100 + 200 = 300
  expect_equal(chr2_rep1$repeat_bp, 110)
  expect_equal(chr2_rep1$block_bp, 300)
  expect_equal(chr2_rep1$repeat_fraction, 110 / 300)
})



test_that("bootstrap_fraction pools chromosome groups before calculating fraction", {

  block_data <- make_fraction_test_data()
  boot <- make_fraction_test_bootstrap()

  groups <- c(
    Chr1 = "X",
    Chr2 = "X"
  )

  out <- bootstrap_fraction(
    block_data,
    boot,
    chromosome_groups = groups
  )

  expect_true(all(out$level == "chromosome_group"))
  expect_equal(levels(out$group), "X")
  expect_equal(nrow(out), 2L)

  rep1 <- out[
    out$replicate == 1,
    ,
    drop = FALSE
  ]

  ## Chr1: 80 / 200
  ## Chr2: 110 / 300
  ##
  ## Combined:
  ## repeat_bp = 190
  ## block_bp  = 500
  ## fraction  = 0.38
  expect_equal(rep1$repeat_bp, 190)
  expect_equal(rep1$block_bp, 500)
  expect_equal(rep1$repeat_fraction, 190 / 500)
  expect_equal(rep1$repeat_percent, 38)
})


test_that("bootstrap_fraction supports multiple chromosome groups", {

  block_data <- make_fraction_test_data()
  boot <- make_fraction_test_bootstrap()

  groups <- c(
    Chr1 = "Z",
    Chr2 = "A"
  )

  out <- bootstrap_fraction(
    block_data,
    boot,
    chromosome_groups = groups
  )

  expect_equal(
    levels(out$group),
    c("Z", "A")
  )

  expect_equal(
    sort(unique(as.character(out$group))),
    c("A", "Z")
  )

  expect_equal(nrow(out), 4L)
})


test_that("bootstrap_fraction rejects incomplete chromosome mappings", {

  block_data <- make_fraction_test_data()
  boot <- make_fraction_test_bootstrap()

  groups <- c(
    Chr1 = "Z"
  )

  expect_error(
    bootstrap_fraction(
      block_data,
      boot,
      chromosome_groups = groups
    ),
    "missing chromosomes"
  )
})


test_that("bootstrap_fraction rejects unnamed chromosome groups", {

  block_data <- make_fraction_test_data()
  boot <- make_fraction_test_bootstrap()

  groups <- c("Z", "A")

  expect_error(
    bootstrap_fraction(
      block_data,
      boot,
      chromosome_groups = groups
    ),
    "named character vector"
  )
})


test_that("bootstrap_fraction rejects duplicate chromosome names in group map", {

  block_data <- make_fraction_test_data()
  boot <- make_fraction_test_bootstrap()

  groups <- c(
    Chr1 = "Z",
    Chr1 = "A",
    Chr2 = "A"
  )

  expect_error(
    bootstrap_fraction(
      block_data,
      boot,
      chromosome_groups = groups
    ),
    "must be unique"
  )
})


test_that("bootstrap_fraction rejects mismatched assemblies", {

  block_data <- make_fraction_test_data()
  boot <- make_fraction_test_bootstrap()

  boot$assembly <- "other_assembly"

  expect_error(
    bootstrap_fraction(
      block_data,
      boot
    ),
    "do not match"
  )
})


test_that("bootstrap_fraction rejects unknown block_row identifiers", {

  block_data <- make_fraction_test_data()
  boot <- make_fraction_test_bootstrap()

  boot$draws$Chr1[1, 1] <- 999L

  expect_error(
    bootstrap_fraction(
      block_data,
      boot
    ),
    "not present"
  )
})



test_that("group order follows first appearance in chromosome_groups", {

  block_data <- make_fraction_test_data()
  boot <- make_fraction_test_bootstrap()

  groups <- c(
    Chr1 = "W",
    Chr2 = "A"
  )

  out <- bootstrap_fraction(
    block_data,
    boot,
    chromosome_groups = groups
  )

  expect_identical(
    levels(out$group),
    c("W", "A")
  )
})
