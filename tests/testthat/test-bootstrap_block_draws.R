## tests/testthat/test-bootstrap-block-draws.R


make_bootstrap_test_data <- function() {

  block_summary <- data.frame(
    block_row = c(11L, 12L, 13L, 21L, 22L),
    assembly = rep("test_assembly", 5),
    seqname = factor(
      c("seq1", "seq1", "seq1", "seq2", "seq2"),
      levels = c("seq1", "seq2")
    ),
    chromosome = factor(
      c("Chr1", "Chr1", "Chr1", "Chr2", "Chr2"),
      levels = c("Chr1", "Chr2")
    ),
    block_index = c(1L, 2L, 3L, 1L, 2L),
    block_id = c(
      "Chr1:0001",
      "Chr1:0002",
      "Chr1:0003",
      "Chr2:0001",
      "Chr2:0002"
    ),
    start = c(1L, 101L, 201L, 1L, 101L),
    end = c(100L, 200L, 300L, 100L, 200L),
    block_bp = rep(100L, 5),
    n_blocks = c(3L, 3L, 3L, 2L, 2L),
    repeat_bp = c(20L, 40L, 60L, 10L, 30L),
    repeat_fraction = c(0.2, 0.4, 0.6, 0.1, 0.3)
  )

  list(
    block_summary = block_summary
  )
}


test_that("bootstrap_block_draws returns expected object structure", {

  x <- make_bootstrap_test_data()

  boot <- bootstrap_block_draws(
    x,
    n_boot = 10,
    seed = 123
  )

  expect_s3_class(boot, "block_bootstrap")

  expect_named(
    boot,
    c(
      "assembly",
      "n_boot",
      "seed",
      "chromosome_info",
      "draws"
    )
  )

  expect_equal(boot$assembly, "test_assembly")
  expect_equal(boot$n_boot, 10L)
  expect_equal(boot$seed, 123)

  expect_true(is.data.frame(boot$chromosome_info))
  expect_true(is.list(boot$draws))

  expect_named(
    boot$draws,
    c("Chr1", "Chr2")
  )
})


test_that("each chromosome receives the correct number of draws", {

  x <- make_bootstrap_test_data()

  boot <- bootstrap_block_draws(
    x,
    n_boot = 25,
    seed = 123
  )

  ## Chr1 has 3 blocks
  expect_equal(
    dim(boot$draws$Chr1),
    c(25L, 3L)
  )

  ## Chr2 has 2 blocks
  expect_equal(
    dim(boot$draws$Chr2),
    c(25L, 2L)
  )
})


test_that("blocks are sampled only from their own chromosome", {

  x <- make_bootstrap_test_data()

  boot <- bootstrap_block_draws(
    x,
    n_boot = 100,
    seed = 456
  )

  chr1_blocks <- c(11L, 12L, 13L)
  chr2_blocks <- c(21L, 22L)

  expect_true(
    all(boot$draws$Chr1 %in% chr1_blocks)
  )

  expect_true(
    all(boot$draws$Chr2 %in% chr2_blocks)
  )

  expect_false(
    any(boot$draws$Chr1 %in% chr2_blocks)
  )

  expect_false(
    any(boot$draws$Chr2 %in% chr1_blocks)
  )
})


test_that("block_row identifiers are preserved rather than converted to local indices", {

  x <- make_bootstrap_test_data()

  boot <- bootstrap_block_draws(
    x,
    n_boot = 50,
    seed = 789
  )

  expect_true(
    all(boot$draws$Chr1 %in% c(11L, 12L, 13L))
  )

  expect_true(
    all(boot$draws$Chr2 %in% c(21L, 22L))
  )

  ## In particular, chromosome-local indices 1, 2, 3
  ## should never appear.
  expect_false(
    any(unlist(boot$draws, use.names = FALSE) %in% 1:3)
  )
})


test_that("sampling is performed with replacement", {

  x <- make_bootstrap_test_data()

  boot <- bootstrap_block_draws(
    x,
    n_boot = 100,
    seed = 101
  )

  ## A bootstrap row contains a duplicate when the number
  ## of unique sampled blocks is less than the number drawn.
  chr1_has_duplicate <- apply(
    boot$draws$Chr1,
    1,
    function(z) length(unique(z)) < length(z)
  )

  chr2_has_duplicate <- apply(
    boot$draws$Chr2,
    1,
    function(z) length(unique(z)) < length(z)
  )

  expect_true(any(chr1_has_duplicate))
  expect_true(any(chr2_has_duplicate))
})


test_that("the same seed reproduces identical bootstrap draws", {

  x <- make_bootstrap_test_data()

  boot1 <- bootstrap_block_draws(
    x,
    n_boot = 20,
    seed = 31415
  )

  boot2 <- bootstrap_block_draws(
    x,
    n_boot = 20,
    seed = 31415
  )

  expect_identical(
    boot1$draws,
    boot2$draws
  )

  expect_identical(
    boot1$chromosome_info,
    boot2$chromosome_info
  )
})


test_that("chromosome_info correctly describes the bootstrap design", {

  x <- make_bootstrap_test_data()

  boot <- bootstrap_block_draws(
    x,
    n_boot = 10,
    seed = 123
  )

  chr1 <- boot$chromosome_info[
    boot$chromosome_info$chromosome == "Chr1",
    ,
    drop = FALSE
  ]

  chr2 <- boot$chromosome_info[
    boot$chromosome_info$chromosome == "Chr2",
    ,
    drop = FALSE
  ]

  expect_equal(chr1$n_blocks, 3L)
  expect_equal(chr1$chromosome_bp, 300)

  expect_equal(chr2$n_blocks, 2L)
  expect_equal(chr2$chromosome_bp, 200)
})


test_that("chromosome ordering follows chromosome factor levels", {

  x <- make_bootstrap_test_data()

  ## Reverse the desired chromosome ordering
  x$block_summary$chromosome <- factor(
    x$block_summary$chromosome,
    levels = c("Chr2", "Chr1")
  )

  boot <- bootstrap_block_draws(
    x,
    n_boot = 5,
    seed = 123
  )

  expect_identical(
    names(boot$draws),
    c("Chr2", "Chr1")
  )

  expect_identical(
    boot$chromosome_info$chromosome,
    c("Chr2", "Chr1")
  )
})


test_that("n_boot must be a positive integer", {

  x <- make_bootstrap_test_data()

  expect_error(
    bootstrap_block_draws(x, n_boot = 0),
    "positive integer"
  )

  expect_error(
    bootstrap_block_draws(x, n_boot = -1),
    "positive integer"
  )

  expect_error(
    bootstrap_block_draws(x, n_boot = 2.5),
    "positive integer"
  )

  expect_error(
    bootstrap_block_draws(x, n_boot = c(10, 20)),
    "positive integer"
  )
})


test_that("seed must be NULL or a single integer", {

  x <- make_bootstrap_test_data()

  expect_error(
    bootstrap_block_draws(x, seed = 2.5),
    "single integer"
  )

  expect_error(
    bootstrap_block_draws(x, seed = c(1, 2)),
    "single integer"
  )
})


test_that("invalid block_data objects are rejected", {

  expect_error(
    bootstrap_block_draws(data.frame(x = 1)),
    "build_block_data"
  )

  expect_error(
    bootstrap_block_draws(list()),
    "build_block_data"
  )
})


test_that("missing required block_summary columns are rejected", {

  x <- make_bootstrap_test_data()

  x$block_summary$block_row <- NULL

  expect_error(
    bootstrap_block_draws(x),
    "missing required columns"
  )

  x <- make_bootstrap_test_data()

  x$block_summary$block_bp <- NULL

  expect_error(
    bootstrap_block_draws(x),
    "missing required columns"
  )
})


test_that("multiple assembly identifiers return NA assembly metadata", {

  x <- make_bootstrap_test_data()

  x$block_summary$assembly[1] <- "other_assembly"

  boot <- bootstrap_block_draws(
    x,
    n_boot = 5,
    seed = 123
  )

  expect_true(is.na(boot$assembly))
})
