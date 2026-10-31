## -------------------------------------------------------------------------
## Test data
## -------------------------------------------------------------------------

make_pacbio_jaccard_test_data <- function() {

  ## Two taxa, two chromosomes, two reads per taxon/chromosome.
  ## Every read is 1000 bp, so target_bp = 2000 requires all reads
  ## for that taxon/chromosome to be sampled.
  ##
  ## Chr1:
  ##   mori      = {A, B}
  ##   mandarina = {A, C}
  ##
  ##   richness = 2, 2
  ##   shared   = 1
  ##   unique   = 1, 1
  ##   union    = 3
  ##   Jaccard  = 1/3
  ##
  ## W:
  ##   mori      = {D}; second read has no detected repeat
  ##   mandarina = {D, E}
  ##
  ##   richness = 1, 2
  ##   shared   = 1
  ##   unique   = 0, 1
  ##   union    = 2
  ##   Jaccard  = 1/2

  inventory <- data.frame(
    read_row = 1:8,
    read_id = paste0("read", 1:8),
    chromosome = c(
      "Chr1", "Chr1",
      "W", "W",
      "Chr1", "Chr1",
      "W", "W"
    ),
    taxon = c(
      "mori", "mori",
      "mori", "mori",
      "mandarina", "mandarina",
      "mandarina", "mandarina"
    ),
    read_length = rep(1000, 8),
    stringsAsFactors = FALSE
  )

  incidence <- data.frame(
    read_row = c(
      1L, 2L,       # mori Chr1: A, B
      3L,           # mori W: D; read 4 has no repeat
      5L, 6L,       # mandarina Chr1: A, C
      7L, 8L        # mandarina W: D, E
    ),
    repeat_family = c(
      "A", "B",
      "D",
      "A", "C",
      "D", "E"
    ),
    stringsAsFactors = FALSE
  )

  out <- list(
    inventory = inventory,
    incidence = incidence,
    group_summary = NULL
  )

  class(out) <- "pacbio_data"

  out
}


## -------------------------------------------------------------------------
## Basic output structure
## -------------------------------------------------------------------------

test_that("subsample_pacbio_jaccard returns expected output structure", {

  x <- make_pacbio_jaccard_test_data()

  out <- subsample_pacbio_jaccard(
    x,
    target_bp = 2000,
    taxa = c("mori", "mandarina"),
    n_rep = 3,
    seed = 123
  )

  expect_s3_class(out, "data.frame")

  expect_named(
    out,
    c(
      "taxon_1",
      "taxon_2",
      "chromosome",
      "replicate",
      "target_bp",
      "sampled_bp_1",
      "sampled_bp_2",
      "n_reads_1",
      "n_reads_2",
      "richness_1",
      "richness_2",
      "shared",
      "unique_1",
      "unique_2",
      "union",
      "jaccard"
    )
  )

  ## 2 chromosomes x 3 replicates
  expect_equal(
    nrow(out),
    6L
  )

  expect_equal(
    levels(out$chromosome),
    c("Chr1", "W")
  )
})


## -------------------------------------------------------------------------
## Exact Jaccard calculations
## -------------------------------------------------------------------------

test_that("subsample_pacbio_jaccard calculates exact Chr1 statistics", {

  x <- make_pacbio_jaccard_test_data()

  out <- subsample_pacbio_jaccard(
    x,
    target_bp = 2000,
    taxa = c("mori", "mandarina"),
    n_rep = 3,
    seed = 123
  )

  chr1 <- out[
    as.character(out$chromosome) == "Chr1",
    ,
    drop = FALSE
  ]

  ## All reads must be selected, so every replicate must give the
  ## complete family sets {A,B} and {A,C}.

  expect_true(
    all(chr1$richness_1 == 2L)
  )

  expect_true(
    all(chr1$richness_2 == 2L)
  )

  expect_true(
    all(chr1$shared == 1L)
  )

  expect_true(
    all(chr1$unique_1 == 1L)
  )

  expect_true(
    all(chr1$unique_2 == 1L)
  )

  expect_true(
    all(chr1$union == 3L)
  )

  expect_equal(
    chr1$jaccard,
    rep(1 / 3, 3)
  )
})


test_that("subsample_pacbio_jaccard handles repeat-negative reads correctly", {

  x <- make_pacbio_jaccard_test_data()

  out <- subsample_pacbio_jaccard(
    x,
    target_bp = 2000,
    taxa = c("mori", "mandarina"),
    n_rep = 3,
    seed = 123
  )

  w <- out[
    as.character(out$chromosome) == "W",
    ,
    drop = FALSE
  ]

  ## Both mori W reads are sampled, but one has no repeat annotation.
  ## It contributes 1000 bp to sampled sequence but contributes no
  ## repeat family.

  expect_true(
    all(w$n_reads_1 == 2L)
  )

  expect_true(
    all(w$sampled_bp_1 == 2000)
  )

  expect_true(
    all(w$richness_1 == 1L)
  )

  expect_true(
    all(w$richness_2 == 2L)
  )

  expect_true(
    all(w$shared == 1L)
  )

  expect_true(
    all(w$unique_1 == 0L)
  )

  expect_true(
    all(w$unique_2 == 1L)
  )

  expect_true(
    all(w$union == 2L)
  )

  expect_equal(
    w$jaccard,
    rep(0.5, 3)
  )
})


## -------------------------------------------------------------------------
## Sampling depth
## -------------------------------------------------------------------------

test_that("subsample_pacbio_jaccard reaches requested sequence depth", {

  x <- make_pacbio_jaccard_test_data()

  ## At 1000 bp exactly one 1000-bp read is sufficient for every sample.

  out <- subsample_pacbio_jaccard(
    x,
    target_bp = 1000,
    taxa = c("mori", "mandarina"),
    n_rep = 10,
    seed = 123
  )

  expect_true(
    all(out$sampled_bp_1 >= out$target_bp)
  )

  expect_true(
    all(out$sampled_bp_2 >= out$target_bp)
  )

  expect_true(
    all(out$n_reads_1 == 1L)
  )

  expect_true(
    all(out$n_reads_2 == 1L)
  )
})


test_that("subsample_pacbio_jaccard accepts chromosome-specific targets", {

  x <- make_pacbio_jaccard_test_data()

  targets <- c(
    Chr1 = 1000,
    W = 2000
  )

  out <- subsample_pacbio_jaccard(
    x,
    target_bp = targets,
    taxa = c("mori", "mandarina"),
    n_rep = 2,
    seed = 123
  )

  chr1 <- out[
    as.character(out$chromosome) == "Chr1",
    ,
    drop = FALSE
  ]

  w <- out[
    as.character(out$chromosome) == "W",
    ,
    drop = FALSE
  ]

  expect_true(
    all(chr1$target_bp == 1000)
  )

  expect_true(
    all(w$target_bp == 2000)
  )

  expect_true(
    all(chr1$n_reads_1 == 1L)
  )

  expect_true(
    all(chr1$n_reads_2 == 1L)
  )

  expect_true(
    all(w$n_reads_1 == 2L)
  )

  expect_true(
    all(w$n_reads_2 == 2L)
  )
})


## -------------------------------------------------------------------------
## Reproducibility
## -------------------------------------------------------------------------

test_that("subsample_pacbio_jaccard is reproducible with a fixed seed", {

  x <- make_pacbio_jaccard_test_data()

  out1 <- subsample_pacbio_jaccard(
    x,
    target_bp = 1000,
    taxa = c("mori", "mandarina"),
    n_rep = 20,
    seed = 999
  )

  out2 <- subsample_pacbio_jaccard(
    x,
    target_bp = 1000,
    taxa = c("mori", "mandarina"),
    n_rep = 20,
    seed = 999
  )

  expect_equal(
    out1,
    out2
  )
})


## -------------------------------------------------------------------------
## Taxon selection
## -------------------------------------------------------------------------

test_that("subsample_pacbio_jaccard automatically uses two available taxa", {

  x <- make_pacbio_jaccard_test_data()

  out <- subsample_pacbio_jaccard(
    x,
    target_bp = 2000,
    n_rep = 1,
    seed = 123
  )

  expect_equal(
    unique(out$taxon_1),
    "mori"
  )

  expect_equal(
    unique(out$taxon_2),
    "mandarina"
  )
})


test_that("subsample_pacbio_jaccard rejects unknown taxa", {

  x <- make_pacbio_jaccard_test_data()

  expect_error(
    subsample_pacbio_jaccard(
      x,
      target_bp = 1000,
      taxa = c("mori", "unknown"),
      n_rep = 1
    ),
    "not present in pacbio"
  )
})


test_that("subsample_pacbio_jaccard requires two distinct taxa", {

  x <- make_pacbio_jaccard_test_data()

  expect_error(
    subsample_pacbio_jaccard(
      x,
      target_bp = 1000,
      taxa = c("mori", "mori"),
      n_rep = 1
    ),
    "exactly two distinct"
  )
})


## -------------------------------------------------------------------------
## Target validation
## -------------------------------------------------------------------------

test_that("subsample_pacbio_jaccard rejects targets exceeding available bp", {

  x <- make_pacbio_jaccard_test_data()

  expect_error(
    subsample_pacbio_jaccard(
      x,
      target_bp = 3000,
      taxa = c("mori", "mandarina"),
      n_rep = 1
    ),
    "exceeds available sequence"
  )
})


test_that("subsample_pacbio_jaccard rejects invalid target values", {

  x <- make_pacbio_jaccard_test_data()

  expect_error(
    subsample_pacbio_jaccard(
      x,
      target_bp = 0,
      taxa = c("mori", "mandarina"),
      n_rep = 1
    ),
    "positive finite numeric values"
  )

  expect_error(
    subsample_pacbio_jaccard(
      x,
      target_bp = NA_real_,
      taxa = c("mori", "mandarina"),
      n_rep = 1
    ),
    "positive finite numeric values"
  )
})


test_that("subsample_pacbio_jaccard requires targets for every shared chromosome", {

  x <- make_pacbio_jaccard_test_data()

  expect_error(
    subsample_pacbio_jaccard(
      x,
      target_bp = c(
        Chr1 = 1000,
        ChrX = 1000
      ),
      taxa = c("mori", "mandarina"),
      n_rep = 1
    ),
    "missing values for shared chromosomes"
  )
})


## -------------------------------------------------------------------------
## Replicate validation
## -------------------------------------------------------------------------

test_that("subsample_pacbio_jaccard requires a positive integer n_rep", {

  x <- make_pacbio_jaccard_test_data()

  expect_error(
    subsample_pacbio_jaccard(
      x,
      target_bp = 1000,
      taxa = c("mori", "mandarina"),
      n_rep = 0
    ),
    "single positive integer"
  )

  expect_error(
    subsample_pacbio_jaccard(
      x,
      target_bp = 1000,
      taxa = c("mori", "mandarina"),
      n_rep = 1.5
    ),
    "single positive integer"
  )
})


## -------------------------------------------------------------------------
## Validation required because the internal sampling core bypasses the
## validation performed by the exported sample_pacbio_bp() wrapper.
## -------------------------------------------------------------------------

test_that("subsample_pacbio_jaccard rejects duplicate read_row values", {

  x <- make_pacbio_jaccard_test_data()

  x$inventory$read_row[2] <-
    x$inventory$read_row[1]

  expect_error(
    subsample_pacbio_jaccard(
      x,
      target_bp = 1000,
      taxa = c("mori", "mandarina"),
      n_rep = 1
    ),
    "read_row must contain unique values"
  )
})


test_that("subsample_pacbio_jaccard rejects invalid read lengths", {

  x <- make_pacbio_jaccard_test_data()

  bad <- x
  bad$inventory$read_length[1] <- NA_real_

  expect_error(
    subsample_pacbio_jaccard(
      bad,
      target_bp = 1000,
      taxa = c("mori", "mandarina"),
      n_rep = 1
    ),
    "finite, non-missing values"
  )

  bad <- x
  bad$inventory$read_length[1] <- 0

  expect_error(
    subsample_pacbio_jaccard(
      bad,
      target_bp = 1000,
      taxa = c("mori", "mandarina"),
      n_rep = 1
    ),
    "must contain positive values"
  )
})


test_that("subsample_pacbio_jaccard rejects incidence rows absent from inventory", {

  x <- make_pacbio_jaccard_test_data()

  x$incidence$read_row[1] <- 999L

  expect_error(
    subsample_pacbio_jaccard(
      x,
      target_bp = 1000,
      taxa = c("mori", "mandarina"),
      n_rep = 1
    ),
    "not present in inventory"
  )
})


test_that("subsample_pacbio_jaccard rejects missing repeat-family identifiers", {

  x <- make_pacbio_jaccard_test_data()

  x$incidence$repeat_family[1] <- NA_character_

  expect_error(
    subsample_pacbio_jaccard(
      x,
      target_bp = 1000,
      taxa = c("mori", "mandarina"),
      n_rep = 1
    ),
    "missing or empty repeat-family"
  )
})


## -------------------------------------------------------------------------
## Chromosome intersection behavior
## -------------------------------------------------------------------------

test_that("subsample_pacbio_jaccard analyzes only chromosomes shared by taxa", {

  x <- make_pacbio_jaccard_test_data()

  ## Add one chromosome present only in mori.

  extra <- data.frame(
    read_row = 9L,
    read_id = "read9",
    chromosome = "ChrX",
    taxon = "mori",
    read_length = 1000,
    stringsAsFactors = FALSE
  )

  x$inventory <- rbind(
    x$inventory,
    extra
  )

  ## Suppress the expected informational exclusion message because the
  ## purpose of this test is the resulting chromosome set.

  out <- suppressMessages(
    subsample_pacbio_jaccard(
      x,
      target_bp = 1000,
      taxa = c("mori", "mandarina"),
      n_rep = 1,
      seed = 123
    )
  )

  expect_equal(
    levels(out$chromosome),
    c("Chr1", "W")
  )

  expect_false(
    "ChrX" %in%
      as.character(out$chromosome)
  )
})

