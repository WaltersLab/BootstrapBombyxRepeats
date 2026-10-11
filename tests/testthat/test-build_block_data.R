make_block_test_repeats <- function() {

  GenomicRanges::GRanges(
    seqnames = c(
      "Chr1",
      "Chr1",
      "Chr1",
      "Chr2"
    ),
    ranges = IRanges::IRanges(
      start = c(
        1,
        201,
        501,
        101
      ),
      end = c(
        100,
        300,
        600,
        200
      )
    ),
    strand = "*",
    repeat_family = c(
      "A",
      "A",
      "B",
      "C"
    ),
    score = c(
      1,
      2,
      3,
      4
    )
  )
}


test_that("build_block_data returns expected components", {

  repeats <- make_block_test_repeats()

  x <- build_block_data(
    repeats = repeats,
    chr_lengths = c(
      Chr1 = 1000,
      Chr2 = 500
    ),
    assembly = "test",
    target_width = 500
  )

  expect_named(
    x,
    c(
      "blocks",
      "block_summary",
      "block_family",
      "observed",
      "settings"
    )
  )

  expect_s4_class(
    x$blocks,
    "GRanges"
  )

  expect_true(
    is.data.frame(x$block_summary)
  )

  expect_true(
    is.data.frame(x$block_family)
  )

  expect_true(
    is.data.frame(x$observed)
  )
})


test_that("block repeat coverage is calculated correctly", {

  repeats <- make_block_test_repeats()

  x <- build_block_data(
    repeats = repeats,
    chr_lengths = c(
      Chr1 = 1000,
      Chr2 = 500
    ),
    assembly = "test",
    target_width = 500
  )

  chr1 <- x$block_summary[
    x$block_summary$chromosome == "Chr1",
  ]

  ## Chr1 block 1 contains:
  ##   A: 1-100      = 100 bp
  ##   A: 201-300    = 100 bp
  ##
  ## Total = 200 bp

  expect_equal(
    chr1$repeat_bp[1],
    200
  )

  ## Chr1 block 2 contains:
  ##   B: 501-600 = 100 bp

  expect_equal(
    chr1$repeat_bp[2],
    100
  )
})


test_that("repeat-family records aggregate within blocks", {

  repeats <- make_block_test_repeats()

  x <- build_block_data(
    repeats = repeats,
    chr_lengths = c(
      Chr1 = 1000,
      Chr2 = 500
    ),
    assembly = "test",
    target_width = 500
  )

  a <- x$block_family[
    x$block_family$chromosome == "Chr1" &
      x$block_family$block_index == 1 &
      x$block_family$repeat_family == "A",
  ]

  expect_equal(
    nrow(a),
    1
  )

  expect_equal(
    a$overlap_bp,
    200
  )
})


test_that("observed richness is calculated by chromosome", {

  repeats <- make_block_test_repeats()

  x <- build_block_data(
    repeats = repeats,
    chr_lengths = c(
      Chr1 = 1000,
      Chr2 = 500
    ),
    assembly = "test",
    target_width = 500
  )

  chr1 <- x$observed[
    x$observed$chromosome == "Chr1",
  ]

  chr2 <- x$observed[
    x$observed$chromosome == "Chr2",
  ]

  expect_equal(
    chr1$richness,
    2L
  )

  expect_equal(
    chr2$richness,
    1L
  )
})


test_that("observed chromosome coverage is correct", {

  repeats <- make_block_test_repeats()

  x <- build_block_data(
    repeats = repeats,
    chr_lengths = c(
      Chr1 = 1000,
      Chr2 = 500
    ),
    assembly = "test",
    target_width = 500
  )

  chr1 <- x$observed[
    x$observed$chromosome == "Chr1",
  ]

  expect_equal(
    chr1$chromosome_bp,
    1000
  )

  expect_equal(
    chr1$repeat_bp,
    300
  )

  expect_equal(
    chr1$repeat_fraction,
    0.3
  )

  expect_equal(
    chr1$repeat_percent,
    30
  )
})


test_that("repeat classes are added correctly", {

  repeats <- make_block_test_repeats()

  classes <- data.frame(
    repeat_family = c(
      "A",
      "B",
      "C"
    ),
    repeat_class = c(
      "LINE",
      "DNA",
      "LTR"
    )
  )

  x <- build_block_data(
    repeats = repeats,
    chr_lengths = c(
      Chr1 = 1000,
      Chr2 = 500
    ),
    assembly = "test",
    target_width = 500,
    repeat_classes = classes
  )

  expect_true(
    "repeat_class" %in%
      names(x$block_family)
  )

  expect_equal(
    unique(
      x$block_family$repeat_class[
        x$block_family$repeat_family == "A"
      ]
    ),
    "LINE"
  )
})


test_that("missing repeat classes are detected", {

  repeats <- make_block_test_repeats()

  incomplete_classes <- data.frame(
    repeat_family = c(
      "A",
      "B"
    ),
    repeat_class = c(
      "LINE",
      "DNA"
    )
  )

  expect_error(
    build_block_data(
      repeats = repeats,
      chr_lengths = c(
        Chr1 = 1000,
        Chr2 = 500
      ),
      assembly = "test",
      target_width = 500,
      repeat_classes =
        incomplete_classes
    ),
    "no class annotation"
  )
})


test_that("overlapping repeat annotations are rejected", {

  repeats <- GenomicRanges::GRanges(
    seqnames = c(
      "Chr1",
      "Chr1"
    ),
    ranges = IRanges::IRanges(
      start = c(
        100,
        150
      ),
      end = c(
        200,
        250
      )
    ),
    repeat_family = c(
      "A",
      "B"
    )
  )

  expect_error(
    build_block_data(
      repeats = repeats,
      chr_lengths = c(
        Chr1 = 1000
      ),
      assembly = "test"
    ),
    "resolve_repeat_overlaps"
  )
})


test_that("repeat annotations outside chromosome boundaries are rejected", {

  repeats <- GenomicRanges::GRanges(
    seqnames = "Chr1",
    ranges = IRanges::IRanges(
      start = 900,
      end = 1100
    ),
    repeat_family = "A"
  )

  expect_error(
    build_block_data(
      repeats = repeats,
      chr_lengths = c(
        Chr1 = 1000
      ),
      assembly = "test"
    ),
    "extend beyond chromosome lengths"
  )
})
