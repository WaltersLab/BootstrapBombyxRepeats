test_that("make_blocks covers chromosomes completely", {

  chr_lengths <- c(
    Chr1 = 1000,
    Chr2 = 550
  )

  x <- make_blocks(
    chr_lengths,
    target_width = 200,
    assembly = "test"
  )

  ## Total block sequence should equal total chromosome sequence.
  expect_equal(
    sum(IRanges::width(x)),
    sum(chr_lengths)
  )

  ## First block begins at base 1.
  expect_equal(
    min(BiocGenerics::start(x[
      GenomeInfoDb::seqnames(x) == "Chr1"
    ])),
    1L
  )

  ## Last block ends at chromosome length.
  expect_equal(
    max(BiocGenerics::end(x[
      GenomeInfoDb::seqnames(x) == "Chr1"
    ])),
    1000L
  )

  expect_equal(
    max(BiocGenerics::end(x[
      GenomeInfoDb::seqnames(x) == "Chr2"
    ])),
    550L
  )
})


test_that("blocks within a chromosome have nearly equal widths", {

  x <- make_blocks(
    c(Chr1 = 1033),
    target_width = 200
  )

  block_widths <- IRanges::width(x)

  expect_lte(
    max(block_widths) - min(block_widths),
    1
  )
})


test_that("number of blocks scales with chromosome length", {

  x <- make_blocks(
    c(
      Chr1 = 1000,
      Chr2 = 2000
    ),
    target_width = 200
  )

  chr <- as.character(
    GenomeInfoDb::seqnames(x)
  )

  expect_equal(
    sum(chr == "Chr1"),
    5
  )

  expect_equal(
    sum(chr == "Chr2"),
    10
  )
})


test_that("chromosome_map assigns biological chromosome labels", {

  x <- make_blocks(
    chr_lengths = c(
      accession_A = 1000,
      accession_B = 1000
    ),
    chromosome_map = c(
      accession_A = "Chr1",
      accession_B = "ChrW"
    ),
    target_width = 500
  )

  seqs <- as.character(GenomeInfoDb::seqnames(x))

  expect_equal(
    unique(
      as.character(
        S4Vectors::mcols(x)$chromosome[
          seqs == "accession_A"
        ]
      )
    ),
    "Chr1"
  )

  expect_equal(
    unique(
      as.character(
        S4Vectors::mcols(x)$chromosome[
          seqs == "accession_B"
        ]
      )
    ),
    "ChrW"
  )
})


test_that("make_blocks records assembly and block metadata", {

  x <- make_blocks(
    c(Chr1 = 1000),
    target_width = 250,
    assembly = "p50T"
  )

  expect_equal(
    unique(S4Vectors::mcols(x)$assembly),
    "p50T"
  )

  expect_equal(
    S4Vectors::mcols(x)$block_index,
    1:4
  )

  expect_equal(
    S4Vectors::mcols(x)$block_id,
    c(
      "Chr1:0001",
      "Chr1:0002",
      "Chr1:0003",
      "Chr1:0004"
    )
  )

  expect_true(
    all(S4Vectors::mcols(x)$n_blocks == 4)
  )
})


test_that("short chromosomes still receive one block", {

  x <- make_blocks(
    c(Chr1 = 50),
    target_width = 100000
  )

  expect_length(x, 1)

  expect_equal(
    BiocGenerics::start(x),
    1L
  )

  expect_equal(
    BiocGenerics::end(x),
    50L
  )
})


test_that("make_blocks rejects invalid chromosome lengths", {

  expect_error(
    make_blocks(c(Chr1 = -100)),
    "positive"
  )

  expect_error(
    make_blocks(c(Chr1 = 100.5)),
    "whole numbers"
  )

  expect_error(
    make_blocks(c(1000)),
    "names"
  )
})


test_that("make_blocks detects incomplete chromosome maps", {

  expect_error(
    make_blocks(
      chr_lengths = c(
        seq1 = 1000,
        seq2 = 1000
      ),
      chromosome_map = c(
        seq1 = "Chr1"
      )
    ),
    "Missing chromosome labels"
  )
})
