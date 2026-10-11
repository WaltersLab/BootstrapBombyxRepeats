## Helper for constructing small synthetic RepeatMasker annotations.
make_test_repeats <- function(start,
                              end,
                              score,
                              family,
                              seqname = "Chr1",
                              strand = "+") {

  GenomicRanges::GRanges(
    seqnames = seqname,
    ranges = IRanges::IRanges(
      start = start,
      end = end
    ),
    strand = strand,
    score = score,
    repeat_family = family
  )
}


test_that("non-overlapping annotations are unchanged", {

  x <- make_test_repeats(
    start = c(100, 300),
    end = c(200, 400),
    score = c(2, 3),
    family = c("A", "B")
  )

  y <- resolve_repeat_overlaps(
    x,
    mc.cores = 1,
    verbose = FALSE
  )

  expect_length(y, 2)

  expect_equal(
    BiocGenerics::start(y),
    c(100L, 300L)
  )

  expect_equal(
    BiocGenerics::end(y),
    c(200L, 400L)
  )

  expect_equal(
    as.character(y$repeat_family),
    c("A", "B")
  )
})


test_that("lower divergence wins a partial overlap", {

  ## A: 100-----------200    score 5
  ## B:       150-----------250    score 2
  ##
  ## Expected:
  ##
  ## A: 100--149
  ## B:      150-----------250

  x <- make_test_repeats(
    start = c(100, 150),
    end = c(200, 250),
    score = c(5, 2),
    family = c("A", "B")
  )

  y <- resolve_repeat_overlaps(
    x,
    mc.cores = 1,
    verbose = FALSE
  )

  expect_equal(
    as.character(y$repeat_family),
    c("A", "B")
  )

  expect_equal(
    BiocGenerics::start(y),
    c(100L, 150L)
  )

  expect_equal(
    BiocGenerics::end(y),
    c(149L, 250L)
  )
})


test_that("better nested annotation splits the enclosing annotation", {

  ## A: 100----------------300   score 5
  ## B:       150----200          score 2
  ##
  ## Expected:
  ##
  ## A: 100-149
  ## B: 150-200
  ## A: 201-300

  x <- make_test_repeats(
    start = c(100, 150),
    end = c(300, 200),
    score = c(5, 2),
    family = c("A", "B")
  )

  y <- resolve_repeat_overlaps(
    x,
    mc.cores = 1,
    verbose = FALSE
  )

  expect_equal(
    as.character(y$repeat_family),
    c("A", "B", "A")
  )

  expect_equal(
    BiocGenerics::start(y),
    c(100L, 150L, 201L)
  )

  expect_equal(
    BiocGenerics::end(y),
    c(149L, 200L, 300L)
  )

  ## Original annotation A should now have two fragments.
  a_fragments <- y[y$repeat_family == "A"]

  expect_equal(
    a_fragments$fragment_index,
    c(1L, 2L)
  )
})


test_that("inferior nested annotation is completely removed", {

  ## A encloses B and has the lower divergence.
  ##
  ## B should leave no surviving sequence.

  x <- make_test_repeats(
    start = c(100, 150),
    end = c(300, 200),
    score = c(2, 5),
    family = c("A", "B")
  )

  y <- resolve_repeat_overlaps(
    x,
    mc.cores = 1,
    verbose = FALSE
  )

  expect_length(y, 1)

  expect_equal(
    as.character(y$repeat_family),
    "A"
  )

  expect_equal(
    BiocGenerics::start(y),
    100L
  )

  expect_equal(
    BiocGenerics::end(y),
    300L
  )

  diagnostics <- S4Vectors::metadata(y)$overlap_resolution

  expect_equal(
    diagnostics$removed_annotations,
    1
  )

  expect_equal(
    diagnostics$removed_families,
    1
  )
})


test_that("longer annotation wins when divergence scores tie", {

  ## A = 101 bp
  ## B = 151 bp
  ##
  ## Both score 2, so B should win their shared portion.

  x <- make_test_repeats(
    start = c(100, 150),
    end = c(200, 300),
    score = c(2, 2),
    family = c("A", "B")
  )

  y <- resolve_repeat_overlaps(
    x,
    mc.cores = 1,
    verbose = FALSE
  )

  expect_equal(
    as.character(y$repeat_family),
    c("A", "B")
  )

  expect_equal(
    BiocGenerics::start(y),
    c(100L, 150L)
  )

  expect_equal(
    BiocGenerics::end(y),
    c(149L, 300L)
  )
})


test_that("original_id provides deterministic final tie-breaker", {

  ## Completely identical ranges and scores.
  ## Annotation appearing first receives original_id = 1 and wins.

  x <- make_test_repeats(
    start = c(100, 100),
    end = c(200, 200),
    score = c(2, 2),
    family = c("A", "B")
  )

  y <- resolve_repeat_overlaps(
    x,
    mc.cores = 1,
    verbose = FALSE
  )

  expect_length(y, 1)

  expect_equal(
    as.character(y$repeat_family),
    "A"
  )

  expect_equal(
    y$original_id,
    1L
  )
})


test_that("finite score wins over missing score", {

  x <- make_test_repeats(
    start = c(100, 100),
    end = c(200, 200),
    score = c(NA, 3),
    family = c("A", "B")
  )

  y <- resolve_repeat_overlaps(
    x,
    mc.cores = 1,
    verbose = FALSE
  )

  expect_length(y, 1)

  expect_equal(
    as.character(y$repeat_family),
    "B"
  )
})


test_that("resolved coverage equals union coverage of input", {

  x <- make_test_repeats(
    start = c(100, 150, 175, 400),
    end = c(300, 250, 225, 500),
    score = c(5, 3, 1, 2),
    family = c("A", "B", "C", "D")
  )

  y <- resolve_repeat_overlaps(
    x,
    mc.cores = 1,
    verbose = FALSE
  )

  input_union_bp <- sum(
    IRanges::width(
      IRanges::reduce(
        x,
        ignore.strand = TRUE
      )
    )
  )

  resolved_bp <- sum(
    IRanges::width(y)
  )

  expect_equal(
    resolved_bp,
    input_union_bp
  )
})


test_that("resolved annotations do not overlap", {

  x <- make_test_repeats(
    start = c(100, 150, 175, 400),
    end = c(300, 250, 225, 500),
    score = c(5, 3, 1, 2),
    family = c("A", "B", "C", "D")
  )

  y <- resolve_repeat_overlaps(
    x,
    mc.cores = 1,
    verbose = FALSE
  )

  reduced_y <- IRanges::reduce(
    y,
    ignore.strand = TRUE
  )

  expect_equal(
    sum(IRanges::width(y)),
    sum(IRanges::width(reduced_y))
  )
})


test_that("chromosomes are resolved independently", {

  x <- GenomicRanges::GRanges(
    seqnames = c(
      "Chr1", "Chr1",
      "Chr2", "Chr2"
    ),
    ranges = IRanges::IRanges(
      start = c(100, 150, 100, 150),
      end = c(200, 250, 200, 250)
    ),
    strand = "+",
    score = c(5, 2, 2, 5),
    repeat_family = c(
      "A", "B",
      "C", "D"
    )
  )

  y <- resolve_repeat_overlaps(
    x,
    mc.cores = 1,
    verbose = FALSE
  )

  diagnostics <-
    S4Vectors::metadata(y)$overlap_resolution_by_chromosome

  expect_equal(
    nrow(diagnostics),
    2
  )

  expect_setequal(
    diagnostics$chromosome,
    c("Chr1", "Chr2")
  )
})
