test_that("read_repeatmasker_gff parses RepeatMasker GFF correctly", {

  gff_text <- paste(
    "Chr1\tRepeatMasker\tdispersed_repeat\t100\t200\t2.6\t+\t.\tID=1;Target \"Motif:family_A\" 1 101",
    "Chr1\tRepeatMasker\tdispersed_repeat\t300\t350\t.\t-\t.\tID=2;Target \"Motif:family_B\" 1 51",
    sep = "\n"
  )

  tmp <- tempfile(fileext = ".gff")
  writeLines(gff_text, tmp)

  x <- read_repeatmasker_gff(tmp)

  expect_s4_class(x, "GRanges")
  expect_length(x, 2)

  expect_equal(as.character(GenomeInfoDb::seqnames(x)),
               c("Chr1", "Chr1"))

  expect_equal(BiocGenerics::start(x), c(100L, 300L))
  expect_equal(BiocGenerics::end(x), c(200L, 350L))

  expect_equal(as.character(GenomicRanges::strand(x)),
               c("+", "-"))

  expect_equal(
    as.character(S4Vectors::mcols(x)$repeat_family),
    c("family_A", "family_B")
  )

  expect_equal(
    S4Vectors::mcols(x)$score[1],
    2.6
  )

  expect_true(
    is.na(S4Vectors::mcols(x)$score[2])
  )
})


test_that("read_repeatmasker_gff rejects missing Motif fields", {

  gff_text <-
    "Chr1\tRepeatMasker\tdispersed_repeat\t100\t200\t2.6\t+\t.\tID=1"

  tmp <- tempfile(fileext = ".gff")
  writeLines(gff_text, tmp)

  expect_error(
    read_repeatmasker_gff(tmp),
    "Motif"
  )
})


test_that("read_repeatmasker_gff rejects nonexistent files", {

  expect_error(
    read_repeatmasker_gff("definitely_not_a_real_file.gff"),
    "does not exist"
  )
})
