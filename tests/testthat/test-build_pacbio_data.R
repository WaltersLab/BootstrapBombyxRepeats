make_pacbio_test_data <- function() {

  inventory <- data.frame(
    readID = c(
      "read1", "read2", "read3",
      "read1", "read4"
    ),
    chromosome = c(
      "Chr1", "Chr1", "W",
      "Chr1", "W"
    ),
    taxon = c(
      "mori", "mori", "mori",
      "mandarina", "mandarina"
    ),
    read_length = c(
      10000, 12000, 15000,
      11000, 14000
    ),
    stringsAsFactors = FALSE
  )

  incidence <- data.frame(
    readID = c(
      "read1", "read1", "read2",
      "read3", "read1", "read4"
    ),
    family = c(
      "A", "B", "A",
      "C", "A", "D"
    ),
    chromosome = c(
      "Chr1", "Chr1", "Chr1",
      "W", "Chr1", "W"
    ),
    taxon = c(
      "mori", "mori", "mori",
      "mori", "mandarina", "mandarina"
    ),
    stringsAsFactors = FALSE
  )

  list(
    inventory = inventory,
    incidence = incidence
  )
}



test_that("build_pacbio_data returns expected object structure", {

  x <- make_pacbio_test_data()

  out <- build_pacbio_data(
    x$inventory,
    x$incidence
  )

  expect_s3_class(out, "pacbio_data")

  expect_named(
    out,
    c(
      "inventory",
      "incidence",
      "group_summary"
    )
  )

  expect_named(
    out$inventory,
    c(
      "read_row",
      "read_id",
      "chromosome",
      "taxon",
      "read_length"
    )
  )

  expect_named(
    out$incidence,
    c(
      "read_row",
      "repeat_family"
    )
  )
})

test_that("read identifiers may repeat across taxa", {

  x <- make_pacbio_test_data()

  expect_no_error(
    out <- build_pacbio_data(
      x$inventory,
      x$incidence
    )
  )

  repeated_read <- out$inventory[
    out$inventory$read_id == "read1",
    ,
    drop = FALSE
  ]

  expect_equal(
    sort(repeated_read$taxon),
    c("mandarina", "mori")
  )
})

test_that("duplicate read identifiers within a taxon are rejected", {

  x <- make_pacbio_test_data()

  x$inventory <- rbind(
    x$inventory,
    x$inventory[1, ]
  )

  expect_error(
    build_pacbio_data(
      x$inventory,
      x$incidence
    ),
    "duplicate reads within taxon"
  )
})

test_that("reads without detected repeats remain in the inventory", {

  x <- make_pacbio_test_data()

  x$inventory <- rbind(
    x$inventory,
    data.frame(
      readID = "read_no_repeat",
      chromosome = "Chr1",
      taxon = "mori",
      read_length = 13000,
      stringsAsFactors = FALSE
    )
  )

  out <- build_pacbio_data(
    x$inventory,
    x$incidence
  )

  expect_true(
    "read_no_repeat" %in%
      out$inventory$read_id
  )

  read_row <- out$inventory$read_row[
    out$inventory$read_id == "read_no_repeat"
  ]

  expect_false(
    read_row %in%
      out$incidence$read_row
  )
})


test_that("duplicate read-family incidences are collapsed", {

  x <- make_pacbio_test_data()

  duplicate_row <- x$incidence[
    1,
    ,
    drop = FALSE
  ]

  x$incidence <- rbind(
    x$incidence,
    duplicate_row
  )

  out <- build_pacbio_data(
    x$inventory,
    x$incidence
  )

  read_row <- out$inventory$read_row[
    out$inventory$read_id == "read1" &
      out$inventory$taxon == "mori"
  ]

  n_A <- sum(
    out$incidence$read_row == read_row &
      out$incidence$repeat_family == "A"
  )

  expect_equal(n_A, 1L)
})


test_that("incidence reads must exist in inventory", {

  x <- make_pacbio_test_data()

  x$incidence$readID[1] <- "unknown_read"

  expect_error(
    build_pacbio_data(
      x$inventory,
      x$incidence
    ),
    "reads not present in inventory"
  )
})


test_that("chromosome assignments must agree between inventory and incidence", {

  x <- make_pacbio_test_data()

  x$incidence$chromosome[1] <- "Chr99"

  expect_error(
    build_pacbio_data(
      x$inventory,
      x$incidence
    ),
    "Chromosome assignments disagree"
  )
})



test_that("taxon assignments must correspond to inventory records", {

  x <- make_pacbio_test_data()

  x$incidence$taxon[
    x$incidence$readID == "read2"
  ] <- "mandarina"

  expect_error(
    build_pacbio_data(
      x$inventory,
      x$incidence
    ),
    "reads not present in inventory"
  )
})


test_that("read lengths must be positive numeric values", {

  x <- make_pacbio_test_data()

  x_bad <- x
  x_bad$inventory$read_length <-
    as.character(x_bad$inventory$read_length)

  expect_error(
    build_pacbio_data(
      x_bad$inventory,
      x_bad$incidence
    ),
    "read lengths must be numeric"
  )

  x_bad <- x
  x_bad$inventory$read_length[1] <- 0

  expect_error(
    build_pacbio_data(
      x_bad$inventory,
      x_bad$incidence
    ),
    "read lengths must be positive"
  )

  x_bad <- x
  x_bad$inventory$read_length[1] <- NA_real_

  expect_error(
    build_pacbio_data(
      x_bad$inventory,
      x_bad$incidence
    ),
    "finite and non-missing"
  )
})

test_that("group_summary contains correct read and repeat statistics", {

  x <- make_pacbio_test_data()

  out <- build_pacbio_data(
    x$inventory,
    x$incidence
  )

  mori_chr1 <- out$group_summary[
    out$group_summary$taxon == "mori" &
      out$group_summary$chromosome == "Chr1",
    ,
    drop = FALSE
  ]

  expect_equal(
    mori_chr1$n_reads,
    2L
  )

  expect_equal(
    mori_chr1$total_bp,
    22000
  )

  expect_equal(
    mori_chr1$n_repeat_positive_reads,
    2L
  )

  expect_equal(
    mori_chr1$fraction_repeat_positive_reads,
    1
  )

  expect_equal(
    mori_chr1$n_families,
    2L
  )
})

test_that("group_summary counts repeat-negative reads correctly", {

  x <- make_pacbio_test_data()

  x$inventory <- rbind(
    x$inventory,
    data.frame(
      readID = "read5",
      chromosome = "Chr1",
      taxon = "mori",
      read_length = 8000,
      stringsAsFactors = FALSE
    )
  )

  out <- build_pacbio_data(
    x$inventory,
    x$incidence
  )

  mori_chr1 <- out$group_summary[
    out$group_summary$taxon == "mori" &
      out$group_summary$chromosome == "Chr1",
    ,
    drop = FALSE
  ]

  expect_equal(
    mori_chr1$n_reads,
    3L
  )

  expect_equal(
    mori_chr1$total_bp,
    30000
  )

  expect_equal(
    mori_chr1$n_repeat_positive_reads,
    2L
  )

  expect_equal(
    mori_chr1$fraction_repeat_positive_reads,
    2 / 3
  )

  expect_equal(
    mori_chr1$n_families,
    2L
  )
})

test_that("build_pacbio_data supports custom input column names", {

  x <- make_pacbio_test_data()

  names(x$inventory) <- c(
    "id",
    "chr",
    "species",
    "length_bp"
  )

  names(x$incidence) <- c(
    "id",
    "repeat",
    "chr",
    "species"
  )

  out <- build_pacbio_data(
    x$inventory,
    x$incidence,
    read_col = "id",
    chromosome_col = "chr",
    taxon_col = "species",
    length_col = "length_bp",
    family_col = "repeat"
  )

  expect_s3_class(
    out,
    "pacbio_data"
  )

  expect_named(
    out$inventory,
    c(
      "read_row",
      "read_id",
      "chromosome",
      "taxon",
      "read_length"
    )
  )

  expect_named(
    out$incidence,
    c(
      "read_row",
      "repeat_family"
    )
  )
})


test_that("build_pacbio_data rejects missing required columns", {

  x <- make_pacbio_test_data()

  x$inventory$read_length <- NULL

  expect_error(
    build_pacbio_data(
      x$inventory,
      x$incidence
    ),
    "inventory is missing required columns"
  )

  x <- make_pacbio_test_data()

  x$incidence$family <- NULL

  expect_error(
    build_pacbio_data(
      x$inventory,
      x$incidence
    ),
    "incidence is missing required columns"
  )
})

