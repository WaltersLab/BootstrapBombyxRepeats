make_pacbio_inventory_test_data <- function() {
  data.frame(
    read_row = 1:6,
    read_id = paste0("read", 1:6),
    chromosome = "Chr1",
    taxon = "mori",
    read_length = c(
      1000,
      2000,
      3000,
      4000,
      5000,
      6000
    ),
    stringsAsFactors = FALSE
  )
}

test_that("sample_pacbio_bp returns expected structure", {

  inventory <- make_pacbio_inventory_test_data()

  out <- sample_pacbio_bp(
    inventory,
    target_bp = 5000,
    seed = 123
  )

  expect_named(
    out,
    c(
      "read_rows",
      "target_bp",
      "sampled_bp",
      "n_reads"
    )
  )

  expect_type(
    out$read_rows,
    "integer"
  )

  expect_equal(
    out$target_bp,
    5000
  )

  expect_true(
    out$n_reads >= 1L
  )
})

test_that("sample_pacbio_bp reaches or exceeds the target", {

  inventory <- make_pacbio_inventory_test_data()

  out <- sample_pacbio_bp(
    inventory,
    target_bp = 7000,
    seed = 123
  )

  expect_gte(
    out$sampled_bp,
    7000
  )
})


test_that("sample_pacbio_bp stops at the first read crossing the target", {

  inventory <- make_pacbio_inventory_test_data()

  out <- sample_pacbio_bp(
    inventory,
    target_bp = 7000,
    seed = 123
  )

  selected_lengths <- inventory$read_length[
    match(
      out$read_rows,
      inventory$read_row
    )
  ]

  if (length(selected_lengths) > 1L) {

    expect_lt(
      sum(
        selected_lengths[
          -length(selected_lengths)
        ]
      ),
      out$target_bp
    )
  }
})

test_that("sample_pacbio_bp samples without replacement", {

  inventory <- make_pacbio_inventory_test_data()

  out <- sample_pacbio_bp(
    inventory,
    target_bp = 15000,
    seed = 123
  )

  expect_equal(
    length(out$read_rows),
    length(unique(out$read_rows))
  )
})


test_that("sample_pacbio_bp reports correct sampled bp and read count", {

  inventory <- make_pacbio_inventory_test_data()

  out <- sample_pacbio_bp(
    inventory,
    target_bp = 9000,
    seed = 321
  )

  selected_lengths <- inventory$read_length[
    match(
      out$read_rows,
      inventory$read_row
    )
  ]

  expect_equal(
    out$sampled_bp,
    sum(selected_lengths)
  )

  expect_equal(
    out$n_reads,
    length(out$read_rows)
  )
})


test_that("sample_pacbio_bp is reproducible with a fixed seed", {

  inventory <- make_pacbio_inventory_test_data()

  out1 <- sample_pacbio_bp(
    inventory,
    target_bp = 8000,
    seed = 999
  )

  out2 <- sample_pacbio_bp(
    inventory,
    target_bp = 8000,
    seed = 999
  )

  expect_equal(
    out1$read_rows,
    out2$read_rows
  )

  expect_equal(
    out1$sampled_bp,
    out2$sampled_bp
  )
})

test_that("sample_pacbio_bp requires one taxon", {

  inventory <- make_pacbio_inventory_test_data()

  inventory$taxon[1] <- "mandarina"

  expect_error(
    sample_pacbio_bp(
      inventory,
      target_bp = 5000
    ),
    "exactly one taxon"
  )
})


test_that("sample_pacbio_bp requires one chromosome", {

  inventory <- make_pacbio_inventory_test_data()

  inventory$chromosome[1] <- "W"

  expect_error(
    sample_pacbio_bp(
      inventory,
      target_bp = 5000
    ),
    "exactly one chromosome"
  )
})

test_that("sample_pacbio_bp rejects targets above available sequence", {

  inventory <- make_pacbio_inventory_test_data()

  expect_error(
    sample_pacbio_bp(
      inventory,
      target_bp = 50000
    ),
    "exceeds the total available sequence length"
  )
})


test_that("sample_pacbio_bp rejects invalid targets", {

  inventory <- make_pacbio_inventory_test_data()

  expect_error(
    sample_pacbio_bp(
      inventory,
      target_bp = 0
    ),
    "single positive finite numeric value"
  )

  expect_error(
    sample_pacbio_bp(
      inventory,
      target_bp = -100
    ),
    "single positive finite numeric value"
  )

  expect_error(
    sample_pacbio_bp(
      inventory,
      target_bp = NA_real_
    ),
    "single positive finite numeric value"
  )
})


test_that("sample_pacbio_bp rejects invalid read lengths", {

  inventory <- make_pacbio_inventory_test_data()

  bad <- inventory
  bad$read_length <- as.character(
    bad$read_length
  )

  expect_error(
    sample_pacbio_bp(
      bad,
      target_bp = 5000
    ),
    "must be numeric"
  )

  bad <- inventory
  bad$read_length[1] <- 0

  expect_error(
    sample_pacbio_bp(
      bad,
      target_bp = 5000
    ),
    "must contain positive values"
  )

  bad <- inventory
  bad$read_length[1] <- NA_real_

  expect_error(
    sample_pacbio_bp(
      bad,
      target_bp = 5000
    ),
    "finite, non-missing values"
  )
})


test_that("sample_pacbio_bp rejects duplicate read_row values", {

  inventory <- make_pacbio_inventory_test_data()

  inventory$read_row[2] <-
    inventory$read_row[1]

  expect_error(
    sample_pacbio_bp(
      inventory,
      target_bp = 5000
    ),
    "must contain unique values"
  )
})



test_that("sample_pacbio_bp rejects empty inventories", {

  inventory <- make_pacbio_inventory_test_data()

  inventory <- inventory[
    FALSE,
    ,
    drop = FALSE
  ]

  expect_error(
    sample_pacbio_bp(
      inventory,
      target_bp = 5000
    ),
    "contains no reads"
  )
})


test_that("sample_pacbio_bp returns all reads when target equals available bp", {

  inventory <- make_pacbio_inventory_test_data()

  total_bp <- sum(
    inventory$read_length
  )

  out <- sample_pacbio_bp(
    inventory,
    target_bp = total_bp,
    seed = 123
  )

  expect_equal(
    sort(out$read_rows),
    sort(inventory$read_row)
  )

  expect_equal(
    out$sampled_bp,
    total_bp
  )

  expect_equal(
    out$n_reads,
    nrow(inventory)
  )
})




