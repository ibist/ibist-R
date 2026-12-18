test_that("teaching datasets have expected dimensions", {
  data(depress, package = "ibist")
  data(fluorosis, package = "ibist")
  data(midbp, package = "ibist")
  data(mihdl, package = "ibist")
  data(nrs, package = "ibist")
  data(rds, package = "ibist")

  expect_equal(dim(depress), c(1730L, 8L))
  expect_false("IEStert" %in% names(depress))
  expect_equal(nrow(subset(depress, IESgrp != 1)), 1126L)
  expect_equal(dim(fluorosis), c(24L, 5L))
  expect_equal(dim(midbp), c(16L, 4L))
  expect_equal(dim(mihdl), c(24L, 4L))
  expect_equal(dim(nrs), c(91795L, 6L))
  expect_equal(dim(rds), c(16L, 4L))
  expect_equal(
    levels(rds$bwt),
    c("500-749g", "750-999g", "1000-1249g", "1250-1500g")
  )
})

test_that("aggregated count datasets have valid counts and exposure", {
  data(fluorosis, package = "ibist")
  data(midbp, package = "ibist")
  data(mihdl, package = "ibist")
  data(rds, package = "ibist")

  expect_true(all(fluorosis$count >= 0))
  expect_equal(sum(fluorosis$count), 308L)
  expect_true(all(midbp$cases >= 0))
  expect_true(all(midbp$pyears > 0))
  expect_equal(range(midbp$dbp), c(1L, 8L))
  expect_identical(levels(midbp$gender), c("Women", "Men"))
  expect_identical(levels(mihdl$gender), c("Women", "Men"))
  midbp_dbp8 <- subset(midbp, dbp == 8)
  rownames(midbp_dbp8) <- NULL
  expect_equal(
    midbp_dbp8,
    data.frame(
      dbp = c(8L, 8L),
      gender = factor(c("Women", "Men"), levels = levels(midbp$gender)),
      cases = c(40L, 193L),
      pyears = c(6687.3, 12965.7)
    )
  )
  expect_true(all(mihdl$cases >= 0))
  expect_true(all(mihdl$pyears > 0))
  expect_true(all(rds$count >= 0))
})
