test_that("heterogeneous parcels mix every dimension evenly", {
  p <- build()
  expect_s3_class(p, "item_parcels")
  expect_true(all(table(p$allocation$parcel, p$allocation$dimension) == 2))
  expect_setequal(p$allocation$item, unlist(dims))
  m <- tapply(p$allocation$loading, p$allocation$parcel, mean)
  expect_lt(diff(range(m)), .03)
})

test_that("homogeneous parcels hold one dimension each", {
  p <- build("homogeneous")
  expect_equal(p$parcels, paste0("fairness_", names(dims)))
  expect_equal(p$data$fairness_distributive, rowMeans(justice[dims$distributive]))
  expect_error(build("homogeneous", n_parcels = 4), "one parcel per dimension")
})

test_that("a multidimensional construct requires a deliberate choice of type", {
  expect_error(parcel_build(justice, dims, name = "fairness"), "choose a `type`")
  expect_error(parcel_build(justice, dims$procedural, name = "x", type = "homogeneous"),
               "two or more dimensions")
})

test_that("balanced assignment follows the published pattern", {
  # Highest three anchor P1-P3; the next three are added in inverted order.
  expect_equal(itemparcels:::snake(9, 3), c(1, 2, 3, 3, 2, 1, 1, 2, 3))
  p <- parcel_build(justice, dims$procedural, name = "pj")
  rank <- rank(-p$allocation$loading)
  expect_true(all(tapply(rank, p$allocation$parcel, sum) == 7)) # 1+6, 2+5, 3+4
})

test_that("random assignment is repeatable and leaves the user's RNG alone", {
  a <- build(method = "random", seed = 5)
  set.seed(1)
  before <- .Random.seed
  b <- build(method = "random", seed = 5)
  expect_identical(before, .Random.seed)
  expect_identical(a$allocation, b$allocation)
  expect_false(identical(a$slot, build(method = "random", seed = 6)$slot))
  expect_true(all(table(a$allocation$parcel, a$allocation$dimension) == 2))
})

test_that("items kept together share a parcel and balance is preserved", {
  groups <- list(c("pj1", "pj2"), c("dj1", "ij4"))
  for (method in c("balanced", "random")) {
    p <- build(method = method, together = groups, seed = 2)
    for (g in groups) expect_length(unique(p$slot[g]), 1)
    expect_true(all(table(p$allocation$parcel, p$allocation$dimension) == 2))
  }
  expect_error(build(together = list(c("pj1", "pj2", "pj3"))), "cannot share")
  expect_error(build("homogeneous", together = list(c("pj1", "dj1"))),
               "cannot cross dimensions")
  expect_error(build(together = list(c("pj1", "zzz"))), "not in `items`")
})

test_that("correlated uniqueness finds the planted pair", {
  p <- build(method = "correlated_uniqueness")
  expect_equal(unname(p$slot["pj2"]), unname(p$slot["pj5"]))
  expect_equal(sort(p$together[[1]]), c("pj2", "pj5"))
})

test_that("manual assignment is respected and validated", {
  alloc <- list(c("pj1", "pj2"), c("pj3", "pj4"), c("pj5", "pj6"))
  p <- parcel_build(justice, dims$procedural, name = "pj", method = "manual",
                    allocation = alloc)
  expect_equal(p$data$pj_p2, rowMeans(justice[c("pj3", "pj4")]))
  expect_error(suppressWarnings(
    parcel_build(justice, dims$procedural, name = "pj", method = "manual",
                 allocation = alloc[1:2])), "every item exactly once")
})

test_that("uneven and large designs work", {
  expect_warning(p <- parcel_build(justice, dims$procedural[1:5], name = "x"),
                 "single item")
  expect_equal(sort(as.integer(table(p$allocation$parcel))), c(1, 2, 2))
  d <- list(a = dims[[1]][1:4], b = dims[[2]][1:4], c = dims[[3]][1:4])
  p <- parcel_build(justice, d, name = "x", type = "heterogeneous")
  expect_true(all(table(p$allocation$parcel) == 4)) # extras are spread out
  p <- parcel_build(justice, unlist(dims, use.names = FALSE), name = "x",
                    n_parcels = 6)
  expect_true(all(table(p$allocation$parcel) == 3))
  short <- dims
  short$procedural <- short$procedural[1:2]
  expect_warning(parcel_build(justice, short, name = "x", type = "heterogeneous"),
                 "procedural")
  expect_warning(parcel_build(justice, dims[1:2], name = "x", type = "homogeneous"),
                 "not identified")
})

test_that("missing data and sum scores are handled", {
  d <- justice
  d$pj1[1] <- NA
  d[2, dims$procedural] <- NA
  p <- parcel_build(d, dims, name = "f", type = "homogeneous")
  expect_equal(which(is.na(p$data$f_procedural)), 1:2)
  p <- parcel_build(d, dims, name = "f", type = "homogeneous", min_valid = .5,
                    score = "sum")
  expect_equal(which(is.na(p$data$f_procedural)), 2)
  expect_equal(p$data$f_procedural[1], 6 * mean(unlist(d[1, dims$procedural[-1]])))
})

test_that("bad input gets a helpful message", {
  r <- justice
  r$pj3 <- 8 - r$pj3
  expect_error(parcel_build(r, dims, name = "f", type = "homogeneous"), "pj3.*Reverse")
  expect_error(parcel_build(justice, c("pj1", "nope"), name = "f"), "nope")
  expect_error(parcel_build(justice, dims, name = "my name", type = "homogeneous"),
               "valid R name")
  r$pj3 <- factor(r$pj3)
  expect_error(parcel_build(r, dims, name = "f", type = "homogeneous"), "not numeric")
  r$pj3 <- 4
  expect_error(parcel_build(r, dims, name = "f", type = "homogeneous"), "does not vary")
})

test_that("SPSS-style labelled columns are accepted", {
  d <- justice
  d$pj1 <- structure(d$pj1, labels = c(low = 1, high = 7),
                     class = c("haven_labelled", "vctrs_vctr", "double"))
  p <- parcel_build(d, dims, name = "fairness", type = "heterogeneous")
  expect_equal(p$data[p$parcels], build()$data[p$parcels])
})
