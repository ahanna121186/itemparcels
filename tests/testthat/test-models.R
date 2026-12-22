test_that("the published population example is reproduced (Figure 6)", {
  fit_pop <- function(rxx, rxy) {
    s <- matrix(rxx, 4, 4)
    s[4, ] <- s[, 4] <- rxy
    diag(s) <- 1
    colnames(s) <- c("p1", "p2", "p3", "y")
    f <- lavaan::sem("x =~ p1 + p2 + p3 \n y ~ x", exact_data(s))
    c(mean(itemparcels:::std_loadings(f)), itemparcels:::structural_paths(f, "x")$std,
      1 - itemparcels:::r_squared(f)[["y"]])
  }
  expect_equal(fit_pop(.36, .18), c(.60, .30, .91), tolerance = 1e-3)
  expect_equal(fit_pop(.52, .30), c(sqrt(.52), .30 / sqrt(.52), 1 - .09 / .52),
               tolerance = 1e-3)
})

test_that("both parcel types and the dimension model match hand-derived values", {
  a <- .6; b <- .4; g <- .3; s <- .1
  d <- exact_data(population(a, b, g, s))
  i <- list(A = paste0("a", 1:3), B = paste0("b", 1:3), C = paste0("c", 1:3))
  hom <- parcel_build(d, i, name = "x", type = "homogeneous")
  het <- suppressWarnings(parcel_build(d, i, name = "x", type = "heterogeneous"))
  cmp <- parcel_compare(Het = het, Hom = hom, model = "y ~ x")
  expected_het <- (a * g + b * s) / sqrt(a^2 + b^2 / 3)
  expected_hom <- (a * g + b * s) / a
  expect_equal(cmp$paths$std, c(expected_het, expected_hom), tolerance = 1e-3)
  # With equal dimensions, separate dimensions explain what heterogeneous does
  dm <- parcel_dimensions(het, "y ~ x")
  expect_equal(dm$r_squared$dimensions, expected_het^2, tolerance = 1e-3)
  expect_equal(dm$r_squared$parcels, expected_het^2, tolerance = 1e-3)
})

test_that("screening finds the planted problem and the right structure", {
  s <- parcel_screen(justice, dims)
  expect_equal(s$residuals$item1, "pj2")
  expect_equal(s$residuals$item2, "pj5")
  expect_equal(s$together, list(c("pj2", "pj5")))
  expect_equal(s$dimensions$parallel, rep(1, 3))
  expect_equal(s$overall$parallel, 3)
  expect_equal(colnames(s$overall$efa_pattern), names(dims))
  expect_output(print(s), "pj2 with pj5")
  r <- justice
  r$pj1 <- 8 - r$pj1
  expect_match(paste(parcel_screen(r, dims)$flags, collapse = " "), "reverse-score")
  expect_s3_class(parcel_screen(justice, dims$procedural[1:3]), "parcel_screen")
})

test_that("screening computes standard statistics correctly", {
  s <- parcel_screen(justice, dims$procedural)
  x <- justice[dims$procedural]
  total <- rowSums(x)
  expect_equal(s$dimensions$alpha,
               6 / 5 * (1 - sum(sapply(x, var)) / var(total)))
  expect_equal(s$items$item_rest[1], cor(x$pj1, total - x$pj1))
})

test_that("parcel_check is honest about three parcels", {
  k <- parcel_check(build())
  expect_true(is.na(k$fit[["cfi"]]))
  expect_output(print(k), "cannot be tested with three parcels")
  l <- k$parcels$loading
  expect_equal(k$reliability[["ave"]], mean(l^2))
  k4 <- suppressWarnings(parcel_check(build(n_parcels = 4)))
  expect_equal(k4$fit[["df"]], 2)
  k2 <- suppressWarnings(parcel_check(build(n_parcels = 2)))
  expect_output(print(k2), "Two parcels")
})

test_that("comparison matches a direct lavaan fit", {
  het <- build()
  cmp <- parcel_compare(Het = het, Hom = build("homogeneous"), model = model)
  f <- lavaan::sem(paste(model, het$syntax, sep = "\n"), het$data, estimator = "MLR")
  s <- lavaan::standardizedSolution(f)
  s <- s[s$op == "~", ]
  expect_equal(cmp$paths$std[cmp$paths$approach == "Het"], s$est.std, tolerance = 1e-6)
  expect_equal(cmp$paths$se[cmp$paths$approach == "Het"], s$se, tolerance = 1e-6)
  expect_output(print(cmp), "Standardized paths")
  pdf(NULL)
  on.exit(dev.off())
  expect_silent(plot(cmp))
})

test_that("bootstrap differences are repeatable and centered on the estimate", {
  run <- function() parcel_compare(build(), build("homogeneous"), model = model,
                                   n_boot = 25, seed = 3)
  a <- run()
  expect_equal(a$differences, run()$differences)
  d <- a$differences[1, ]
  expect_equal(d$difference, diff(a$paths$std[a$paths$path == d$result]))
  expect_true(d$lower < d$difference && d$difference < d$upper)
})

test_that("comparison rejects misuse", {
  het <- build()
  expect_error(parcel_compare(het, model = model), "at least two")
  expect_error(parcel_compare(het, het, model = "commitment ~ x"), "never mentions")
  expect_error(parcel_compare(het, het, model = "fairness =~ pj1\ntenure ~ fairness"),
               "measurement line")
  other <- parcel_build(justice[1:300, ], dims, name = "fairness", type = "homogeneous")
  expect_error(parcel_compare(het, other, model = model), "same construct")
  expect_error(parcel_compare(het, het, model = model, lavaan_args = list(group = "g")),
               "Not supported")
})

test_that("the construct can be an outcome or a mediator", {
  m <- "help =~ help1 + help2 + help3 \n fairness ~ tenure \n help ~ fairness + tenure"
  cmp <- parcel_compare(build(), build("homogeneous"), model = m)
  expect_true(all(c("fairness ~ tenure", "help ~ fairness") %in% cmp$paths$path))
  expect_equal(parcel_dimensions(build(), m)$r_squared$outcome, "help")
  expect_error(parcel_dimensions(build(), "fairness ~ tenure"), "does not predict")
})

test_that("the dimension model matches a direct lavaan fit", {
  m <- "commitment =~ com1 + com2 + com3 + com4 \n com1 ~~ com2
        help =~ 1*help1 + a*help2 + a*help3
        commitment ~ fairness + tenure \n help ~ commitment + fairness"
  r <- parcel_dimensions(build(), m)
  d <- paste(names(dims), "=~", sapply(dims, paste, collapse = "+"), collapse = "\n")
  f <- lavaan::sem(paste(d, "\n commitment =~ com1 + com2 + com3 + com4 \n com1 ~~ com2
    commitment ~ tenure + procedural + distributive + interpersonal"), justice)
  expect_equal(r$r_squared$dimensions[1], lavaan::lavInspect(f, "r2")[["commitment"]],
               tolerance = 1e-4)
  f <- lavaan::sem(paste(d, "\n commitment =~ com1 + com2 + com3 + com4 \n com1 ~~ com2
    help =~ 1*help1 + a*help2 + a*help3
    help ~ commitment + procedural + distributive + interpersonal"), justice)
  expect_equal(r$r_squared$dimensions[2], lavaan::lavInspect(f, "r2")[["help"]],
               tolerance = 1e-4)
})

test_that("variability respects the design", {
  p <- build(together = list(c("pj2", "pj5")))
  v <- parcel_variability(p, model, n_alloc = 8, seed = 1)
  expect_equal(v$n_distinct, 8)
  expect_equal(v$summary$yours, v$original$std)
  for (s in itemparcels:::draw_allocations(p, 3, 5)) {
    expect_equal(unname(s["pj2"]), unname(s["pj5"]))
    expect_true(all(table(s, itemparcels:::dim_of(dims)[names(s)]) == 2))
  }
  expect_error(parcel_variability(build("homogeneous"), model), "fixed by the dimensions")
  # Six items in three pairs: exactly 15 distinct assignments exist
  u <- parcel_build(justice, dims$procedural, name = "pj")
  expect_length(itemparcels:::with_seed(1, itemparcels:::draw_allocations(u, 3, 100)), 15)
})

test_that("missing data run through the whole workflow", {
  d <- justice
  set.seed(4)
  for (i in c(unlist(dims), "com1")) d[sample(450, 9), i] <- NA
  s <- parcel_screen(d, dims)
  het <- parcel_build(d, dims, name = "fairness", type = "heterogeneous", min_valid = .5)
  hom <- parcel_build(d, dims, name = "fairness", type = "homogeneous", min_valid = .5)
  cmp <- parcel_compare(het, hom, model = model)
  expect_equal(cmp$n, 450)
})

test_that("the report includes the key facts and leaves theory to the author", {
  p <- build()
  r <- paste(parcel_report(p, parcel_screen(justice, dims),
                           parcel_compare(p, build("homogeneous"), model = model),
                           parcel_dimensions(p, model),
                           parcel_variability(p, model, n_alloc = 3, seed = 1)),
             collapse = " ")
  expect_match(r, "18 items into 3 heterogeneous")
  expect_match(r, "\\[theoretical reason")
  expect_no_match(r, "[0-9]\\.[0-9]{4,}")
  expect_error(parcel_report(p, 1), "must come from")
})

test_that("screening names the reversed items, not the whole scale", {
  r <- justice
  r[c("pj1", "pj4")] <- 8 - r[c("pj1", "pj4")]
  f <- grep("reverse-score", parcel_screen(r, dims$procedural)$flags, value = TRUE)
  expect_match(f, "pj1, pj4\\.$")
})

test_that("a fixed assignment is explained", {
  p <- suppressWarnings(parcel_build(
    justice, dims$procedural[1:5], name = "pj",
    together = list(c("pj1", "pj2"), c("pj3", "pj4"))))
  expect_error(parcel_variability(p, "tenure ~ pj", n_alloc = 5),
               "Only one item assignment")
})

test_that("results hold on a real data set", {
  h <- lavaan::HolzingerSwineford1939
  d <- list(visual = c("x1", "x2", "x3"), textual = c("x4", "x5", "x6"),
            speed = c("x7", "x8", "x9"))
  het <- parcel_build(h, d, name = "ability", type = "heterogeneous")
  hom <- parcel_build(h, d, name = "ability", type = "homogeneous")
  cmp <- parcel_compare(het, hom, model = "grade ~ ability + ageyr")
  expect_gt(cmp$measurement$ave[1], cmp$measurement$ave[2])
})
