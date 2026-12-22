#' Compare competing parcels in the same structural model
#'
#' Fits one structural model several times, changing only the parcels, and lines
#' up the results. The usual comparison is heterogeneous against homogeneous
#' parcels, but any objects from [parcel_build()] for the same construct work,
#' such as balanced against random assignment.
#'
#' @section Reading the results:
#' **What can be tested.** Models built from different parcels analyze different
#' variables. They are not nested, and their chi-square, AIC, and BIC values are
#' not on a common scale, so there is no legitimate chi-square difference test
#' between them, and AIC and BIC are deliberately not reported. What *can* be
#' tested is whether a standardized path or an R-squared differs. Set `n_boot`
#' (1,000 or more for publication) to get a bootstrap confidence interval for each
#' difference from the first set of parcels.
#'
#' **What to expect.** A larger path does not identify the better parcels. In the
#' same data, both parcel types are made from the same items and so have about the
#' same total covariance with an outcome. Heterogeneous parcels correlate more
#' highly with each other, which gives higher loadings, reliability, and AVE.
#' Because a standardized path is corrected for unreliability, the homogeneous
#' path is then usually somewhat *larger*, though often with a larger standard
#' error. The two paths answer different questions: one concerns everything the
#' construct contains, the other only what its dimensions share.
#'
#' @param ... Two or more objects from [parcel_build()], ideally named, such as
#'   `Heterogeneous = het, Homogeneous = hom`. The first is the reference.
#' @param model The rest of your model in lavaan syntax. Refer to the construct by
#'   the `name` you gave it, and leave out its measurement line.
#' @param items Also fit the model with every item as a separate indicator of one
#'   factor (no parceling)?
#' @param n_boot Number of bootstrap samples. 0 (default) skips the bootstrap.
#' @param level Confidence level for the bootstrap intervals.
#' @param seed Random seed for the bootstrap.
#' @param lavaan_args Optional list of further arguments for [lavaan::sem()]. The
#'   default estimator is `"MLR"` (robust maximum likelihood), with
#'   full-information maximum likelihood when data are missing.
#'
#' @return An object of class `parcel_compare` with elements `paths`,
#'   `r_squared`, `measurement`, `fit`, `differences` (if bootstrapped), and
#'   `models` (the lavaan fits, which work with `summary()`).
#' @export
#' @examples
#' dims <- list(
#'   procedural    = paste0("pj", 1:6),
#'   distributive  = paste0("dj", 1:6),
#'   interpersonal = paste0("ij", 1:6)
#' )
#' het <- parcel_build(justice, dims, name = "fairness", type = "heterogeneous")
#' hom <- parcel_build(justice, dims, name = "fairness", type = "homogeneous")
#'
#' model <- "
#'   commitment =~ com1 + com2 + com3 + com4
#'   commitment ~ fairness + tenure
#' "
#' parcel_compare(Heterogeneous = het, Homogeneous = hom, model = model)
#'
#' \donttest{
#' # Test the differences (use 1,000 or more samples for publication)
#' parcel_compare(Heterogeneous = het, Homogeneous = hom, model = model,
#'                n_boot = 100, seed = 1)
#' }
parcel_compare <- function(..., model, items = FALSE, n_boot = 0, level = .95,
                           seed = NULL, lavaan_args = list()) {
  sets <- list(...)
  if (!length(sets)) stop("Supply objects from parcel_build().", call. = FALSE)
  for (s in sets) require_parcels(s, "...")
  if (missing(model)) stop("`model` is required.", call. = FALSE)
  names(sets) <- label_sets(sets)
  first <- sets[[1]]
  for (s in sets[-1]) {
    if (s$name != first$name || !setequal(s$allocation$item, first$allocation$item) ||
        !identical(s$data[first$allocation$item], first$data[first$allocation$item])) {
      stop("All parcels must be for the same construct `name`, items, and data.",
           call. = FALSE)
    }
  }
  model <- check_model(model, first$name)
  check_dots(lavaan_args)
  specs <- lapply(sets, function(s) {
    list(syntax = paste(model, s$syntax, sep = "\n"), data = s$data,
         indicators = s$parcels)
  })
  if (items) {
    i <- unlist(first$dims, use.names = FALSE)
    specs[["Items"]] <- list(
      syntax = paste(model, measurement_syntax(stats::setNames(list(i), first$name)),
                     sep = "\n"),
      data = first$data, indicators = i)
  }
  if (length(specs) < 2L) {
    stop("Supply at least two sets of parcels, or set items = TRUE.", call. = FALSE)
  }

  fits <- lapply(names(specs), function(s) {
    fit <- fit_sem(specs[[s]]$syntax, specs[[s]]$data, lavaan_args)
    if (!is_fit(fit)) {
      stop("The model could not be estimated for \"", s, "\": ", fit_problem(fit),
           call. = FALSE)
    }
    if (!is_proper(fit)) {
      warning("The solution for \"", s, "\" is improper (for example, a negative ",
              "variance). Interpret it with caution.", call. = FALSE)
    }
    fit
  })
  names(fits) <- names(specs)

  paths <- stack_results(fits, function(f) structural_paths(f, first$name))
  if (is.null(paths)) stop("`model` has no regression paths (~).", call. = FALSE)
  r2 <- stack_results(fits, function(f) {
    r <- r_squared(f)
    data.frame(outcome = names(r), r_squared = unname(r))
  })
  measurement <- do.call(rbind, lapply(names(fits), function(s) {
    l <- std_loadings(fits[[s]])[specs[[s]]$indicators]
    data.frame(approach = s, indicators = length(l), min_loading = min(l),
               mean_loading = mean(l), composite_reliability = composite_reliability(l),
               ave = ave(l))
  }))
  fit <- do.call(rbind, lapply(names(fits), function(s) {
    data.frame(approach = s, t(fit_indices(fits[[s]])))
  }))

  out <- list(paths = paths, r_squared = r2, measurement = measurement, fit = fit,
              models = fits, name = first$name, n = lavaan::lavInspect(fits[[1]], "nobs"),
              level = level, differences = NULL)
  if (n_boot > 0) {
    out <- c(out[names(out) != "differences"],
             boot_differences(specs, fits, n_boot, level, seed, lavaan_args,
                              rows = function(f) {
                               p <- structural_paths(f, first$name, se = FALSE)
                               r <- r_squared(f)
                               c(stats::setNames(p$std, p$path),
                                 stats::setNames(r, paste("R2:", names(r))))
                             }))
  }
  structure(out, class = "parcel_compare")
}

label_sets <- function(sets) {
  n <- names(sets)
  if (is.null(n)) n <- rep("", length(sets))
  auto <- vapply(sets, function(s) {
    if (s$type == "homogeneous") "Homogeneous" else {
      paste0(toupper(substr(s$type, 1, 1)), substring(s$type, 2), " (",
             gsub("_", " ", s$method), ")")
    }
  }, character(1))
  make.unique(ifelse(n == "", auto, n), sep = " ")
}

stack_results <- function(fits, f) {
  out <- do.call(rbind, lapply(names(fits), function(s) {
    d <- f(fits[[s]])
    if (nrow(d)) cbind(approach = s, d)
  }))
  rownames(out) <- NULL
  out
}

# Resample people, refit every model to the same resample, and summarize the
# difference between each model and the first. Item assignments are held fixed.
boot_differences <- function(specs, fits, n_boot, level, seed, lavaan_args, rows) {
  est <- lapply(fits, rows)
  if (interactive() && n_boot >= 200) {
    message("Bootstrapping ", n_boot, " samples. This can take a few minutes.")
  }
  n <- nrow(specs[[1]]$data)
  draws <- with_seed(seed, lapply(seq_len(n_boot), function(b) {
    i <- sample.int(n, replace = TRUE)
    one <- lapply(specs, function(s) {
      f <- fit_sem(s$syntax, s$data[i, , drop = FALSE], lavaan_args, quick = TRUE)
      if (is_proper(f)) rows(f) else NULL
    })
    if (any(vapply(one, is.null, logical(1)))) NULL else one
  }))
  draws <- Filter(Negate(is.null), draws)
  if (length(draws) < .9 * n_boot) {
    warning("Only ", length(draws), " of ", n_boot, " bootstrap samples gave a ",
            "proper solution for every model. Treat the intervals with caution.",
            call. = FALSE)
  }
  if (length(draws) < 20L) {
    stop("Too few usable bootstrap samples to form intervals.", call. = FALSE)
  }
  tail <- (1 - level) / 2
  diffs <- do.call(rbind, lapply(names(specs)[-1], function(s) {
    shared <- intersect(names(est[[1]]), names(est[[s]]))
    d <- vapply(draws, function(x) x[[s]][shared] - x[[1]][shared],
                numeric(length(shared)))
    d <- matrix(d, nrow = length(shared))
    ci <- apply(d, 1, stats::quantile, probs = c(tail, 1 - tail), names = FALSE)
    data.frame(comparison = paste(s, "-", names(specs)[1]), result = shared,
               difference = unname(est[[s]][shared] - est[[1]][shared]),
               lower = ci[1, ], upper = ci[2, ],
               differs = ci[1, ] > 0 | ci[2, ] < 0)
  }))
  rownames(diffs) <- NULL
  list(differences = diffs, n_boot = n_boot, n_boot_used = length(draws))
}

print_differences <- function(x) {
  cat("\nDifferences with ", round(100 * x$level), "% bootstrap intervals (",
      x$n_boot_used, " of ", x$n_boot, " samples used)\n", sep = "")
  d <- x$differences
  d$interval <- paste0("[", fmt(d$lower), ", ", fmt(d$upper), "]")
  d$excludes_zero <- ifelse(d$differs, "yes", "no")
  for (k in unique(d$comparison)) {
    cat("  ", k, "\n", sep = "")
    print_table(d[d$comparison == k,
                  c("result", "difference", "interval", "excludes_zero")])
  }
}

#' @export
print.parcel_compare <- function(x, ...) {
  cat("Comparing parcels for `", x$name, "` (n = ", x$n, ")\n", sep = "")
  cat("\nLatent variable quality\n")
  print_table(x$measurement)
  cat("\nStandardized paths (* = involves ", x$name, ")\n", sep = "")
  p <- x$paths
  p$path <- paste0(p$path, ifelse(p$focal, " *", ""))
  p <- p[order(match(p$path, unique(p$path))), c("path", "approach", "std", "se", "p")]
  p$p <- fmt_p(p$p)
  print_table(p)
  cat("\nR-squared\n")
  r <- x$r_squared
  print_table(r[order(match(r$outcome, unique(r$outcome))),
                c("outcome", "approach", "r_squared")])
  cat("\nModel fit (each model on its own; do not subtract chi-squares)\n")
  f <- x$fit
  f$df <- as.integer(f$df)
  f$p <- fmt_p(f$p)
  print_table(f)
  if (is.null(x$differences)) {
    cat("\nTo test the differences, add n_boot = 1000.\n")
  } else {
    print_differences(x)
  }
  cat("\nA larger path is not a reason to prefer one type; see ?parcel_compare.\n")
  invisible(x)
}

#' Plot a parcel comparison
#'
#' Draws the standardized paths that involve the parceled construct, with 95%
#' confidence intervals, for each set of parcels.
#'
#' @param x An object from [parcel_compare()].
#' @param ... Not used.
#' @return `x`, invisibly.
#' @export
plot.parcel_compare <- function(x, ...) {
  p <- x$paths[x$paths$focal, ]
  paths <- unique(p$path)
  sets <- unique(p$approach)
  y <- match(p$path, rev(paths)) * (length(sets) + 1) - match(p$approach, sets)
  lo <- p$std - 1.96 * p$se
  hi <- p$std + 1.96 * p$se
  colors <- c("#0B5394", "#C55A11", "#38761D", "#674EA7", "#444444")
  col <- colors[(match(p$approach, sets) - 1) %% 5 + 1]
  old <- graphics::par(mar = c(4.5, 1, 1, 1), no.readonly = FALSE)
  on.exit(graphics::par(old))
  span <- range(lo, hi, 0)
  graphics::plot(NA, xlim = span, ylim = c(min(y) - .8, max(y) + 1.2), yaxt = "n",
                 ylab = "", xlab = "Standardized path (95% CI)", bty = "n")
  graphics::abline(v = 0, col = "grey70")
  graphics::segments(lo, y, hi, y, col = col, lwd = 2)
  graphics::points(p$std, y, pch = 19, col = col, cex = 1.2)
  graphics::text(p$std, y, p$approach, pos = 3, col = col, cex = .85)
  for (q in seq_along(paths)) {
    graphics::text(span[1], max(y[p$path == paths[q]]) + .9, paths[q],
                   adj = 0, font = 2, cex = .95)
  }
  invisible(x)
}
