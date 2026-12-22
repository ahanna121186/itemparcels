#' Do results depend on which items went into which parcel?
#'
#' Rebuilds the parcels many times with different random item assignments, refits
#' your model each time, and summarizes how much the results move. This is
#' parcel-allocation variability (Sterba & MacCallum, 2010).
#'
#' @details
#' Assignments follow the rules of the original parcels: the same number and size
#' of parcels, every dimension spread across heterogeneous parcels, and any
#' `together` groups kept intact. Each distinct assignment is used once. Small
#' item sets have few distinct assignments, in which case fewer than `n_alloc`
#' are returned.
#'
#' For each path, `ratio` is the standard deviation across assignments divided by
#' the average standard error. It expresses variability due to item assignment
#' relative to ordinary sampling variability: values near 0 mean assignment
#' hardly matters, and values near 1 mean it matters as much as drawing a new
#' sample.
#'
#' Homogeneous parcels are fixed by the dimensions, so there is no assignment to
#' vary and the function stops with a message.
#'
#' To pool estimates across assignments into one set of results, see
#' `poolMAlloc()` and `parcelAllocation()` in the 'semTools' package.
#'
#' @param parcels An object from [parcel_build()].
#' @inheritParams parcel_compare
#' @param n_alloc Number of random assignments to try.
#' @param alpha Significance level used when counting significant results.
#'
#' @return An object of class `parcel_variability` with elements `summary`,
#'   `fit`, `results` (every path from every assignment), `original`, and counts
#'   of the assignments requested, distinct, and usable.
#' @references
#' Sterba, S. K., & MacCallum, R. C. (2010). Variability in parameter estimates
#' and model fit across repeated allocations of items to parcels. *Multivariate
#' Behavioral Research, 45*, 322-358. \doi{10.1080/00273171003680302}
#' @export
#' @examples
#' p <- parcel_build(justice, paste0("pj", 1:6), name = "procedural")
#' model <- "
#'   commitment =~ com1 + com2 + com3 + com4
#'   commitment ~ procedural
#' "
#' v <- parcel_variability(p, model, n_alloc = 10, seed = 1)
#' v
#' plot(v)
parcel_variability <- function(parcels, model, n_alloc = 100, alpha = .05,
                               seed = NULL, lavaan_args = list()) {
  require_parcels(parcels)
  if (parcels$type == "homogeneous") {
    stop("Homogeneous parcels are fixed by the dimensions, so there are no ",
         "alternative assignments to try.\nTo test sensitivity to parcel type, ",
         "use parcel_compare().", call. = FALSE)
  }
  model <- check_model(model, parcels$name)
  check_dots(lavaan_args)
  syntax <- paste(model, parcels$syntax, sep = "\n")
  original <- fit_sem(syntax, parcels$data, lavaan_args)
  if (!is_fit(original)) {
    stop("The model could not be estimated with your parcels: ",
         fit_problem(original), call. = FALSE)
  }
  n <- length(parcels$parcels)
  slots <- with_seed(seed, draw_allocations(parcels, n, n_alloc))
  if (length(slots) < 2L) {
    stop("Only one item assignment is possible with this many items, parcels, and ",
         "`together` groups, so there is nothing to vary.", call. = FALSE)
  }
  base <- parcels$data[setdiff(names(parcels$data), parcels$parcels)]
  runs <- lapply(slots, function(s) {
    p <- new_parcels(base, parcels$dims, s, parcels$parcels, name = parcels$name,
                     type = parcels$type, score = parcels$score,
                     min_valid = parcels$min_valid, loadings = parcels$loadings)
    f <- fit_sem(syntax, p$data, lavaan_args)
    if (!is_proper(f)) return(NULL)
    list(paths = structural_paths(f, parcels$name), fit = fit_indices(f))
  })
  ok <- Filter(Negate(is.null), runs)
  if (length(ok) < 2L) {
    stop("Fewer than two assignments gave a usable solution.", call. = FALSE)
  }
  results <- do.call(rbind, lapply(seq_along(ok), function(i) {
    cbind(allocation = i, ok[[i]]$paths)
  }))
  orig <- structural_paths(original, parcels$name)
  summary <- do.call(rbind, lapply(orig$path, function(k) {
    r <- results[results$path == k, ]
    o <- orig[orig$path == k, ]
    data.frame(path = k, focal = o$focal, yours = o$std, mean = mean(r$std),
               sd = stats::sd(r$std), min = min(r$std), max = max(r$std),
               ratio = stats::sd(r$std) / mean(r$se),
               yours_p = o$p, significant = mean(r$p < alpha))
  }))
  fits <- do.call(rbind, lapply(ok, function(r) r$fit))
  fit_summary <- data.frame(index = c("cfi", "rmsea", "srmr"),
                            yours = unname(fit_indices(original)[c("cfi", "rmsea", "srmr")]))
  for (s in c("mean", "min", "max")) {
    fit_summary[[s]] <- unname(apply(fits[, fit_summary$index, drop = FALSE], 2, s))
  }
  structure(list(summary = summary, fit = fit_summary, results = results,
                 original = orig, name = parcels$name, alpha = alpha,
                 n_requested = n_alloc, n_distinct = length(slots),
                 n_used = length(ok)), class = "parcel_variability")
}

draw_allocations <- function(parcels, n, n_alloc) {
  key <- function(s) { # parcel labels are arbitrary, so ignore them
    s <- s[order(names(s))]
    paste(match(s, unique(s)), collapse = "-")
  }
  # Manual parcels can have any sizes; shuffle within that same layout.
  shuffle <- function() {
    s <- parcels$slot
    for (d in parcels$dims) s[d] <- s[d][sample.int(length(d))]
    for (g in parcels$together) {
      moved <- keep_together(s, g, parcels$dims, parcels$loadings, n,
                             unlist(parcels$together), TRUE)
      if (!is.null(moved)) s <- moved
    }
    s
  }
  draw <- function() {
    if (parcels$method == "manual") return(shuffle())
    # A random start can make a `together` group impossible; skip those draws.
    s <- tryCatch(assign_items(parcels$dims, parcels$loadings, n, random = TRUE,
                               together = parcels$together),
                  error = function(e) NULL)
    if (!is.null(s)) attr(s, "auto") <- NULL
    s
  }
  out <- list()
  for (i in seq_len(20 * n_alloc)) {
    s <- draw()
    if (is.null(s)) next
    out[[key(s)]] <- s
    if (length(out) == n_alloc) break
  }
  unname(out)
}

#' @export
print.parcel_variability <- function(x, ...) {
  cat("Parcel-allocation variability for `", x$name, "`\n", sep = "")
  cat("  ", x$n_used, " usable solutions from ", x$n_distinct,
      " distinct item assignments", sep = "")
  if (x$n_distinct < x$n_requested) {
    cat(" (you asked for ", x$n_requested, "; no more were found)", sep = "")
  }
  cat("\n\nStandardized paths across assignments (* = involves ", x$name, ")\n",
      sep = "")
  s <- x$summary
  tab <- data.frame(path = paste0(s$path, ifelse(s$focal, " *", "")),
                    s[c("yours", "mean", "sd", "min", "max", "ratio")],
                    significant = paste0(round(100 * s$significant), "%"))
  print_table(tab, 3)
  cat("\nModel fit across assignments\n")
  print_table(x$fit, 3)
  cat("\n")
  f <- s[s$focal, ]
  for (i in seq_len(nrow(f))) {
    agree <- if (f$yours_p[i] < x$alpha) f$significant[i] else 1 - f$significant[i]
    cat(strwrap(paste0(
      f$path[i], ": your parcels gave a ",
      if (f$yours_p[i] < x$alpha) "significant" else "nonsignificant",
      " result, and so did ", round(100 * agree), "% of the alternatives."
    ), width = 78, exdent = 2), sep = "\n")
  }
  invisible(x)
}

#' Plot parcel-allocation variability
#'
#' Shows the distribution of each path involving the parceled construct across
#' item assignments, with a line at the estimate from your own parcels.
#'
#' @param x An object from [parcel_variability()].
#' @param ... Not used.
#' @return `x`, invisibly.
#' @export
plot.parcel_variability <- function(x, ...) {
  paths <- x$summary$path[x$summary$focal]
  old <- graphics::par(mfrow = c(length(paths), 1), mar = c(4.5, 4.5, 2.5, 1))
  on.exit(graphics::par(old))
  for (k in paths) {
    v <- x$results$std[x$results$path == k]
    mine <- x$summary$yours[x$summary$path == k]
    h <- graphics::hist(v, breaks = 15, plot = FALSE)
    lim <- range(h$breaks, mine)
    # Never zoom in closer than .10, so trivial differences look trivial
    if (diff(lim) < .10) lim <- mean(lim) + c(-.05, .05)
    graphics::plot(h, col = "#9FC5E8", border = "white", main = k, xlim = lim,
                   xlab = "Standardized path", ylab = "Item assignments")
    graphics::abline(v = mine, col = "#C55A11", lwd = 3)
    graphics::mtext("line = your parcels", side = 3, line = 0, adj = 1,
                    cex = .8, col = "#C55A11")
  }
  invisible(x)
}
