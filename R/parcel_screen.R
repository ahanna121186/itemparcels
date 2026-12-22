#' Screen items before parceling
#'
#' Runs the item-level checks recommended before parcels are created: item
#' correlations, distributions, and exploratory and confirmatory factor analyses
#' of each dimension and, for multidimensional constructs, of all dimensions
#' together. Anything worth a closer look is listed in plain language.
#'
#' @details
#' For each dimension the function reports corrected item-rest correlations,
#' skewness and excess kurtosis, eigenvalues with a parallel analysis, a
#' two-factor exploratory solution (oblimin rotation; five or more items needed),
#' and a one-factor confirmatory model with its significant residual
#' correlations. A one-factor exploratory model is not shown separately because,
#' with maximum likelihood, it is the same model as the one-factor confirmatory
#' model. With two or more dimensions it adds the multifactor exploratory and
#' confirmatory models.
#'
#' Flags use common rules of thumb: item-rest correlations or loadings below
#' `min_loading`, absolute skewness above 2 or excess kurtosis above 7, CFI below
#' .95, and RMSEA or SRMR above .08. They are prompts for judgment, not tests to
#' pass. Residual correlations are flagged when they are positive and significant
#' after a Bonferroni correction; set `adjust = FALSE` to use uncorrected tests.
#'
#' @inheritParams parcel_build
#' @param min_loading Loadings and item-rest correlations below this are flagged.
#' @param alpha Significance level for residual correlations.
#' @param adjust Apply a Bonferroni correction to residual correlations?
#' @param n_sims Number of random data sets in the parallel analysis.
#'
#' @return An object of class `parcel_screen` with elements `items`,
#'   `dimensions`, `residuals`, `second_factor`, `overall` (multidimensional
#'   constructs only), `together` (item groups you may want to pass to
#'   [parcel_build()]), and `flags`.
#' @export
#' @examples
#' dims <- list(
#'   procedural    = paste0("pj", 1:6),
#'   distributive  = paste0("dj", 1:6),
#'   interpersonal = paste0("ij", 1:6)
#' )
#' screen <- parcel_screen(justice, dims)
#' screen
#' screen$items
parcel_screen <- function(data, items, min_loading = .30, alpha = .05,
                          adjust = TRUE, n_sims = 100, seed = 1) {
  prep <- prepare_items(data, items, "items")
  data <- prep$data
  dims <- prep$dims
  res <- with_seed(seed, lapply(names(dims), function(d) {
    screen_dimension(data, dims[[d]], d, min_loading, alpha, adjust, n_sims)
  }))
  bind <- function(what) {
    out <- do.call(rbind, lapply(res, `[[`, what))
    rownames(out) <- NULL
    out
  }
  flags <- unlist(lapply(res, `[[`, "flags"))
  residuals <- bind("residuals")
  out <- list(items = bind("items"), dimensions = bind("dimension"),
              second_factor = bind("second"), n = nrow(data))

  if (length(dims) > 1L) {
    out$overall <- with_seed(seed, screen_overall(data, dims, alpha, adjust,
                                                  min_loading, n_sims))
    flags <- c(flags, out$overall$flags)
    out$overall$flags <- NULL
    d <- dim_of(dims)
    cross <- out$overall$residuals
    cross <- cross[d[cross$item1] != d[cross$item2], ]
    residuals <- rbind(residuals, cross)
  }
  rownames(residuals) <- NULL
  out$residuals <- residuals
  out$together <- pairs_to_groups(residuals[order(-residuals$mi), ], 3)
  out$flags <- flags
  structure(out, class = "parcel_screen")
}

screen_dimension <- function(data, items, label, min_loading, alpha, adjust,
                             n_sims) {
  x <- data[items]
  flags <- character()
  flag <- function(...) flags <<- c(flags, paste0("[", label, "] ", ...))

  r <- stats::cor(x, use = "pairwise.complete.obs")
  r_low <- r[lower.tri(r)]
  tab <- data.frame(dimension = label, item = items,
                    mean = vapply(x, mean, numeric(1), na.rm = TRUE),
                    sd = vapply(x, stats::sd, numeric(1), na.rm = TRUE),
                    skew = vapply(x, skewness, numeric(1)),
                    kurtosis = vapply(x, kurtosis, numeric(1)),
                    item_rest = item_rest(x), loading = NA_real_)

  fit <- NULL
  if (length(items) >= 3L) {
    fit <- fit_sem(measurement_syntax(stats::setNames(list(items), "f1")),
                   data, list(std.lv = TRUE))
    if (is_fit(fit)) tab$loading <- unname(std_loadings(fit)[items])
    else flag("The one-factor model could not be estimated.")
  }
  idx <- fit_indices(fit)
  pa <- parallel_analysis(x, n_sims)
  res <- residual_pairs(fit, items, alpha, adjust)

  second <- data.frame(dimension = character(), item = character(),
                       second_loading = numeric())
  if (length(items) >= 5L) {
    l <- efa_loadings(data, items, 2)
    if (!is.null(l)) {
      minor <- which.min(colSums(l^2))
      second <- data.frame(dimension = label, item = items,
                           second_loading = l[, minor])
      high <- items[abs(l[, minor]) >= min_loading]
      if (length(high) >= 2L) {
        flag("In a two-factor EFA, these items load on the smaller factor and ",
             "may share something specific: ", toString(high), ".")
      }
    }
  }

  # Direction of each item on the first component. Item-rest correlations cannot
  # tell which items are the reversed ones when several are.
  direction <- eigen(r, symmetric = TRUE)$vectors[, 1]
  if (sum(direction) < 0) direction <- -direction
  neg <- items[direction < 0]
  low <- if (length(neg)) character() else {
    items[tab$item_rest < min_loading |
            (!is.na(tab$loading) & tab$loading < min_loading)]
  }
  odd <- items[abs(tab$skew) > 2 | tab$kurtosis > 7]
  if (length(neg)) flag("Runs opposite to the other items; reverse-score ",
                        "before going further? ", toString(neg), ".")
  if (length(low)) flag("Weakly related to the other items: ", toString(low), ".")
  if (length(odd)) flag("Clearly non-normal: ", toString(odd), ".")
  if (pa$n_factors > 1L) flag("Parallel analysis suggests ", pa$n_factors,
                              " dimensions, not one.")
  flag_fit(idx, "one-factor model", flag)
  if (nrow(res)) flag("Significant residual correlation: ",
                      paste(res$item1, "with", res$item2, collapse = "; "), ".")

  dimension <- data.frame(
    dimension = label, items = length(items), alpha = cronbach_alpha(x),
    r_mean = mean(r_low), r_min = min(r_low), r_max = max(r_low),
    eigen1 = pa$eigenvalues[1], eigen2 = pa$eigenvalues[2],
    parallel = pa$n_factors, t(idx))
  list(items = tab, dimension = dimension, residuals = res, second = second,
       flags = flags)
}

screen_overall <- function(data, dims, alpha, adjust, min_loading, n_sims) {
  flags <- character()
  flag <- function(...) flags <<- c(flags, paste0("[all dimensions] ", ...))
  items <- unlist(dims, use.names = FALSE)
  k <- length(dims)
  pa <- parallel_analysis(data[items], n_sims)
  if (pa$n_factors != k) {
    flag("Parallel analysis suggests ", pa$n_factors, " dimension(s); you listed ",
         k, ".")
  }
  fit <- fit_sem(measurement_syntax(dims), data, list(std.lv = TRUE))
  idx <- fit_indices(fit)
  phi <- NULL
  if (is_fit(fit)) {
    phi <- unclass(lavaan::lavInspect(fit, "cor.lv"))
    flag_fit(idx, paste0(k, "-factor model"), flag)
    if (max(phi[lower.tri(phi)]) > .85) {
      flag("Some dimensions correlate above .85 and may not be distinct.")
    }
    if (min(phi[lower.tri(phi)]) < .20) {
      flag("Some dimensions are nearly unrelated. A single latent variable may ",
           "not make sense, and homogeneous parcels would have little in common.")
    }
  } else {
    flag("The ", k, "-factor model could not be estimated.")
  }
  res <- residual_pairs(fit, items, alpha, adjust)
  d <- dim_of(dims)
  cross <- res[d[res$item1] != d[res$item2], ]
  if (nrow(cross)) flag("Significant residual correlation across dimensions: ",
                        paste(cross$item1, "with", cross$item2, collapse = "; "), ".")

  pattern <- efa_loadings(data, items, k)
  if (!is.null(pattern)) {
    main <- apply(abs(pattern), 1, which.max)
    home <- tapply(main, factor(d[items], levels = names(dims)),
                   function(m) as.integer(names(which.max(table(m)))))
    stray <- items[main != home[d[items]]]
    if (anyDuplicated(home)) {
      flag("The EFA factors do not line up one-to-one with your dimensions.")
    } else {
      colnames(pattern)[home] <- names(home)
      pattern <- pattern[, names(home), drop = FALSE]
      if (length(stray)) flag("Loads mainly on another dimension's factor: ",
                              toString(stray), ".")
    }
    double <- items[rowSums(abs(pattern) >= min_loading) > 1]
    if (length(double)) flag("Loads on more than one factor: ", toString(double), ".")
  }
  list(fit = idx, factor_correlations = phi, eigenvalues = pa$eigenvalues,
       parallel = pa$n_factors, efa_pattern = pattern, residuals = res,
       flags = flags)
}

efa_loadings <- function(data, items, k) {
  p <- length(items)
  if (((p - k)^2 - (p + k)) / 2 < 0) return(NULL)
  args <- list(data = data, ov.names = items, nfactors = k,
               rotation = "oblimin", output = "lavaan")
  if (anyNA(data[items])) args$missing <- "ml"
  fit <- tryCatch(suppressWarnings(do.call(lavaan::efa, args)),
                  error = function(e) NULL)
  if (is.null(fit) || !is_fit(fit)) return(NULL)
  l <- unclass(lavaan::lavInspect(fit, "std")$lambda)[items, , drop = FALSE]
  sweep(l, 2, ifelse(colSums(l) < 0, -1, 1), `*`)
}

flag_fit <- function(idx, label, flag) {
  if (is.na(idx[["cfi"]])) return(invisible())
  poor <- c(if (idx[["cfi"]] < .95) paste0("CFI = ", fmt(idx[["cfi"]])),
            if (idx[["rmsea"]] > .08) paste0("RMSEA = ", fmt(idx[["rmsea"]])),
            if (idx[["srmr"]] > .08) paste0("SRMR = ", fmt(idx[["srmr"]])))
  if (length(poor)) flag("The ", label, " fits less well than usual guidelines (",
                         toString(poor), ").")
}

#' @export
print.parcel_screen <- function(x, ...) {
  cat("Item screening (n = ", x$n, ")\n\n", sep = "")
  print_table(x$dimensions[c("dimension", "items", "alpha", "r_mean", "r_min",
                             "r_max", "eigen1", "eigen2", "parallel", "cfi",
                             "rmsea", "srmr")])
  if (!is.null(x$overall)) {
    f <- x$overall$fit
    cat("\nAll dimensions together: CFI = ", fmt(f[["cfi"]]), ", RMSEA = ",
        fmt(f[["rmsea"]]), ", SRMR = ", fmt(f[["srmr"]]),
        "; parallel analysis suggests ", x$overall$parallel, " dimension(s)\n",
        sep = "")
    if (!is.null(x$overall$factor_correlations)) {
      cat("Factor correlations:\n")
      print(round(x$overall$factor_correlations, 2))
    }
  }
  if (length(x$flags)) {
    cat("\nWorth a closer look:\n")
    for (f in x$flags) {
      cat(strwrap(paste("-", f), width = 78, exdent = 2), sep = "\n")
    }
  } else {
    cat("\nNothing was flagged.\n")
  }
  if (length(x$together)) {
    g <- vapply(x$together, function(i) {
      paste0("c(", paste0("\"", i, "\"", collapse = ", "), ")")
    }, character(1))
    cat("\nTo keep items with correlated residuals in one parcel, add this to ",
        "parcel_build():\n  together = list(", paste(g, collapse = ", "), ")\n",
        sep = "")
  }
  cat("\nMore detail: $items, $residuals, $second_factor",
      if (!is.null(x$overall)) ", $overall", "\n", sep = "")
  invisible(x)
}
