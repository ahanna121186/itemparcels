#' Check parcels after creating them
#'
#' Reports the reliability and distribution of each parcel, and the quality of the
#' latent variable they form: loadings, composite reliability, average variance
#' extracted (AVE), and, where it can be tested, one-factor fit and remaining
#' residual correlations.
#'
#' @details
#' A one-factor model with exactly three parcels always fits perfectly because it
#' has no degrees of freedom. Its fit and residual correlations therefore say
#' nothing about whether the parcels are unidimensional. To test that, either
#' create four or more parcels or look at the fit of the full structural model
#' with [parcel_compare()]. With two parcels the one-factor model cannot be
#' estimated at all.
#'
#' For homogeneous parcels, reliability is computed within each dimension. For
#' heterogeneous parcels, coefficient alpha is usually lower because each parcel
#' deliberately mixes dimensions, so it should not be read as a defect.
#'
#' @param parcels An object from [parcel_build()].
#' @return An object of class `parcel_check` with elements `parcels` (one row per
#'   parcel), `reliability`, `fit`, and `residuals`.
#' @export
#' @examples
#' p <- parcel_build(justice, paste0("pj", 1:6), name = "procedural")
#' parcel_check(p)
parcel_check <- function(parcels) {
  require_parcels(parcels)
  a <- parcels$allocation
  x <- parcels$data
  tab <- data.frame(
    parcel = parcels$parcels,
    items = as.integer(table(factor(a$parcel, levels = parcels$parcels))),
    alpha = vapply(parcels$parcels, function(p) {
      cronbach_alpha(x[a$item[a$parcel == p]])
    }, numeric(1)),
    skew = vapply(x[parcels$parcels], skewness, numeric(1)),
    kurtosis = vapply(x[parcels$parcels], kurtosis, numeric(1)),
    loading = NA_real_)
  rownames(tab) <- NULL
  out <- list(parcels = tab, name = parcels$name, type = parcels$type,
              reliability = c(composite_reliability = NA_real_, ave = NA_real_),
              fit = fit_indices(NULL), residuals = NULL, proper = NA)
  if (length(parcels$parcels) >= 3L) {
    fit <- fit_sem(parcels$syntax, x, list(std.lv = TRUE))
    if (is_fit(fit)) {
      l <- std_loadings(fit)[parcels$parcels]
      out$parcels$loading <- unname(l)
      out$proper <- is_proper(fit)
      out$reliability[] <- c(composite_reliability(l), ave(l))
      out$fit <- fit_indices(fit)
      out$residuals <- residual_pairs(fit, parcels$parcels)
    }
  }
  structure(out, class = "parcel_check")
}

#' @export
print.parcel_check <- function(x, ...) {
  cat("Parcel check for `", x$name, "` (", x$type, ")\n\n", sep = "")
  print_table(x$parcels)
  n <- nrow(x$parcels)
  if (n < 3L) {
    cat("\nTwo parcels cannot be tested with a one-factor model.\n")
    return(invisible(x))
  }
  if (is.na(x$reliability[["ave"]])) {
    cat("\nThe one-factor model could not be estimated with these parcels.\n")
    return(invisible(x))
  }
  cat("\nComposite reliability = ", fmt(x$reliability[["composite_reliability"]]),
      "   AVE = ", fmt(x$reliability[["ave"]]), "\n", sep = "")
  if (!isTRUE(x$proper)) {
    cat("Warning: the solution is improper (for example, a negative variance).\n")
  }
  if (n == 3L) {
    cat("Fit cannot be tested with three parcels (no degrees of freedom).\n",
        "Judge fit in the full model with parcel_compare().\n", sep = "")
  } else {
    cat("One-factor fit: chi-square(", x$fit[["df"]], ") = ",
        fmt(x$fit[["chisq"]]), ", p ", if (x$fit[["p"]] < .001) "" else "= ", fmt_p(x$fit[["p"]]), ", CFI = ",
        fmt(x$fit[["cfi"]]), ", RMSEA = ", fmt(x$fit[["rmsea"]]), ", SRMR = ",
        fmt(x$fit[["srmr"]]), "\n", sep = "")
    if (nrow(x$residuals)) {
      cat("Remaining residual correlations: ",
          paste(x$residuals$item1, "with", x$residuals$item2, collapse = "; "),
          "\n", sep = "")
    } else {
      cat("No significant residual correlations among parcels.\n")
    }
  }
  invisible(x)
}
