#' Draft the write-up of your parceling
#'
#' Turns your results into draft text for a method and results section, covering
#' what Williams et al. (2025) and Sterba and Rights (2022) ask authors to report:
#' the item-level factor analyses, the parceling strategy, the number of items
#' and parcels, which items went where, parcel reliability and distributions, and
#' the results of alternative parcels.
#'
#' Text in `[square brackets]` is for you to complete. The software cannot supply
#' your theoretical reasons for parceling, and reviewers will look for them.
#'
#' @param parcels An object from [parcel_build()].
#' @param ... Any results you want included, from [parcel_screen()],
#'   [parcel_check()], [parcel_compare()], [parcel_dimensions()], or
#'   [parcel_variability()], in any order. [parcel_check()] is run for you if you
#'   leave it out.
#' @return A character vector of paragraphs, of class `parcel_report`.
#' @references
#' Sterba, S. K., & Rights, J. D. (2022). Item parceling in SEM: A researcher
#' degree-of-freedom ripe for opportunistic use. In R. H. Hoyle (Ed.), *Handbook
#' of structural equation modeling* (pp. 296-315). Guilford Press.
#' @export
#' @examples
#' p <- parcel_build(justice, paste0("pj", 1:6), name = "procedural")
#' s <- parcel_screen(justice, paste0("pj", 1:6))
#' parcel_report(p, s)
parcel_report <- function(parcels, ...) {
  require_parcels(parcels)
  extra <- list(...)
  known <- c("parcel_screen", "parcel_check", "parcel_compare",
             "parcel_dimensions", "parcel_variability")
  kind <- vapply(extra, function(e) {
    k <- intersect(known, class(e))
    if (length(k)) k else NA_character_
  }, character(1))
  if (anyNA(kind)) {
    stop("Everything after the first argument must come from a parcel_ function.",
         call. = FALSE)
  }
  get <- function(k) if (k %in% kind) extra[[match(k, kind)]]
  chk <- get("parcel_check")
  if (is.null(chk)) chk <- parcel_check(parcels)

  a <- parcels$allocation
  k <- length(parcels$dims)
  how <- switch(parcels$type,
    unidimensional = "unidimensional parcels",
    heterogeneous = paste("heterogeneous (domain-representative) parcels, each",
                          "containing items from",
                          if (all(table(a$parcel, a$dimension) > 0)) "every dimension"
                          else "more than one dimension"),
    homogeneous = paste("homogeneous (facet-representative) parcels, one for each",
                        "dimension"))
  assigned <- switch(parcels$method,
    balanced = "Items were assigned to balance factor loadings across parcels.",
    random = paste0("Items were assigned to parcels at random",
                    if (!is.null(parcels$seed)) paste0(" (seed = ", parcels$seed, ")"),
                    "."),
    correlated_uniqueness = paste("Items with significant positive residual",
      "correlations (Bonferroni-corrected modification indices) were placed in the",
      "same parcel, and the remaining items were assigned to balance factor loadings."),
    manual = "Items were assigned by the authors [explain the basis].",
    NULL)
  kept <- if (length(parcels$together) && parcels$method != "correlated_uniqueness") {
    paste0(" The following items were kept in the same parcel because [reason, such ",
           "as shared specific variance]: ",
           paste(vapply(parcels$together, toString, character(1)), collapse = "; "), ".")
  }
  members <- vapply(parcels$parcels, function(p) {
    paste0(p, " = ", toString(a$item[a$parcel == p]))
  }, character(1))

  text <- c(
    paste0("We represented ", parcels$name, " with parcels because [reason for ",
           "parceling]. ", if (k > 1) paste0("We combined its ", k, " dimensions (",
           toString(names(parcels$dims)), ") into one latent variable because ",
           "[theoretical reason], and we used ", parcels$type, " parcels because ",
           "[theoretical reason: is the construct the whole of its dimensions, or ",
           "only what they share?]. ")),
    if (!is.null(s <- get("parcel_screen"))) report_screen(s),
    paste0("We combined ", nrow(a), " items into ", length(parcels$parcels), " ",
           how, ". ", assigned, kept, " Each parcel was the ", parcels$score,
           " of its items. The assignment was: ", paste(members, collapse = "; "), "."),
    report_check(chk),
    if (!is.null(s <- get("parcel_dimensions"))) report_dimensions(s),
    if (!is.null(s <- get("parcel_compare"))) report_compare(s),
    if (!is.null(s <- get("parcel_variability"))) report_variability(s),
    paste0("Parcels were created with the itemparcels package (version ",
           pkg_version("itemparcels"), ") and models were estimated with lavaan ",
           "(version ", pkg_version("lavaan"), ") in R (version ",
           getRversion(), ").")
  )
  structure(text, class = "parcel_report")
}

pkg_version <- function(p) as.character(getNamespaceVersion(p))

span <- function(x, digits = 2) {
  if (length(x) == 1L) return(fmt(x, digits))
  paste(fmt(min(x), digits), "to", fmt(max(x), digits))
}

fit_text <- function(f) {
  if (is.na(f[["cfi"]])) return("fit could not be assessed (no degrees of freedom)")
  p <- f[["p"]]
  paste0("chi-square(", f[["df"]], ") = ", fmt(f[["chisq"]]), ", p ",
         if (p < .001) "< .001" else paste("=", fmt(p, 3)), ", CFI = ",
         fmt(f[["cfi"]]), ", RMSEA = ", fmt(f[["rmsea"]]), ", SRMR = ",
         fmt(f[["srmr"]]))
}

report_screen <- function(s) {
  d <- s$dimensions
  loads <- s$items$loading[!is.na(s$items$loading)]
  out <- paste0("Before parceling, we examined the items. ",
    "Mean inter-item correlations within dimensions were ", span(d$r_mean),
    ", and coefficient alpha was ", span(d$alpha), ". Item skewness ranged from ",
    span(s$items$skew), " and excess kurtosis from ", span(s$items$kurtosis), ". ",
    paste(vapply(seq_len(nrow(d)), function(i) {
      paste0("For ", if (nrow(d) > 1) d$dimension[i] else "the item set",
             ", the first two eigenvalues were ", fmt(d$eigen1[i]), " and ",
             fmt(d$eigen2[i]), ", parallel analysis supported ", d$parallel[i],
             " factor(s), and the one-factor CFA gave ", fit_text(unlist(d[i, c("chisq", "df", "p", "cfi", "rmsea",
                                                "srmr")])), ".")
    }, character(1)), collapse = " "),
    if (length(loads)) paste0(" Standardized loadings ranged from ", span(loads), "."))
  if (!is.null(s$overall)) {
    phi <- s$overall$factor_correlations
    out <- paste0(out, " A model with all ", nrow(d), " dimensions gave ",
                  fit_text(s$overall$fit),
                  if (!is.null(phi)) paste0(", with factor correlations of ",
                                            span(phi[lower.tri(phi)])), ".")
  }
  if (nrow(s$residuals)) {
    out <- paste0(out, " Significant residual correlations were found for ",
                  paste(s$residuals$item1, "with", s$residuals$item2, collapse = "; "),
                  ".")
  }
  out
}

report_check <- function(chk) {
  p <- chk$parcels
  multi <- !is.na(p$alpha)
  paste0(if (any(multi)) paste0("Coefficient alpha for the parcels was ",
                                span(p$alpha[multi]), ". "),
         "Parcel skewness ranged from ", span(p$skew), " and excess kurtosis from ",
         span(p$kurtosis), ".",
         if (!is.na(chk$reliability[["ave"]])) paste0(
           " Standardized parcel loadings ranged from ", span(p$loading),
           ", composite reliability was ",
           fmt(chk$reliability[["composite_reliability"]]), ", and average variance ",
           "extracted was ", fmt(chk$reliability[["ave"]]), "."),
         if (!is.na(chk$fit[["cfi"]])) paste0(" The one-factor model of the parcels gave ",
                                              fit_text(chk$fit), "."))
}

report_dimensions <- function(s) {
  r <- s$r_squared
  paste0("As a sensitivity analysis, we compared the single latent variable with ",
         "separate latent variables for each dimension. ",
         paste0("For ", r$outcome, ", R-squared was ", fmt(r$parcels),
                " with parcels and ", fmt(r$dimensions), " with separate dimensions.",
                collapse = " "), " [Interpret.]")
}

report_compare <- function(s) {
  p <- s$paths[s$paths$focal, ]
  lines <- vapply(unique(p$path), function(k) {
    q <- p[p$path == k, ]
    paste0("For ", k, ", the standardized path was ",
           paste0(fmt(q$std), " (SE = ", fmt(q$se), ", p ",
                  ifelse(q$p < .001, "< .001", paste("=", fmt(q$p, 3))), ") for ",
                  q$approach, collapse = " and "), ".")
  }, character(1))
  boot <- if (!is.null(s$differences)) {
    d <- s$differences[s$differences$result %in% p$path, ]
    paste0(" Bootstrap ", round(100 * s$level), "% confidence intervals (",
           s$n_boot_used, " samples) for the differences were: ",
           paste0(d$result, ", ", d$comparison, " = ", fmt(d$difference), " [",
                  fmt(d$lower), ", ", fmt(d$upper), "]", collapse = "; "), ".")
  }
  paste0("We also fit the full model with alternative parcels. ",
         paste(lines, collapse = " "), boot, " [Interpret.]")
}

report_variability <- function(s) {
  f <- s$summary[s$summary$focal, ]
  paste0("Finally, we refit the model with ", s$n_used, " different random ",
         "assignments of items to parcels. ",
         paste0("The standardized path ", f$path, " averaged ", fmt(f$mean), " (SD = ",
                fmt(f$sd, 3), ", range ", fmt(f$min), " to ", fmt(f$max),
                ") and was significant in ", round(100 * f$significant),
                "% of them.", collapse = " "))
}

#' @export
print.parcel_report <- function(x, ...) {
  cat("DRAFT: complete the [bracketed] parts and check every number.\n\n")
  wrapped <- vapply(unclass(x), function(p) {
    paste(strwrap(p, width = 80), collapse = "\n")
  }, character(1))
  cat(paste(wrapped, collapse = "\n\n"), "\n", sep = "")
  invisible(x)
}
