#' What is lost by using one latent variable instead of its dimensions?
#'
#' Compares how much variance in each outcome is explained by the single
#' parcel-based latent variable with how much is explained when the dimensions
#' enter as separate latent variables measured by their items.
#'
#' @details
#' Each outcome that your construct predicts is analyzed separately, as Williams
#' et al. (2025) recommend. Other direct predictors of that outcome in `model` are
#' kept in both versions. If the two R-squared values are similar, little
#' explanatory power was lost by combining the dimensions. If the dimensions
#' explain clearly more, report that as a cost of the simpler model.
#'
#' The dimension model has more predictors, so in a sample its R-squared tends to
#' come out somewhat higher even when nothing is really lost. Bootstrap intervals
#' for this difference share that upward tilt, so give weight to its size and not
#' only to whether the interval excludes zero. With homogeneous parcels the
#' single latent variable can also show the *higher* R-squared.
#'
#' @param parcels An object from [parcel_build()] with two or more dimensions.
#' @inheritParams parcel_compare
#' @param model The rest of your model in lavaan syntax, as in
#'   [parcel_compare()]. Your construct must predict at least one variable.
#'
#' @return An object of class `parcel_dimensions` with elements `r_squared`,
#'   `paths` (standardized path of each dimension), `differences` (if
#'   bootstrapped), and `models`.
#' @export
#' @examples
#' dims <- list(
#'   procedural    = paste0("pj", 1:6),
#'   distributive  = paste0("dj", 1:6),
#'   interpersonal = paste0("ij", 1:6)
#' )
#' het <- parcel_build(justice, dims, name = "fairness", type = "heterogeneous")
#' parcel_dimensions(het, model = "
#'   commitment =~ com1 + com2 + com3 + com4
#'   commitment ~ fairness + tenure
#' ")
parcel_dimensions <- function(parcels, model, n_boot = 0, level = .95,
                              seed = NULL, lavaan_args = list()) {
  require_parcels(parcels)
  if (length(parcels$dims) < 2L) {
    stop("This check needs a construct with two or more dimensions.", call. = FALSE)
  }
  model <- check_model(model, parcels$name)
  check_dots(lavaan_args)
  clash <- intersect(names(parcels$dims), syntax_vars(model))
  if (length(clash)) {
    stop("`model` already uses these dimension names: ", toString(clash),
         ". Rename the dimensions in `items`.", call. = FALSE)
  }
  tab <- lavaan::lavaanify(model, auto = FALSE, fixed.x = FALSE, warn = FALSE)
  tab <- tab[tab$user == 1, ] # drop rows lavaan adds on its own
  outcomes <- unique(tab$lhs[tab$op == "~" & tab$rhs == parcels$name])
  if (!length(outcomes)) {
    stop("`", parcels$name, "` does not predict anything in `model`, so there is ",
         "no explained variance to compare.", call. = FALSE)
  }
  parts <- lapply(outcomes, function(y) {
    dimension_specs(y, tab, parcels)
  })
  names(parts) <- outcomes

  rows <- list()
  paths <- list()
  models <- list()
  diffs <- list()
  used <- NULL
  for (y in outcomes) {
    fits <- lapply(names(parts[[y]]), function(s) {
      f <- fit_sem(parts[[y]][[s]]$syntax, parts[[y]][[s]]$data, lavaan_args)
      if (!is_fit(f)) {
        stop("The ", tolower(s), " model for `", y, "` could not be estimated: ",
             fit_problem(f), call. = FALSE)
      }
      if (!is_proper(f)) {
        warning("The ", tolower(s), " model for `", y, "` gave an improper ",
                "solution. Interpret it with caution.", call. = FALSE)
      }
      f
    })
    names(fits) <- names(parts[[y]])
    r2 <- vapply(fits, function(f) r_squared(f)[[y]], numeric(1))
    rows[[y]] <- data.frame(outcome = y, parcels = r2[["Parcels"]],
                            dimensions = r2[["Dimensions"]],
                            difference = r2[["Dimensions"]] - r2[["Parcels"]])
    p <- structural_paths(fits$Dimensions, parcels$name)
    paths[[y]] <- p[p$path %in% paste(y, "~", names(parcels$dims)),
                    c("path", "std", "se", "p")]
    models[[y]] <- fits
    if (n_boot > 0) {
      b <- boot_differences(parts[[y]], fits, n_boot, level, seed, lavaan_args,
                            rows = function(f) {
                              stats::setNames(r_squared(f)[[y]], paste("R2:", y))
                            })
      diffs[[y]] <- b$differences
      used <- min(used, b$n_boot_used)
    }
  }
  bind <- function(x) {
    x <- do.call(rbind, x)
    rownames(x) <- NULL
    x
  }
  structure(list(r_squared = bind(rows), paths = bind(paths),
                 differences = if (n_boot > 0) bind(diffs), models = models,
                 name = parcels$name, type = parcels$type, level = level,
                 n_boot = n_boot, n_boot_used = used),
            class = "parcel_dimensions")
}

# Build the two single-outcome models from the user's parameter table.
dimension_specs <- function(y, tab, parcels) {
  others <- setdiff(unique(tab$rhs[tab$op == "~" & tab$lhs == y]), parcels$name)
  keep <- c(y, others)
  repeat { # follow latent variables down to their indicators
    more <- tab$rhs[tab$op == "=~" & tab$lhs %in% keep]
    if (all(more %in% keep)) break
    keep <- union(keep, more)
  }
  if (parcels$name %in% tab$rhs[tab$op == "=~"]) {
    stop("`", parcels$name, "` cannot be an indicator of a higher-order factor here.",
         call. = FALSE)
  }
  indicators <- tab$rhs[tab$op == "=~" & tab$lhs %in% keep]
  use <- (tab$op == "=~" & tab$lhs %in% keep) |
    (tab$op == "~~" & tab$lhs %in% indicators & tab$rhs %in% indicators)
  rows <- tab[use, ]
  prefix <- ifelse(nzchar(rows$label), paste0(rows$label, "*"),
                   ifelse(rows$free == 0 & !is.na(rows$ustart),
                          paste0(rows$ustart, "*"), ""))
  shared <- paste(rows$lhs, rows$op, paste0(prefix, rows$rhs))
  regress <- function(x) paste(y, "~", paste(c(x, others), collapse = " + "))
  build <- function(...) paste(c(shared, ...), collapse = "\n")
  list(
    Parcels = list(syntax = build(parcels$syntax, regress(parcels$name)),
                   data = parcels$data),
    Dimensions = list(syntax = build(measurement_syntax(parcels$dims),
                                     regress(names(parcels$dims))),
                      data = parcels$data)
  )
}

#' @export
print.parcel_dimensions <- function(x, ...) {
  cat("One latent variable (", x$type, " parcels) or separate dimensions?\n\n",
      sep = "")
  cat("Variance explained (R-squared)\n")
  print_table(x$r_squared, 3)
  cat("\nStandardized paths when dimensions are separate\n")
  p <- x$paths
  p$p <- fmt_p(p$p)
  print_table(p)
  if (!is.null(x$differences)) print_differences(x)
  cat("\nA positive difference is explained variance given up by combining the\n",
      "dimensions. See ?parcel_dimensions for how to read it.\n", sep = "")
  invisible(x)
}
