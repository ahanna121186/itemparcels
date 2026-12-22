#' Create item parcels
#'
#' Combines items into parcels and adds them to your data as new columns.
#'
#' @section Which type should I use?:
#' If your construct is **unidimensional**, give `items` as a single character
#' vector and ignore `type`.
#'
#' If your construct is **multidimensional**, you must choose, because the choice
#' changes what the latent variable *means*:
#'
#' * `"heterogeneous"`: every parcel contains items from every dimension. The
#'   latent variable reflects what the dimensions share *and* what is specific to
#'   each one. Use it when you define the construct as the whole of its
#'   dimensions. Williams et al. (2025) suggest this should often be given
#'   priority when dimensions are combined into one latent variable.
#' * `"homogeneous"`: each parcel contains items from one dimension only. The
#'   latent variable reflects only what the dimensions have in common, and
#'   dimension-specific variance goes into the parcel residuals. Use it when you
#'   define the construct as the overlap among its dimensions, or when the
#'   dimensions are meant to be fairly independent, as with broad personality
#'   traits.
#'
#' Choose on theoretical grounds and state the reason in your paper. Then use
#' [parcel_compare()] to show readers what the other choice would have produced.
#'
#' @section How items are assigned:
#' * `"balanced"` (default): items are ranked by factor loading and dealt out
#'   back and forth (1-2-3, 3-2-1, 1-2-3, ...), so strong and weak items are
#'   spread evenly. For heterogeneous parcels this is done within each dimension,
#'   and the starting parcel is varied across dimensions so that no parcel
#'   collects all of the best items.
#' * `"random"`: items are assigned at random. Set `seed` to make it repeatable.
#' * `"correlated_uniqueness"`: as `"balanced"`, but items whose residuals are
#'   significantly and positively correlated (by modification index, Bonferroni
#'   corrected) are first placed in the same parcel.
#' * `"manual"`: you supply the assignment through `allocation`.
#'
#' With `type = "homogeneous"` the dimensions determine the parcels, so `method`
#' is not used.
#'
#' @param data A data frame with one row per respondent. Reverse-score
#'   negatively worded items first.
#' @param items A character vector of item names (one dimension), or a named list
#'   of character vectors (one per dimension).
#' @param name What to call the latent variable, for example `"justice"`. Parcels
#'   are named after it, and it is the name to use in your structural model.
#' @param type `"heterogeneous"` or `"homogeneous"`. Required when `items` has
#'   more than one dimension.
#' @param method How items are assigned to parcels. See below.
#' @param n_parcels Number of parcels. Three is the default. Homogeneous parceling
#'   always uses one parcel per dimension.
#' @param together Optional list of item groups to keep in the same parcel, such
#'   as `list(c("x1", "x4"))`. Useful for items that [parcel_screen()] shows to
#'   share specific variance.
#' @param allocation For `method = "manual"`: a list of character vectors, one per
#'   parcel.
#' @param score `"mean"` (default) or `"sum"`.
#' @param min_valid Proportion of a parcel's items a person must have answered to
#'   receive a score. The default, 1, gives a missing parcel score if any item is
#'   missing; the models then use full-information maximum likelihood. With
#'   substantial missing data, imputing items before parceling is usually better.
#' @param seed Optional random seed.
#'
#' @return An object of class `item_parcels`. The useful parts are
#' \describe{
#'   \item{`data`}{your data with the parcels added as columns}
#'   \item{`allocation`}{which item went where, with factor loadings}
#'   \item{`syntax`}{the lavaan measurement line for the parcels}
#' }
#' @references
#' Little, T. D., Rhemtulla, M., Gibson, K., & Schoemann, A. M. (2013). Why the
#' items versus parcels controversy needn't be one. *Psychological Methods, 18*,
#' 285-300. \doi{10.1037/a0033266}
#'
#' Williams, L. J., Hanna, A. A., & Smith, T. A. (2025). Methods and theory for
#' using parcels in management research: An overview and guide for improved
#' analysis. *Journal of Management*. \doi{10.1177/01492063251316479}
#' @export
#' @examples
#' dims <- list(
#'   procedural    = paste0("pj", 1:6),
#'   distributive  = paste0("dj", 1:6),
#'   interpersonal = paste0("ij", 1:6)
#' )
#'
#' het <- parcel_build(justice, dims, name = "fairness", type = "heterogeneous")
#' het
#'
#' hom <- parcel_build(justice, dims, name = "fairness", type = "homogeneous")
#' hom$allocation
#'
#' # A unidimensional scale needs no type
#' parcel_build(justice, paste0("pj", 1:6), name = "procedural")
parcel_build <- function(data, items, name = "construct", type = NULL,
                         method = c("balanced", "random",
                                    "correlated_uniqueness", "manual"),
                         n_parcels = NULL, together = NULL, allocation = NULL,
                         score = c("mean", "sum"), min_valid = 1, seed = NULL) {
  method <- match.arg(method)
  score <- match.arg(score)
  prep <- prepare_items(data, items, name)
  dims <- prep$dims
  data <- prep$data
  type <- resolve_type(type, dims)
  if (!is.numeric(min_valid) || length(min_valid) != 1L || is.na(min_valid) ||
      min_valid <= 0 || min_valid > 1) {
    stop("`min_valid` must be between 0 and 1.", call. = FALSE)
  }
  if (!is.null(allocation) && method != "manual") {
    stop("`allocation` is only used with method = \"manual\".", call. = FALSE)
  }
  if (type == "homogeneous" && method == "manual") {
    stop("Homogeneous parcels are set by the dimensions in `items`, so there is ",
         "nothing to assign manually.", call. = FALSE)
  }

  ld <- item_loadings(data, dims)
  if (ld$source != "CFA") {
    warning("The item-level factor model could not be estimated; corrected ",
            "item-rest correlations were used in place of factor loadings.",
            call. = FALSE)
  }
  negative <- names(ld$loadings)[ld$loadings < 0]
  if (length(negative)) {
    stop("These items run opposite to the rest of their scale: ",
         toString(negative), ".\nReverse-score them first, for example ",
         "`x <- (max + min) - x`, or remove them.", call. = FALSE)
  }
  sds <- vapply(data[prep$items], stats::sd, numeric(1), na.rm = TRUE)
  if (max(sds) / min(sds) > 3) {
    warning("Some items have much larger standard deviations than others. If ",
            "they use different response scales, standardize them first or the ",
            "larger ones will dominate their parcels.", call. = FALSE)
  }

  n_parcels <- resolve_n(n_parcels, type, method, dims, allocation)
  together <- check_together(together, dims, type)
  allocation <- check_allocation(allocation, method, prep$items)

  auto <- list()
  if (type == "homogeneous") {
    slot <- match(dim_of(dims), names(dims))
    names(slot) <- prep$items
    method <- "by dimension"
  } else if (method == "manual") {
    slot <- stats::setNames(rep(seq_along(allocation), lengths(allocation)),
                            unlist(allocation, use.names = FALSE))[prep$items]
  } else {
    if (method == "correlated_uniqueness") {
      fit <- fit_sem(measurement_syntax(dims), data, list(estimator = "ML"))
      found <- residual_pairs(fit, prep$items)
      auto <- pairs_to_groups(found, max(2, length(prep$items) %/% n_parcels))
      # What the user asked for takes priority over what the data suggest
      auto <- Filter(function(g) !any(g %in% unlist(together)), auto)
      if (!length(auto)) {
        message("No significant residual correlations were found, so items were ",
                "assigned by the balanced method alone.")
      }
    }
    slot <- with_seed(seed, assign_items(
      dims, ld$loadings, n_parcels, random = method == "random",
      together = together, auto = auto
    ))
    auto <- attr(slot, "auto")
  }

  parcel_names <- if (type == "homogeneous") {
    paste0(name, "_", names(dims))
  } else {
    paste0(name, "_p", seq_len(n_parcels))
  }
  clash <- intersect(c(parcel_names, name), names(data))
  if (length(clash)) {
    stop("`data` already has columns named ", toString(clash),
         ". Choose a different `name`.", call. = FALSE)
  }

  new_parcels(data = data, dims = dims, slot = slot, parcel_names = parcel_names,
              name = name, type = type, method = method, score = score,
              min_valid = min_valid, loadings = ld$loadings,
              loading_source = ld$source, together = c(together, auto),
              seed = seed)
}

# Score the parcels and assemble the object. Also used by parcel_variability().
new_parcels <- function(data, dims, slot, parcel_names, ...) {
  info <- list(...)
  items <- names(slot)
  for (k in seq_along(parcel_names)) {
    x <- data[items[slot == k]]
    s <- rowMeans(x, na.rm = TRUE)
    s[rowMeans(!is.na(x)) < info$min_valid] <- NA
    if (info$score == "sum") s <- s * ncol(x)
    data[[parcel_names[k]]] <- s
  }
  allocation <- data.frame(parcel = parcel_names[slot], item = items,
                           dimension = unname(dim_of(dims)[items]),
                           loading = unname(info$loadings[items]))
  allocation <- allocation[order(slot, match(allocation$dimension, names(dims)),
                                 -allocation$loading), ]
  rownames(allocation) <- NULL
  structure(c(list(
    data = data, allocation = allocation, parcels = parcel_names,
    syntax = paste0(info$name, " =~ ", paste(parcel_names, collapse = " + ")),
    dims = dims, slot = slot), info), class = "item_parcels")
}

resolve_type <- function(type, dims) {
  if (length(dims) == 1L) {
    if (!is.null(type) && type != "unidimensional") {
      stop("`type` applies only when `items` lists two or more dimensions.",
           call. = FALSE)
    }
    return("unidimensional")
  }
  if (is.null(type)) {
    stop("Your construct has ", length(dims), " dimensions, so choose a `type`:\n",
         "  type = \"heterogeneous\"  each parcel mixes items from every dimension; ",
         "the construct is\n                          the whole of its dimensions\n",
         "  type = \"homogeneous\"    one parcel per dimension; the construct is only ",
         "what the\n                          dimensions share\n",
         "See ?parcel_build for help deciding.", call. = FALSE)
  }
  match.arg(type, c("heterogeneous", "homogeneous"))
}

resolve_n <- function(n, type, method, dims, allocation) {
  n_items <- sum(lengths(dims))
  if (type == "homogeneous") {
    if (!is.null(n) && n != length(dims)) {
      stop("Homogeneous parceling makes one parcel per dimension (",
           length(dims), " here), so leave `n_parcels` out.", call. = FALSE)
    }
    n <- length(dims)
  } else if (method == "manual") {
    n <- length(allocation)
  } else if (is.null(n)) {
    n <- 3L
  }
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 2 || n != round(n)) {
    stop("`n_parcels` must be a whole number of at least 2.", call. = FALSE)
  }
  if (n > n_items) {
    stop("You asked for more parcels than there are items.", call. = FALSE)
  }
  if (n < 3) {
    warning("With only ", n, " parcels the latent variable is not identified on ",
            "its own; it must be related to other variables in the model. Three ",
            "or more parcels are recommended.", call. = FALSE)
  }
  if (type != "homogeneous" && method != "manual" && n_items < 2 * n) {
    warning("Some parcels will contain a single item (", n_items, " items in ", n,
            " parcels).", call. = FALSE)
  }
  short <- names(dims)[lengths(dims) < n]
  if (type == "heterogeneous" && method != "manual" && length(short)) {
    warning("Not every parcel can include every dimension, because these have ",
            "fewer than ", n, " items: ", toString(short),
            ". The parcels are not fully domain-representative.", call. = FALSE)
  }
  as.integer(n)
}

check_together <- function(together, dims, type) {
  if (is.null(together)) return(list())
  if (is.character(together)) together <- list(together)
  if (!is.list(together) || !all(vapply(together, is.character, logical(1)))) {
    stop("`together` must be a list of item groups, such as ",
         "list(c(\"x1\", \"x4\")).", call. = FALSE)
  }
  all_items <- unlist(dims, use.names = FALSE)
  unknown <- setdiff(unlist(together), all_items)
  if (length(unknown)) {
    stop("`together` names items that are not in `items`: ", toString(unknown),
         call. = FALSE)
  }
  if (anyDuplicated(unlist(together))) {
    stop("An item can appear in only one `together` group.", call. = FALSE)
  }
  if (type == "homogeneous") {
    d <- dim_of(dims)
    if (any(vapply(together, function(g) length(unique(d[g])) > 1L, logical(1)))) {
      stop("Homogeneous parcels cannot hold items from different dimensions, so ",
           "a `together` group cannot cross dimensions.", call. = FALSE)
    }
  }
  unname(together)
}

check_allocation <- function(allocation, method, items) {
  if (method != "manual") return(NULL)
  if (!is.list(allocation) || !all(vapply(allocation, is.character, logical(1)))) {
    stop("method = \"manual\" needs `allocation`: a list of character vectors, ",
         "one per parcel.", call. = FALSE)
  }
  used <- unlist(allocation, use.names = FALSE)
  if (anyDuplicated(used) || !setequal(used, items) || any(!lengths(allocation))) {
    stop("`allocation` must use every item exactly once, with no empty parcels.",
         call. = FALSE)
  }
  allocation
}

# ---- Assignment algorithms --------------------------------------------------

# Returns a named integer vector: item -> parcel number.
assign_items <- function(dims, loadings, n, random = FALSE, together = list(),
                         auto = list()) {
  slot <- integer()
  size <- numeric(n)
  total <- numeric(n)
  orders <- if (n <= 5) permutations(n) else rotations(n)
  for (d in dims) {
    d <- if (random) d[sample.int(length(d))] else d[order(-loadings[d])]
    base <- snake(length(d), n)
    # Try each way of mapping the pattern onto parcels. Keep parcel sizes equal
    # first; then, unless random, keep average loadings equal.
    score <- apply(orders, 1, function(o) {
      s <- factor(o[base], levels = seq_len(n))
      new_size <- size + tabulate(s, n)
      new_total <- total + vapply(split(loadings[d], s), sum, numeric(1))
      m <- new_total[new_size > 0] / new_size[new_size > 0]
      c(diff(range(new_size)), if (length(m) > 1) stats::var(m) else 0)
    })
    best <- which(score[1, ] == min(score[1, ]))
    pick <- if (random) best[sample.int(length(best), 1)] else {
      best[order(round(score[2, best], 10))[1]]
    }
    s <- orders[pick, ][base]
    size <- size + tabulate(s, n)
    total <- total + vapply(split(loadings[d], factor(s, levels = seq_len(n))),
                            sum, numeric(1))
    slot <- c(slot, stats::setNames(s, d))
  }
  slot <- slot[unlist(dims, use.names = FALSE)]

  locked <- unlist(c(together, auto))
  for (g in together) {
    slot <- keep_together(slot, g, dims, loadings, n, locked, random)
    if (is.null(slot)) {
      stop("These items cannot share a parcel without leaving another parcel ",
           "short: ", toString(g), ".\nUse fewer parcels, a smaller group, or ",
           "method = \"manual\".", call. = FALSE)
    }
  }
  kept <- list()
  for (g in auto) {
    try_slot <- keep_together(slot, g, dims, loadings, n, locked, random)
    if (is.null(try_slot)) {
      warning("These items have correlated residuals but could not be placed in ",
              "one parcel: ", toString(g), call. = FALSE)
    } else {
      slot <- try_slot
      kept <- c(kept, list(g))
    }
  }
  attr(slot, "auto") <- kept
  slot
}

# Move a group into one parcel by swapping with same-dimension items, so parcel
# sizes and dimension coverage stay the same. NULL if that is impossible.
keep_together <- function(slot, group, dims, loadings, n, locked, random) {
  d <- dim_of(dims)
  counts <- tabulate(slot[group], n)
  target_order <- order(-counts, if (random) stats::runif(n) else seq_len(n))
  for (target in target_order) {
    s <- slot
    ok <- TRUE
    for (item in group[s[group] != target]) {
      free <- names(s)[s == target & d[names(s)] == d[[item]] &
                         !names(s) %in% locked]
      if (!length(free)) {
        ok <- FALSE
        break
      }
      partner <- if (random) free[sample.int(length(free), 1)] else {
        free[which.min(abs(loadings[free] - loadings[[item]]))]
      }
      s[partner] <- s[item]
      s[item] <- target
    }
    if (ok) return(s)
  }
  NULL
}

# 1 2 3 3 2 1 1 2 3 ...
snake <- function(k, n) {
  row <- (seq_len(k) - 1) %/% n
  col <- (seq_len(k) - 1) %% n + 1
  as.integer(ifelse(row %% 2 == 0, col, n + 1 - col))
}

permutations <- function(n) {
  if (n == 1) return(matrix(1L, 1, 1))
  p <- permutations(n - 1)
  out <- do.call(rbind, lapply(seq_len(n), function(i) {
    cbind(i, p + (p >= i))
  }))
  unname(out)
}

rotations <- function(n) {
  fwd <- t(vapply(seq_len(n) - 1, function(k) (seq_len(n) - 1 + k) %% n + 1,
                  numeric(n)))
  rbind(fwd, fwd[, n:1])
}

#' @export
print.item_parcels <- function(x, ...) {
  cat("Item parcels for `", x$name, "`\n", sep = "")
  cat("  Type:   ", x$type, "\n", sep = "")
  cat("  Method: ", gsub("_", " ", x$method), "\n", sep = "")
  cat("  Items:  ", nrow(x$allocation), " items in ", length(x$parcels),
      " parcels\n\n", sep = "")
  a <- x$allocation
  for (p in x$parcels) {
    k <- a$parcel == p
    cat("  ", p, ": ", paste(a$item[k], collapse = ", "),
        "  (mean loading ", fmt(mean(a$loading[k])), ")\n", sep = "")
  }
  if (length(x$together)) {
    cat("\n  Kept together: ",
        paste(vapply(x$together, paste, character(1), collapse = " + "),
              collapse = "; "), "\n", sep = "")
  }
  n_na <- sum(!stats::complete.cases(x$data[x$parcels]))
  if (n_na) cat("\n  ", n_na, " of ", nrow(x$data),
                " people are missing at least one parcel score.\n", sep = "")
  cat("\nFor your model: ", x$syntax, "\n", sep = "")
  cat("Your data with parcels added is in $data. Next step: parcel_check().\n")
  invisible(x)
}
