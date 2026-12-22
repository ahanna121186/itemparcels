# Internal helpers. Nothing in this file is exported.

# ---- Input checking ---------------------------------------------------------

# Turn `items` into a named list of dimensions and make the item columns numeric.
prepare_items <- function(data, items, name) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.", call. = FALSE)
  }
  if (!is.character(name) || length(name) != 1L || is.na(name) ||
      make.names(name) != name) {
    stop("`name` must be one valid R name, such as \"justice\" ",
         "(letters first, no spaces).", call. = FALSE)
  }
  if (is.character(items)) {
    dims <- stats::setNames(list(items), name)
  } else if (is.list(items) && all(vapply(items, is.character, logical(1)))) {
    dims <- items
    if (length(dims) == 1L && is.null(names(dims))) names(dims) <- name
  } else {
    stop("`items` must be a character vector (one dimension) or a named list ",
         "of character vectors (one per dimension).", call. = FALSE)
  }
  if (is.null(names(dims)) || any(make.names(names(dims)) != names(dims)) ||
      anyDuplicated(names(dims))) {
    stop("Each dimension in `items` needs a unique, valid R name, ",
         "such as list(distributive = c(...), procedural = c(...)).",
         call. = FALSE)
  }
  all_items <- unlist(dims, use.names = FALSE)
  if (anyDuplicated(all_items)) {
    stop("These items are listed more than once: ",
         toString(unique(all_items[duplicated(all_items)])), call. = FALSE)
  }
  missing_items <- setdiff(all_items, names(data))
  if (length(missing_items)) {
    stop("These items are not columns in `data`: ", toString(missing_items),
         call. = FALSE)
  }
  if (any(lengths(dims) < 2L)) {
    stop("Each dimension needs at least two items. Too few: ",
         toString(names(dims)[lengths(dims) < 2L]), call. = FALSE)
  }
  data <- as.data.frame(data)
  for (i in all_items) {
    x <- data[[i]]
    was_factor <- is.factor(x)
    x <- unclass(x)
    attributes(x) <- NULL # drops SPSS value labels
    if (was_factor || !is.numeric(x)) {
      stop("Item `", i, "` is not numeric. Convert it to numbers first.",
           call. = FALSE)
    }
    data[[i]] <- as.numeric(x)
    if (isTRUE(stats::var(data[[i]], na.rm = TRUE) == 0) ||
        sum(!is.na(data[[i]])) < 2L) {
      stop("Item `", i, "` does not vary, so it cannot be used.", call. = FALSE)
    }
  }
  list(data = data, dims = dims, items = all_items)
}

dim_of <- function(dims) {
  stats::setNames(rep(names(dims), lengths(dims)), unlist(dims, use.names = FALSE))
}

# Run code with a seed without disturbing the user's random number stream.
with_seed <- function(seed, code) {
  if (is.null(seed)) return(code)
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  }
  on.exit({
    if (is.null(old)) {
      suppressWarnings(rm(".Random.seed", envir = globalenv()))
    } else {
      assign(".Random.seed", old, envir = globalenv())
    }
  })
  set.seed(seed)
  code
}

# ---- Model fitting ----------------------------------------------------------

measurement_syntax <- function(dims) {
  paste(vapply(names(dims), function(d) {
    paste0(d, " =~ ", paste(dims[[d]], collapse = " + "))
  }, character(1)), collapse = "\n")
}

# Fit a model, returning NULL (not an error) if estimation fails.
fit_sem <- function(syntax, data, args = list(), quick = FALSE) {
  defaults <- list(estimator = "MLR")
  used <- intersect(names(data), syntax_vars(syntax))
  if (anyNA(data[used])) defaults$missing <- "ml"
  args <- modify_args(defaults, args)
  if (quick) {
    args$se <- "none"
    args$test <- "none"
    if (args$estimator %in% c("MLR", "MLM", "MLMV", "MLMVS", "MLF")) {
      args$estimator <- "ML"
    }
  }
  fit <- tryCatch(
    suppressWarnings(do.call(lavaan::sem, c(list(model = syntax, data = data), args))),
    error = function(e) structure(list(), message = conditionMessage(e))
  )
  if (!inherits(fit, "lavaan")) return(fit)
  fit
}

modify_args <- function(x, y) {
  for (n in names(y)) x[[n]] <- y[[n]]
  x
}

syntax_vars <- function(syntax) {
  unique(unlist(strsplit(gsub("#[^\n]*", "", syntax), "[^A-Za-z0-9._]+")))
}

is_fit <- function(fit) {
  inherits(fit, "lavaan") && isTRUE(lavaan::lavInspect(fit, "converged"))
}

is_proper <- function(fit) {
  is_fit(fit) && isTRUE(suppressWarnings(lavaan::lavInspect(fit, "post.check")))
}

fit_problem <- function(fit) {
  if (inherits(fit, "lavaan")) "the model did not converge" else attr(fit, "message")
}

fit_indices <- function(fit) {
  out <- c(chisq = NA_real_, df = NA_real_, p = NA_real_, cfi = NA_real_,
           rmsea = NA_real_, srmr = NA_real_)
  if (!is_fit(fit)) return(out)
  m <- suppressWarnings(lavaan::fitMeasures(fit))
  pick <- function(...) {
    for (k in c(...)) if (k %in% names(m) && !is.na(m[[k]])) return(m[[k]])
    NA_real_
  }
  out["df"] <- pick("df")
  if (isTRUE(out[["df"]] > 0)) {
    out["chisq"] <- pick("chisq.scaled", "chisq")
    out["p"] <- pick("pvalue.scaled", "pvalue")
    out["cfi"] <- pick("cfi.robust", "cfi.scaled", "cfi")
    out["rmsea"] <- pick("rmsea.robust", "rmsea.scaled", "rmsea")
    out["srmr"] <- pick("srmr")
  }
  out
}

std_loadings <- function(fit) {
  s <- lavaan::standardizedSolution(fit, se = FALSE)
  s <- s[s$op == "=~", ]
  l <- stats::setNames(s$est.std, s$rhs)
  # The sign of a factor is arbitrary; point each one toward most of its items.
  for (f in unique(s$lhs)) {
    k <- s$lhs == f
    if (sum(l[k]) < 0) l[k] <- -l[k]
  }
  l
}

# Factor loadings used to balance parcels: one factor per dimension.
item_loadings <- function(data, dims) {
  fit <- fit_sem(measurement_syntax(dims), data, list(std.lv = TRUE))
  if (is_fit(fit)) return(list(loadings = std_loadings(fit), source = "CFA"))
  # Fallback: corrected item-total correlations.
  l <- unlist(lapply(dims, function(i) item_rest(data[i])), use.names = FALSE)
  names(l) <- unlist(dims, use.names = FALSE)
  list(loadings = l, source = "item-rest correlations")
}

structural_paths <- function(fit, name, se = TRUE) {
  s <- lavaan::standardizedSolution(fit, se = se)
  s <- s[s$op == "~", ]
  out <- data.frame(path = paste(s$lhs, "~", s$rhs), std = s$est.std,
                    focal = s$lhs == name | s$rhs == name)
  if (se) {
    e <- lavaan::parameterEstimates(fit)
    e <- e[e$op == "~", ]
    out$se <- s$se
    out$p <- e$pvalue
  }
  rownames(out) <- NULL
  out
}

r_squared <- function(fit) {
  r2 <- lavaan::lavInspect(fit, "r2")
  s <- lavaan::parameterTable(fit)
  r2[names(r2) %in% s$lhs[s$op == "~"]]
}

# Significant positive residual correlations = shared specific variance.
residual_pairs <- function(fit, items, alpha = .05, adjust = TRUE) {
  empty <- data.frame(item1 = character(), item2 = character(), mi = numeric(),
                      r_change = numeric(), p = numeric())
  if (!is_fit(fit) || lavaan::fitMeasures(fit, "df") <= 0) return(empty)
  mi <- tryCatch(suppressWarnings(lavaan::modindices(fit, op = "~~")),
                 error = function(e) NULL)
  if (is.null(mi)) return(empty)
  mi <- mi[mi$lhs %in% items & mi$rhs %in% items & mi$lhs != mi$rhs &
             !is.na(mi$mi), ]
  if (!nrow(mi)) return(empty)
  p <- stats::pchisq(mi$mi, 1, lower.tail = FALSE)
  if (adjust) p <- pmin(1, p * nrow(mi))
  out <- data.frame(item1 = mi$lhs, item2 = mi$rhs, mi = mi$mi,
                    r_change = mi$sepc.all, p = p)
  out <- out[out$p < alpha & out$r_change > 0, ]
  out <- out[order(-out$mi), ]
  rownames(out) <- NULL
  out
}

# Merge pairs into groups, strongest first, without exceeding `max_size`.
pairs_to_groups <- function(pairs, max_size) {
  groups <- list()
  for (i in seq_len(nrow(pairs))) {
    pr <- c(pairs$item1[i], pairs$item2[i])
    hit <- which(vapply(groups, function(g) any(pr %in% g), logical(1)))
    merged <- unique(c(unlist(groups[hit]), pr))
    if (length(merged) > max_size) next
    if (length(hit)) groups <- groups[-hit]
    groups <- c(groups, list(merged))
  }
  groups
}

# ---- Descriptive statistics -------------------------------------------------

skewness <- function(x) {
  x <- x[!is.na(x)]
  d <- x - mean(x)
  mean(d^3) / mean(d^2)^1.5
}

kurtosis <- function(x) { # excess kurtosis: 0 for a normal distribution
  x <- x[!is.na(x)]
  d <- x - mean(x)
  mean(d^4) / mean(d^2)^2 - 3
}

cronbach_alpha <- function(x) {
  k <- ncol(x)
  if (k < 2L) return(NA_real_)
  v <- stats::cov(x, use = "pairwise.complete.obs")
  k / (k - 1) * (1 - sum(diag(v)) / sum(v))
}

item_rest <- function(x) {
  vapply(seq_along(x), function(i) {
    stats::cor(x[[i]], rowMeans(x[-i], na.rm = TRUE), use = "pairwise.complete.obs")
  }, numeric(1))
}

composite_reliability <- function(l) sum(l)^2 / (sum(l)^2 + sum(1 - l^2))
ave <- function(l) mean(l^2)

parallel_analysis <- function(data, n_sims = 100, quantile = .95) {
  r <- stats::cor(data, use = "pairwise.complete.obs")
  observed <- eigen(r, symmetric = TRUE, only.values = TRUE)$values
  n <- nrow(data)
  k <- ncol(data)
  sims <- replicate(n_sims, eigen(stats::cor(matrix(stats::rnorm(n * k), n, k)),
                                  symmetric = TRUE, only.values = TRUE)$values)
  cutoff <- apply(sims, 1, stats::quantile, probs = quantile)
  below <- which(observed <= cutoff)
  list(eigenvalues = observed, cutoff = cutoff,
       n_factors = if (length(below)) below[1] - 1L else k)
}

fmt <- function(x, digits = 2) {
  out <- formatC(x, format = "f", digits = digits)
  out <- sub("^-(0\\.0*)$", "\\1", out) # no "-0.00"
  out[is.na(x)] <- "--"
  out
}

fmt_p <- function(p) ifelse(!is.na(p) & p < .001, "< .001", fmt(p, 3))

print_table <- function(x, digits = 2) {
  num <- vapply(x, is.double, logical(1))
  x[num] <- lapply(x[num], fmt, digits = digits)
  print(x, row.names = FALSE, right = TRUE)
}

require_parcels <- function(p, arg = "parcels") {
  if (!inherits(p, "item_parcels")) {
    stop("`", arg, "` must be created by parcel_build().", call. = FALSE)
  }
}

check_model <- function(model, name) {
  if (!is.character(model) || !length(model)) {
    stop("`model` must be lavaan syntax in quotes.", call. = FALSE)
  }
  model <- paste(model, collapse = "\n")
  clean <- gsub("[#!][^\n]*", "", model)
  if (!name %in% syntax_vars(clean)) {
    stop("`model` never mentions `", name, "`. Use the name you gave to ",
         "parcel_build().", call. = FALSE)
  }
  if (grepl(paste0("(^|[\n;])\\s*", gsub(".", "\\.", name, fixed = TRUE),
                   "\\s*=~"), clean)) {
    stop("Leave the measurement line for `", name, "` out of `model`. ",
         "It is added for you.", call. = FALSE)
  }
  model
}

# lavaan arguments passed through `...`
check_dots <- function(args) {
  bad <- intersect(names(args), c("group", "cluster", "model", "data", "ordered"))
  if (length(bad)) {
    stop("Not supported in this version: ", toString(bad), call. = FALSE)
  }
  args
}
