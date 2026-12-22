# Creates the simulated `justice` data. Run from the package folder.
set.seed(2025)
n <- 450
general <- rnorm(n)
tenure <- pmax(0.5, round(rgamma(n, shape = 2, scale = 3), 1))
z_tenure <- as.numeric(scale(tenure))

specific <- replicate(3, rnorm(n))
dimension <- sweep(specific * sqrt(1 - .75^2), 1, general * .75, `+`)

loads <- c(.82, .76, .72, .68, .64, .58)
make_items <- function(f, loads, prefix, shared = NULL) {
  x <- vapply(loads, function(l) l * f + sqrt(1 - l^2) * rnorm(length(f)),
              numeric(length(f)))
  colnames(x) <- paste0(prefix, seq_along(loads))
  x
}
pj <- make_items(dimension[, 1], loads[c(1, 3, 5, 2, 4, 6)], "pj")
dj <- make_items(dimension[, 2], loads[c(2, 1, 4, 6, 3, 5)], "dj")
ij <- make_items(dimension[, 3], loads[c(3, 5, 1, 4, 2, 6)], "ij")
extra <- rnorm(n)
pj[, "pj2"] <- pj[, "pj2"] + .40 * extra
pj[, "pj5"] <- pj[, "pj5"] + .40 * extra

commitment <- as.numeric(.35 * general + specific %*% c(.10, .06, .12) +
                           .12 * z_tenure + .88 * rnorm(n))
helping <- .35 * commitment + .12 * general + .90 * rnorm(n)
com <- make_items(as.numeric(scale(commitment)), c(.80, .75, .70, .66), "com")
hlp <- make_items(as.numeric(scale(helping)), c(.78, .72, .70), "help")

to_likert <- function(x) pmin(7, pmax(1, round(4.6 + 1.25 * x)))
justice <- data.frame(apply(cbind(pj, dj, ij, com, hlp), 2, to_likert),
                      tenure = tenure)
save(justice, file = "data/justice.rda", compress = "xz", version = 2)
