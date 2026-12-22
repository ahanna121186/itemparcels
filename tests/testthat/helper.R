dims <- list(procedural = paste0("pj", 1:6), distributive = paste0("dj", 1:6),
             interpersonal = paste0("ij", 1:6))
model <- "
  commitment =~ com1 + com2 + com3 + com4
  commitment ~ fairness + tenure
"
build <- function(type = "heterogeneous", ...) {
  parcel_build(justice, dims, name = "fairness", type = type, ...)
}

# Data whose sample covariance matrix equals `sigma` exactly.
exact_data <- function(sigma, n = 500) {
  z <- withr_seed(1, matrix(rnorm(n * ncol(sigma)), n))
  z <- scale(z, scale = FALSE)
  z <- z %*% solve(chol(cov(z)))
  x <- as.data.frame(z %*% chol(sigma))
  names(x) <- colnames(sigma)
  x
}
withr_seed <- function(seed, code) itemparcels:::with_seed(seed, code)

# Nine items, three dimensions. Each item = a * general + b * specific + error.
# Outcome = g * general + s * (sum of the three specifics) + error.
population <- function(a, b, g, s) {
  l <- rbind(cbind(a, kronecker(diag(3), matrix(b, 3, 1))), c(g, s, s, s))
  sigma <- l %*% t(l)
  diag(sigma) <- 1
  n <- c(paste0(rep(c("a", "b", "c"), each = 3), 1:3), "y")
  dimnames(sigma) <- list(n, n)
  sigma
}
