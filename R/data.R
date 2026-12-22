#' Simulated organizational justice survey
#'
#' Artificial data for practicing with the package. These are **not real survey
#' responses**. The 18 justice items measure three related dimensions, each of
#' which also carries its own specific variance. Items `pj2` and `pj5` were built
#' to share a little extra variance, so that [parcel_screen()] has something to
#' find.
#'
#' @format A data frame with 450 rows and 26 columns. All items use a 1-7 scale.
#' \describe{
#'   \item{pj1, pj2, pj3, pj4, pj5, pj6}{procedural justice}
#'   \item{dj1, dj2, dj3, dj4, dj5, dj6}{distributive justice}
#'   \item{ij1, ij2, ij3, ij4, ij5, ij6}{interpersonal justice}
#'   \item{com1, com2, com3, com4}{organizational commitment}
#'   \item{help1, help2, help3}{helping behavior}
#'   \item{tenure}{years with the organization}
#' }
#' @source Simulated; see `data-raw/justice.R` in the package source.
"justice"
