#' itemparcels: build, check, and compare item parcels
#'
#' The functions all start with `parcel_` and are meant to be used in order:
#'
#' 1. [parcel_screen()] looks for item problems before you parcel.
#' 2. [parcel_build()] creates the parcels.
#' 3. [parcel_check()] evaluates the parcels you created.
#' 4. [parcel_compare()] fits the same structural model with competing parcels.
#' 5. [parcel_dimensions()] asks what is lost by using one latent variable
#'    in place of separate dimensions.
#' 6. [parcel_variability()] asks whether results depend on which items went
#'    into which parcel.
#' 7. [parcel_report()] drafts the text reviewers need to see.
#'
#' @references
#' Williams, L. J., Hanna, A. A., & Smith, T. A. (2025). Methods and theory for
#' using parcels in management research: An overview and guide for improved
#' analysis. *Journal of Management*. \doi{10.1177/01492063251316479}
#'
#' @keywords internal
"_PACKAGE"
