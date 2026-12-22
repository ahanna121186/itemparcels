# itemparcels

Build, check, and compare item parcels for structural equation models in R.

The package puts into practice the recommendations in Williams, Hanna, and Smith
(2025), [*Methods and Theory for Using Parcels in Management
Research*](https://doi.org/10.1177/01492063251316479), *Journal of Management*.
Models are estimated with [lavaan](https://lavaan.ugent.be).

## Install

```r
install.packages("remotes")
remotes::install_github("ahanna121186/itemparcels")
```

## Use

```r
library(itemparcels)

# 1. List your items, grouped by dimension
dims <- list(
  procedural    = paste0("pj", 1:6),
  distributive  = paste0("dj", 1:6),
  interpersonal = paste0("ij", 1:6)
)

# 2. Look for item problems first
parcel_screen(justice, dims)

# 3. Build both types of parcels
het <- parcel_build(justice, dims, name = "fairness", type = "heterogeneous",
                    together = list(c("pj2", "pj5")))
hom <- parcel_build(justice, dims, name = "fairness", type = "homogeneous")

# 4. Check them
parcel_check(het)

# 5. Write the rest of your model and compare
model <- "
  commitment =~ com1 + com2 + com3 + com4
  commitment ~ fairness + tenure
"
parcel_compare(Heterogeneous = het, Homogeneous = hom, model = model, n_boot = 1000)

# 6. Two more sensitivity analyses
parcel_dimensions(het, model)    # is anything lost by combining dimensions?
parcel_variability(het, model)   # does item assignment matter?

# 7. Draft the write-up
parcel_report(het, parcel_check(het))
```

`justice` is a simulated data set that comes with the package. For a walkthrough
with output, run `vignette("itemparcels")`.

## Functions

| Function | Question it answers |
|---|---|
| `parcel_screen()` | Are these items ready to be parceled? |
| `parcel_build()` | Which items go in which parcel? |
| `parcel_check()` | Are the resulting parcels any good? |
| `parcel_compare()` | Would another kind of parcel change my results? |
| `parcel_dimensions()` | What do I lose by combining dimensions? |
| `parcel_variability()` | Do my results depend on how items were assigned? |
| `parcel_report()` | What do I need to tell readers? |

## Current limits

Multiple groups, clustered data, and ordered-categorical estimators are not
supported. Items are treated as continuous. To pool results over many random
assignments, see `poolMAlloc()` in [semTools](https://cran.r-project.org/package=semTools).
