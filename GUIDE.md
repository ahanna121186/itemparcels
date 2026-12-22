# Working on this package: a guide for first-time package authors

An R package is a folder with a fixed layout. You edit files in it, and a few
commands turn it into something people can install.

## What the files are

| File or folder | What it is |
|---|---|
| `DESCRIPTION` | Title, version, authors, license, packages it needs |
| `R/` | The functions. Lines starting with `#'` become the help pages |
| `man/`, `NAMESPACE` | Made automatically from `R/`. Never edit by hand |
| `data/`, `data-raw/` | The example data, and the script that simulated it |
| `vignettes/` | The step-by-step tutorial |
| `tests/` | Automatic checks that the results are right |
| `README.md` | The front page on GitHub |
| `inst/CITATION` | What `citation("itemparcels")` prints |

## One-time setup

1. Install R and RStudio. On Windows also install Rtools; on a Mac run
   `xcode-select --install` in Terminal.
2. In R: `install.packages(c("devtools", "usethis", "lavaan", "testthat", "knitr", "rmarkdown"))`
3. Double-click `itemparcels.Rproj` to open the package in RStudio.

## Fill in before you share it

- `DESCRIPTION`: if you add co-authors, copy the `person(...)` entry and wrap them all in `c(...)`.
- `inst/CITATION`: add the volume, issue, and pages of the article.

## The everyday loop

```r
devtools::load_all()    # load your edits so you can try them
devtools::document()    # rebuild help pages after changing #' lines
devtools::test()        # run the tests (about a minute)
devtools::check()       # full inspection; aim for 0 errors, 0 warnings, 0 notes
```

## Put it on GitHub

1. Make a free account at github.com.
2. In R, run `usethis::create_github_token()`, then `gitcreds::gitcreds_set()` and
   paste the token when asked.
3. Run `usethis::use_git()`, then `usethis::use_github()`.

People can then install it with
`remotes::install_github("YOUR-GITHUB-NAME/itemparcels")`. The file in
`.github/workflows` tests the package on Windows, Mac, and Linux after every change.

## Put it on CRAN (later, optional)

CRAN is where `install.packages()` looks. Let some colleagues use the GitHub version
first. Then:

1. Check that the name is free: `available.packages()["itemparcels", ]` should give
   an error.
2. Run `devtools::check_win_devel()` and fix anything it reports.
3. Run `devtools::release()` and answer its questions.

A volunteer reviews each new package, and requests for small changes are normal.

## Changing the version

Run `usethis::use_version()` and add a line to `NEWS.md` saying what changed. Ask
users to report the version in their papers.
