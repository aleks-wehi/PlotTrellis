# The "Settings" vignette lists every display setting with its default, so it cannot drift from
# the package.

test_that("the Settings page lists every display setting once, with its real default", {
  f <- testthat::test_path("..", "..", "vignettes", "settings.Rmd")
  skip_if_not(file.exists(f), "vignette source not available (installed package)")
  rows <- grep("^\\| `", readLines(f, warn = FALSE), value = TRUE)
  cells <- strsplit(sub("^\\| ", "", rows), " | ", fixed = TRUE)
  shown <- setNames(vapply(cells, `[`, "", 2), gsub("`", "", vapply(cells, `[`, "", 1)))
  defaults <- .pt_display_defaults()
  expect_setequal(names(shown), names(defaults))
  expect_false(anyDuplicated(names(shown)) > 0)
  for (k in names(defaults)) {
    d <- defaults[[k]]
    # An unset (NULL) default is "auto" or "none", without code marks: not a value to type.
    if (is.null(d)) expect_true(shown[[k]] %in% c("auto", "none"), info = k)
    else expect_identical(shown[[k]], paste0("`", d, "`"), info = k)
  }
})
