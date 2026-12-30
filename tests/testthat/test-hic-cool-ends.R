# .cool/.mcool Hi-C tracks on views that reach a chromosome end: drawn from the
# matrix load_hic() read, as plotgardener's own read of the file runs past the
# chromosome there (in Rectangle style its wider margins do) and fails. The
# bundled mouse example's .mcool; runs everywhere.

mcool_svg <- function(proj, region, style) {
  fig <- pt_figure(proj, region = region, tracks = "HiC")
  fig$entries <- lapply(fig$entries, function(e) { e$hic_style <- style; e })
  f <- withr::local_tempfile(fileext = ".svg")
  suppressMessages(suppressWarnings(pt_save(fig, f)))
  paste(readLines(f, warn = FALSE), collapse = "\n")
}
# The mouse example's chr1, which its .mcool shares.
CHR1 <- 195154279
basal_mcool <- function() file.path(dirname(pt_example()), "hic", "Basal_HiC.mcool")
cool_load <- function(start, end) {
  # readCool() warns about a stretch with no contacts.
  suppressWarnings(load_hic(list(path = basal_mcool()), list(chrom = "chr1", start = start, end = end),
                            list(hic_norm = "NONE", hic_res_mode = "auto")))$data
}

test_that("a .mcool draws at both ends of a chromosome and over all of it, in every style", {
  proj <- pt_project(withr::local_tempdir(), pt_example())
  for (style in c("rectangle", "triangle", "square")) {
    for (region in c("chr1:1-3,000,000", "chr1:192,500,000-195,154,279", "chr1:1-195,154,279")) {
      svg <- mcool_svg(proj, region, style)
      expect_false(grepl("track failed", svg, fixed = TRUE), info = paste(style, region))
      expect_match(svg, "bins</text>", info = paste(style, region))
    }
  }
})

test_that("a .mcool view past the file's chromosome end says where it ends", {
  expect_error(cool_load(196000000, 197000000),
               "in this file chr1 ends at 195,154,279 bp, before this view.", fixed = TRUE)
})

# A .cool read fails when it ends after the last bin with a contact (the file's
# last chromosomes only). Made to fail so here, past 3 Mb.
test_that("a .mcool read ending past the last contact of the file ends at it instead", {
  real <- plotgardener::readCool
  testthat::local_mocked_bindings(readCool = function(...) {
    a <- list(...)
    if (a$chromend %/% a$resolution > 3000000 %/% a$resolution)
      stop("index exceeds HDF5-array dimension")
    do.call(real, a)   # not real(...): readCool() looks itself up by name
  }, .package = "plotgardener")
  # Up to 3 Mb there is nothing to find: the empty start of mouse chr1.
  d <- cool_load(1, CHR1)
  expect_identical(nrow(d$matrix), 0L)
  # A read that starts past it is just empty.
  expect_identical(nrow(cool_load(10000000, 20000000)$matrix), 0L)
})

test_that("more .cool bins than plotgardener draws from a matrix, at a chromosome end, say to zoom in", {
  testthat::local_mocked_bindings(readCoolBpResolutions = function(file) 5000, .package = "plotgardener")
  expect_error(cool_load(1, CHR1),
               "too many 5,000 bp bins to draw this near a chromosome end: zoom in to under 5,000,000 bp wide.",
               fixed = TRUE)
  # Away from the ends the file itself is drawn, as before; under 5 Mb, the matrix.
  expect_false(cool_load(100000000, 106000000)$from_matrix)
  expect_true(cool_load(1, 5000000)$from_matrix)
})

# Test data: a real .cool with chromosomes named "1", "2", ... and 1 Mb bins.
test_that("a .cool with bare chromosome names draws a wide view in Rectangle style (human dataset)", {
  skip_if_not(PT_TEST_DATA_AVAILABLE, "PlotTrellis test fixture data not available on this machine")
  path <- file.path(DATA_ROOT, "hic_test", "hg38_LEUK_HEK_1Mb.cool")
  skip_if_not(file.exists(path))
  settings <- test_settings("human", list(hic_norm = "NONE"))
  spec <- single_track("hic", test_rows("human")[["GM12878"]], settings = settings)
  spec$path <- path
  spec$hic_style <- "rectangle"
  region <- list(chrom = "chr2", start = 50000000, end = 150000000, gene = NA_character_)
  f <- withr::local_tempfile(fileext = ".svg")
  suppressMessages(suppressWarnings(
    render_all(list(spec), region, settings, device_fn = function(w, h) svglite::svglite(f, width = w, height = h))))
  grDevices::dev.off()
  svg <- paste(readLines(f, warn = FALSE), collapse = "\n")
  expect_false(grepl("track failed", svg, fixed = TRUE))
  # Contact cells, not only the colour key: 100 bins across the view.
  expect_gt(length(gregexpr("<rect|<polygon", svg)[[1]]), 2000)
})
