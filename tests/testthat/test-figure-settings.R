# pt_figure()'s settings argument: changes that figure only, draws what the same samples.txt line
# draws, reaches the exported script, and stops on anything it could not honour.

cfg <- .pt_display_defaults()

test_that("every display setting can be set, and only the ones given change", {
  other <- list(font = "Helvetica", fontsize = 10, page_w = 7, chr_fmt = "plain", show_track_axes = FALSE,
                show_title = FALSE, show_scale_bar = FALSE, hic_norm = "NONE", hic_style = "triangle",
                hic_colour_scale = "log", zrange_cap = "p90", atac_height = 1.5, hic_height = 3,
                hic_res_mode = "fixed", hic_max_bins_per_view = 200, hic_resolution = 10000,
                gene_flank_pct = 50, min_junction_support = 5, min_display_tpm = 2, arc_clip_partial = TRUE,
                junction_height = 1.2, diff_colour_lo = "navy", diff_colour_hi = "#AA0000",
                junction_opacity_cap = 3, diff_shared_alpha = 0.5, reference_colour = "#111111",
                comparison_colour = "#222222")
  expect_setequal(names(other), setdiff(names(cfg), "uniprot_reviewed_only"))   # a new setting must be added here
  expect_identical(.pt_figure_cfg(cfg, other)[names(other)], other)
  one <- .pt_figure_cfg(cfg, list(fontsize = 10))
  expect_identical(one[names(one) != "fontsize"], cfg[names(cfg) != "fontsize"])
  expect_identical(.pt_figure_cfg(cfg, NULL), cfg)
  expect_identical(.pt_figure_cfg(cfg, list()), cfg)
})

test_that("NULL gives the default back, and \"auto\" is a Colour max", {
  changed <- .pt_figure_cfg(cfg, list(zrange_cap = 50, fontsize = 12))
  back <- .pt_figure_cfg(changed, list(zrange_cap = NULL, fontsize = NULL))
  expect_identical(back, cfg)
  expect_null(.pt_figure_cfg(changed, list(zrange_cap = "auto"))$zrange_cap)
})

test_that("a setting that can't be used stops, naming it", {
  bad <- function(s, msg) expect_error(.pt_figure_cfg(cfg, s), msg, fixed = TRUE, info = names(s)[1])
  bad(list(font_size = 10), "no setting called 'font_size'")
  bad(list(gtf_path = "x.gtf"), "no setting called 'gtf_path'")
  bad(list(10), "give a named list")
  bad(c(fontsize = 10), "give a named list")
  bad("extra", "give a named list")
  bad(list(fontsize = 10, fontsize = 12), "'fontsize' is given twice")
  bad(list(uniprot_reviewed_only = TRUE), "Gene info panel, not figures")
  bad(list(fontsize = "10"), "'fontsize' must be a whole number above 0")
  bad(list(fontsize = 9.5), "'fontsize' must be a whole number above 0")
  bad(list(page_w = 0), "'page_w' must be a number above 0")
  bad(list(page_w = NA), "'page_w' must be a number above 0")
  bad(list(atac_height = c(1, 2)), "'atac_height' must be a number above 0")
  bad(list(gene_flank_pct = -1), "'gene_flank_pct' must be a number, 0 or above")
  bad(list(diff_shared_alpha = 2), "'diff_shared_alpha' must be a number from 0 to 1")
  bad(list(hic_colour_scale = "Log"), "'hic_colour_scale' must be one of \"linear\", \"log\"")
  bad(list(zrange_cap = "p99"), "'zrange_cap' must be \"max\", \"p95\", \"p90\" or a number above 0")
  bad(list(zrange_cap = 0), "'zrange_cap' must be")
  bad(list(show_title = "yes"), "'show_title' must be TRUE or FALSE")
  bad(list(diff_colour_lo = "blu"), "'diff_colour_lo' must be a colour")
  bad(list(hic_norm = ""), "'hic_norm' must be a name")
  bad(list(hic_resolution = 10000), "only used with hic_res_mode = \"fixed\"")
  # The project may already be on fixed.
  fixed <- .pt_figure_cfg(cfg, list(hic_res_mode = "fixed"))
  expect_identical(.pt_figure_cfg(fixed, list(hic_resolution = 10000))$hic_resolution, 10000)
})

test_that("settings draws what the samples.txt line draws, for that figure only, and is in the script", {
  skip_if_not_installed("org.Mm.eg.db")
  src <- pt_example()
  lines <- readLines(src)
  full <- function(key) {   # the example's relative paths, from another folder
    i <- grep(paste0("^#\\s*", key, ":"), lines)
    p <- trimws(sub("^[^:]*:", "", lines[i]))
    lines[i] <<- paste0("# ", key, ": ", normalizePath(file.path(dirname(src), p), winslash = "/"))
  }
  full("data_root"); full("gtf_path")
  dir <- tempfile("pt-settings-"); dir.create(dir)
  add <- c("# hic_res_mode: fixed", "# hic_resolution: 10000", "# zrange_cap: p90", "# fontsize: 10",
           "# diff_colour_hi: red")
  mine <- list(hic_res_mode = "fixed", hic_resolution = 10000, zrange_cap = "p90", fontsize = 10,
               diff_colour_hi = "red")
  writeLines(lines, file.path(dir, "plain.txt")); writeLines(c(add, lines), file.path(dir, "set.txt"))
  plain <- suppressWarnings(pt_project(file.path(dir, "a"), file.path(dir, "plain.txt")))
  set <- suppressWarnings(pt_project(file.path(dir, "b"), file.path(dir, "set.txt")))
  draw <- function(proj, ...) {
    fig <- pt_figure(proj, region = "chr2:165,340,001-165,710,000", tracks = c("HiC", "ATAC_diff", "genes"),
                     comparison = c("LP", "Basal"), ...)
    f <- tempfile(fileext = ".png")
    pt_save(fig, f, dpi = 60)
    list(fig = fig, md5 = unname(tools::md5sum(f)))
  }
  before <- draw(plain); given <- draw(plain, settings = mine); header <- draw(set)
  expect_identical(given$md5, header$md5)
  expect_false(given$md5 == before$md5)
  expect_identical(draw(plain)$md5, before$md5)    # the project is unchanged
  s <- tempfile(fileext = ".R")
  pt_script(given$fig, s)
  expect_true(any(grepl("^\\s*zrange_cap = \"p90\"", readLines(s))))
})
