# The AI prompt (inst/ai_prompt.md, then the text of the guides, shown in the "Quick quick
# start" vignette) must keep up with the package, so it cannot drift.

prompt_text <- function() {
  f <- system.file("ai_prompt.md", package = "PlotTrellis")
  expect_true(nzchar(f))
  paste(readLines(f, warn = FALSE), collapse = "\n")
}

vignette_file <- function(name) {
  f <- testthat::test_path("..", "..", "vignettes", name)
  skip_if_not(file.exists(f), "vignette sources not available (installed package)")
  readLines(f, warn = FALSE)
}

# The prompt as the vignette prints it: runs the vignette's own chunk where it is built.
full_prompt <- function() {
  src <- vignette_file("quick-quick-start.Rmd")
  from <- grep("^```\\{r ai-prompt", src)
  to <- grep("^```$", src)
  code <- src[(from + 1):(min(to[to > from]) - 1)]
  old <- setwd(testthat::test_path("..", "..", "vignettes"))
  on.exit(setwd(old))
  paste(capture.output(eval(parse(text = code), new.env())), collapse = "\n")
}

test_that("the whole prompt names every data type and file extension the app reads", {
  txt <- full_prompt()
  for (type in DATA_TYPE_VOCAB) expect_true(grepl(paste0("`", type, "`"), txt, fixed = TRUE), info = type)
  # Every extension in the wizard's file patterns, e.g. "\\.(bw|bigWig)$" gives bw and bigWig.
  exts <- unique(unlist(lapply(WIZARD_DATA_TYPES, function(d)
    strsplit(sub("^\\\\\\.\\(([^)]*)\\).*$", "\\1", d$ext), "|", fixed = TRUE)[[1]])))
  expect_gt(length(exts), 8)
  for (e in exts) expect_true(grepl(paste0("\\b", e, "\\b"), txt, ignore.case = TRUE), info = paste("extension:", e))
  expect_match(txt, "quant.sf", fixed = TRUE)     # quantdir is the folder holding it
})

test_that("the whole prompt is the instructions, every guide as plain text, then the start line", {
  txt <- full_prompt()
  expect_true(startsWith(txt, "You are helping someone use PlotTrellis"))
  expect_length(gregexpr("=== GUIDE: [^\n]+ ===", txt)[[1]], 6)
  expect_true(endsWith(txt, "ask the four questions."))
  # Nothing of the pages' own machinery is left in it.
  for (left in c("VignetteIndexEntry", "<style>", "<script>", "knitr::", "```{r"))
    expect_false(grepl(left, txt, fixed = TRUE), info = left)
  # The guides' code is: a call only shown in each.
  expect_match(txt, "run_plottrellis(", fixed = TRUE)
  expect_match(txt, "pt_save(", fixed = TRUE)
})

test_that("the instructions ask for the goal first and quote messages the package gives", {
  txt <- prompt_text()
  expect_match(txt, "1. What would you like to see?", fixed = TRUE)
  for (step in c("STEP 1: INSTALL", "STEP 2: WRITE samples.txt", "STEP 3: OPEN IT", "STEP 4: MAKE THE FIGURE"))
    expect_true(grepl(step, txt, fixed = TRUE), info = step)
  expect_match(txt, 'run_plottrellis(project_dir = "my-project",', fixed = TRUE)
  expect_false(grepl("[^\\x01-\\x7F]", txt, perl = TRUE))  # project rule: ASCII only, no em dash
  code <- paste(unlist(lapply(ls(asNamespace("PlotTrellis"), all.names = TRUE), function(n) {
    f <- get(n, asNamespace("PlotTrellis"))
    if (is.function(f)) deparse(f)
  })), collapse = "\n")
  for (msg in c("Unrecognized type prefix", "Malformed header column", "does not resolve to a file",
                "already holds a project", "genome_label must be the exact UCSC genome-build id",
                "Couldn't fetch chromosome lengths", "look like Ensembl"))
    expect_true(grepl(msg, txt, fixed = TRUE) && grepl(msg, code, fixed = TRUE), info = msg)
})
