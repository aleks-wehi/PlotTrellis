# Bug 135a: a window whose genes have no OrgDb entry (another species' genome, or a few
# unmapped genes on their own) stopped the gene and transcript tracks with AnnotationDbi's
# "None of the keys entered are valid keys for 'ENSEMBL'". They are named by gene ID there.

# A project on a made-up Ensembl GTF: two genes unknown to org.Mm.eg.db near the start of
# chromosome "3", one known to it (Gnai3's ID) further along.
unmapped_project <- function(env = parent.frame()) {
  skip_if_not_installed("org.Mm.eg.db")
  skip_if_not_installed("txdbmaker")
  dir <- tempfile("pt-unmapped-")
  dir.create(dir)
  gene <- function(id, name, at) {
    attrs <- sprintf('gene_id "%s"; transcript_id "%s"; gene_name "%s"; transcript_name "%s-201";',
                     id, sub("G", "T", id), name, name)
    paste("3", "ensembl", c("gene", "transcript", "exon"), at, at + 1000, ".", "+", ".", attrs, sep = "\t")
  }
  writeLines(c(gene("ENSDARG00000000001", "aaa1", 1000), gene("ENSDARG00000000002", "aaa2", 3000),
               gene("ENSMUSG00000000001", "bbb1", 50000)), file.path(dir, "a.gtf"))
  writeLines("chr3\t1200\t1400", file.path(dir, "peaks.bed"))
  writeLines(c("# data_root: .", "# gtf_path: a.gtf", "# orgdb: org.Mm.eg.db", "# genome_label: mm39",
               "condition\tcolour\tbed:peaks", "wt\t#1b9e77\tpeaks.bed"), file.path(dir, "samples.txt"))
  local_mocked_bindings(build_chrom_sizes = function(genome_label, out_path) saveRDS(c(chr3 = 100000L), out_path),
                        .env = env)
  suppressMessages(pt_project(file.path(dir, "project"), file.path(dir, "samples.txt")))
}

# The text drawn in the figure.
drawn_text <- function(fig) {
  svg <- tempfile(fileext = ".svg")
  pt_save(fig, svg)
  xml <- paste(readLines(svg), collapse = "\n")
  gsub("<[^>]+>", "", regmatches(xml, gregexpr("<text[^>]*>[^<]*</text>", xml))[[1]])
}

test_that("gene and transcript tracks name genes by ID where the OrgDb has none in the window", {
  p <- unmapped_project()
  txt <- drawn_text(pt_figure(p, region = "chr3:500-6000", tracks = "genes"))
  expect_identical(grep("track failed", txt, value = TRUE), character(0))
  expect_true(all(c("ENSDARG00000000001", "ENSDARG00000000002") %in% txt))

  txt <- drawn_text(pt_figure(p, "aaa1", tracks = c("genes", "transcripts_all")))
  expect_identical(grep("track failed", txt, value = TRUE), character(0))
  expect_true("ENSDARG00000000001" %in% txt)
  expect_true("aaa1-201" %in% txt)
})

test_that("a window with a gene the OrgDb has is named by symbol, as before", {
  p <- unmapped_project()
  txt <- drawn_text(pt_figure(p, region = "chr3:500-60000", tracks = "genes"))
  expect_true("Gnai3" %in% txt)
  expect_false(any(grepl("ENS", txt)))
})

test_that("the naming column follows the genes plotgardener would look up in the window", {
  p <- unmapped_project()
  anno <- .pt_annotation(p$render_cfg)
  column <- function(start, end, chrom = "chr3")
    .pt_gene_label_column(anno, chrom, start, end)
  expect_identical(column(500, 6000), "GENEID")
  expect_identical(column(500, 49999), "GENEID")
  expect_identical(column(500, 50000), "SYMBOL")
  # No gene in the window, or an unknown chromosome: unchanged.
  expect_identical(column(10000, 20000), "SYMBOL")
  expect_identical(column(500, 6000, "chr9"), "SYMBOL")
})

test_that("an OrgDb with no Ensembl IDs at all names genes by ID", {
  p <- unmapped_project()
  .pt_close_txdbs()  # forget the IDs already read
  local_mocked_bindings(keys = function(x, ...) stop("Invalid keytype: ENSEMBL"), .package = "AnnotationDbi")
  expect_identical(.pt_gene_label_column(.pt_annotation(p$render_cfg), "chr3", 500, 60000), "GENEID")
  .pt_close_txdbs()
})

test_that("the downloaded script names them by ID too", {
  p <- unmapped_project()
  out <- tempfile("pt-unmapped-script-")
  dir.create(out)
  pt_script(pt_figure(p, region = "chr3:500-6000", tracks = "genes"), file.path(out, "figure.R"))
  old <- setwd(out)
  on.exit(setwd(old))
  withr::local_envvar(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  log <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", "figure.R"), stdout = TRUE, stderr = TRUE)
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  svg <- paste(readLines(list.files(out, "\\.svg$", full.names = TRUE)), collapse = "\n")
  expect_match(svg, ">ENSDARG00000000001<", fixed = TRUE)
  expect_no_match(svg, "track failed", fixed = TRUE)
})
