# A .hic cut short (an interrupted download) says so in its track instead of
# drawing an empty map. Made here: a version 8 .hic of a few hundred bytes, one
# 1 Mb matrix for chr1 and none for chr2. Runs everywhere.

tiny_hic <- function(path) {
  int <- function(x) writeBin(as.integer(x), raw(), size = 4, endian = "little")
  int64 <- function(x) c(int(x), int(0))
  short <- function(x) writeBin(as.integer(x), raw(), size = 2, endian = "little")
  float <- function(x) writeBin(x, raw(), size = 4, endian = "little")
  str <- function(x) c(charToRaw(x), as.raw(0))
  # Bins 1, 2 and 3: (x, count) pairs per row y.
  block <- memCompress(c(int(3), int(0), int(0), as.raw(0), as.raw(1), short(2),
                         short(1), short(1), short(1), short(5),
                         short(2), short(2), short(1), short(3), short(2), short(7)),
                       "gzip")
  chroms <- c(int(3), str("All"), int(15000), str("chr1"), int(10000000),
              str("chr2"), int(5000000))
  header <- function(footer) c(str("HIC"), int(8), int64(footer), str("mm39"), int(0), chroms,
                               int(1), int(1000000), int(0))
  at <- length(header(0))   # the matrix record follows the header
  matrix_record <- function(block_at) c(
    int(1), int(1), int(1), str("BP"), int(0), float(15), float(3), float(0), float(0),
    int(1000000), int(1000), int(1), int(1), int(0), int64(block_at), int(length(block)))
  block_at <- at + length(matrix_record(0))
  footer_at <- block_at + length(block)
  index <- c(int(1), str("1_1"), int64(at), int(length(matrix_record(0))), int(0))
  writeBin(c(header(footer_at), matrix_record(block_at), block,
             int(length(index)), index, int(0), int(0)), path)
  list(footer_at = footer_at, size = file.size(path))
}

tiny_read <- function(path, chrom = "chr1") {
  load_hic(list(path = path), list(chrom = chrom, start = 0, end = 5000000),
           list(hic_norm = "NONE", hic_res_mode = "auto"))$data
}

test_that("a good .hic reads; a chromosome it has no map for is still just empty", {
  f <- withr::local_tempfile(fileext = ".hic")
  tiny_hic(f)
  expect_identical(sort(as.numeric(tiny_read(f)$matrix$counts)), c(3, 5, 7))
  expect_identical(nrow(tiny_read(f, "chr2")$matrix), 0L)
})

test_that("a .hic cut short says it is incomplete, instead of reading as no contacts", {
  f <- withr::local_tempfile(fileext = ".hic")
  full <- tiny_hic(f)
  bytes <- readBin(f, "raw", full$size)
  cut <- withr::local_tempfile(fileext = ".hic")
  # Before the footer, inside the footer's length, and inside its index.
  for (n in c(full$footer_at - 10, full$footer_at + 2, full$footer_at + 10)) {
    writeBin(bytes[seq_len(n)], cut)
    expect_error(tiny_read(cut), "this file is incomplete (cut short), copy or download it again: ",
                 fixed = TRUE, info = as.character(n))
  }
})
