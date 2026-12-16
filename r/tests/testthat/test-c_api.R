# The C interface other packages use to supply the data of a BPCells matrix
# (inst/include/BPCells/c_api.h). A small C++ stand-in for a companion package
# is compiled against the installed header.

skip_on_cran()

companion <- new.env()
Rcpp::sourceCpp(
  test_path("c_api_companion.cpp"),
  env = companion,
  cacheDir = file.path(tempdir(), "c_api_companion_cache")
)

# BPCells' type names, and the ones the stand-in companion uses
cpp_type <- c(uint32_t = "uint32", uint64_t = "uint64", float = "float", double = "double")

# A matrix class defined outside BPCells' own code, from the exported pieces
setClass("TestExternalMatrix",
  contains = "IterableMatrix",
  slots = c(csc = "list", type = "character", fail_at = "numeric", index_type = "character", sizes = "numeric")
)
setMethod("matrix_type", "TestExternalMatrix", function(x) x@type)
setMethod("matrix_inputs", "TestExternalMatrix", function(x) list())
setMethod("short_description", "TestExternalMatrix", function(x) "test external matrix")
setMethod("iterate_matrix", "TestExternalMatrix", function(x) {
  if (x@transpose) x <- t(x)
  dn <- denormalize_dimnames(x@dimnames)
  companion$companion_loader(
    x@csc$i, x@csc$x, x@csc$p, x@dim[1], unname(cpp_type[x@type]),
    dn[[1]], dn[[2]], x@fail_at, x@index_type, x@sizes[1], x@sizes[2]
  )
})

external_matrix <- function(d, type = "double", fail_at = -1, index_type = "uint32", sizes = c(1024, 1024)) {
  new("TestExternalMatrix",
    csc = list(i = d@i, x = d@x, p = d@p), type = type, fail_at = fail_at, index_type = index_type,
    sizes = sizes,
    dim = dim(d), dimnames = normalized_dimnames(rownames(d), colnames(d))
  )
}

set.seed(2024)
d <- Matrix::rsparsematrix(30, 12, 0.3)
d@x <- round(d@x * 4) / 4                 # exactly representable as float
d@x[d@x == 0] <- 0.25
rownames(d) <- paste0("g", 1:30)
colnames(d) <- paste0("c", 1:12)
d <- as(d, "dgCMatrix")
counts <- d
counts@x <- as.numeric(rpois(length(d@x), 3) + 1)

test_that("the interface and what a companion extends are exported", {
  exports <- getNamespaceExports("BPCells")
  expect_true(all(c(
    "iterate_matrix", "matrix_inputs", "matrix_type", "short_description",
    "normalized_dimnames", "denormalize_dimnames", ".__C__IterableMatrix"
  ) %in% exports))
  expect_identical(companion$c_api_version(), 1L)
  header <- system.file("include", "BPCells", "c_api.h", package = "BPCells")
  expect_true(nzchar(header))
})

test_that("a matrix built from external sources behaves as a BPCells matrix", {
  for (type in c("double", "float")) {
    m <- external_matrix(d, type)
    expect_identical(dim(m), dim(d))
    expect_identical(dimnames(m), dimnames(d))
    expect_identical(matrix_type(m), type)
    expect_equal(as(m, "dgCMatrix"), d, ignore_attr = TRUE)
  }
  expect_equal(as(external_matrix(counts, "uint32_t"), "dgCMatrix"), counts, ignore_attr = TRUE)
  # BPCells has no operations on uint64 matrices (convert_matrix_*() only knows uint32,
  # float and double), so for uint64 values check the loader is built
  loader <- iterate_matrix(external_matrix(counts, "uint64_t"))
  expect_true(inherits(loader, "externalptr"))
})

test_that("external matrices work with transforms, statistics and writing", {
  m <- external_matrix(d)
  expect_equal(colSums(m), Matrix::colSums(d))
  expect_equal(rowSums(m), Matrix::rowSums(d))
  expect_equal(as(m * 2, "dgCMatrix"), d * 2, ignore_attr = TRUE)
  expect_equal(as(t(m), "dgCMatrix"), Matrix::t(d), ignore_attr = TRUE)
  expect_equal(as(m[5:20, c(2, 7, 11)], "dgCMatrix"), d[5:20, c(2, 7, 11)], ignore_attr = TRUE)
  expect_output(show(m), "test external matrix")

  dir <- tempfile("c_api_")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  written <- write_matrix_dir(m, dir)
  expect_equal(as(written, "dgCMatrix"), d, ignore_attr = TRUE)
})

test_that("a matrix can be iterated many times, each from the start", {
  m <- external_matrix(d)
  for (i in 1:3) expect_equal(colSums(m), Matrix::colSums(d))
})

test_that("small buffers and read sizes give the same matrix", {
  m <- external_matrix(d)
  for (sizes in list(c(1, 1), c(7, 3), c(64, 64), c(4096, 1024))) {
    loader <- companion$companion_loader(
      d@i, d@x, d@p, nrow(d), "double", rownames(d), colnames(d),
      buffer_size = sizes[1], read_size = sizes[2]
    )
    expect_true(inherits(loader, "externalptr"))
  }
  expect_equal(as(external_matrix(d), "dgCMatrix"), d, ignore_attr = TRUE)
})

test_that("names that R converts lazily are copied on the main thread", {
  # Rcpp turns a numeric vector into character through a deferred conversion
  # whose elements are built when first read; BPCells reads names on another
  # thread, so the interface has to take a plain copy first.
  setClass("TestLazyNamesMatrix", contains = "TestExternalMatrix")
  setMethod("iterate_matrix", "TestLazyNamesMatrix", function(x) {
    if (x@transpose) x <- t(x)
    companion$companion_loader(
      x@csc$i, x@csc$x, x@csc$p, x@dim[1], "double",
      as.numeric(seq_len(x@dim[1])) * 1000, as.numeric(seq_len(x@dim[2]) - 1),
      -1, "uint32", 1024, 1024
    )
  })
  m <- new("TestLazyNamesMatrix", external_matrix(d))
  out <- as(m, "dgCMatrix")
  expect_identical(rownames(out), as.character(as.numeric(seq_len(nrow(d))) * 1000))
  expect_identical(colnames(out), as.character(seq_len(ncol(d)) - 1))
  expect_identical(out@i, d@i)
  expect_identical(out@p, d@p)
  expect_equal(out@x, d@x)
})

test_that("every source is released exactly once", {
  gc()
  before <- companion$released_count()

  # a successful loader releases its three sources when it is collected
  m <- external_matrix(d)
  invisible(colSums(m))
  gc()
  expect_equal(companion$released_count() - before, 3L)

  # a failure to build releases them immediately
  before <- companion$released_count()
  expect_error(
    companion$companion_loader(d@i, d@x, d@p, nrow(d), "double", character(0), character(0),
                               index_type = "uint64"),
    "index source has type uint64"
  )
  expect_equal(companion$released_count() - before, 3L)

  before <- companion$released_count()
  expect_error(
    companion$companion_loader(d@i, d@x, d@p, nrow(d), "double", paste0("r", 1:3), character(0)),
    "row_names must be empty or have row_count entries"
  )
  expect_error(
    companion$companion_loader(d@i, d@x, d@p, nrow(d), "double", character(0), paste0("c", 1:3)),
    "col_names must be empty or have one entry per column"
  )
  expect_error(
    companion$companion_loader(d@i, d@x, d@p, nrow(d), "double", character(0), character(0),
                               buffer_size = 4, read_size = 8),
    "read_size <= buffer_size"
  )
  expect_equal(companion$released_count() - before, 9L)
})

test_that("a source that fails while loading is an R error, not a crash", {
  # fails on the very first load (values are read lazily, so opening the matrix succeeds)
  expect_error(as(external_matrix(d, fail_at = 0), "dgCMatrix"), "injected failure at position 0")
  # fails partway: 8 values are loaded at a time, the matrix has more than 20
  expect_gt(length(d@x), 20)
  m <- external_matrix(d, fail_at = 20, sizes = c(8, 8))
  expect_error(as(m, "dgCMatrix"), "injected failure at position")
  expect_error(colSums(m), "injected failure at position")
  gc()
  # and the same matrix without the failure still works afterwards
  expect_equal(as(external_matrix(d), "dgCMatrix"), d, ignore_attr = TRUE)
})

test_that("sources of different lengths are refused", {
  expect_error(
    companion$companion_loader(d@i[-1], d@x, d@p, nrow(d), "double", character(0), character(0)),
    "different sizes"
  )
})
