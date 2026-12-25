# What a companion package needs from BPCells: the pieces of the matrix class
# it extends (exported from R), and the C++ headers it builds a matrix loader
# from (installed under include/BPCells, for LinkingTo). A small C++ stand-in
# for a companion package is compiled against the installed headers.

skip_on_cran()

companion <- new.env()
Rcpp::sourceCpp(
  test_path("companion_stub.cpp"),
  env = companion,
  cacheDir = file.path(tempdir(), "companion_stub_cache")
)

# BPCells' type names, and the ones the stand-in companion uses
cpp_type <- c(uint32_t = "uint32", uint64_t = "uint64", float = "float", double = "double")

# A matrix class defined outside BPCells' own code, from the exported pieces
setClass("TestExternalMatrix",
  contains = "IterableMatrix",
  slots = c(csc = "list", type = "character", fail_at = "numeric", sizes = "numeric")
)
setMethod("matrix_type", "TestExternalMatrix", function(x) x@type)
setMethod("matrix_inputs", "TestExternalMatrix", function(x) list())
setMethod("short_description", "TestExternalMatrix", function(x) "test external matrix")
setMethod("iterate_matrix", "TestExternalMatrix", function(x) {
  if (x@transpose) x <- t(x)
  dn <- denormalize_dimnames(x@dimnames)
  companion$companion_loader(
    x@csc$i, x@csc$x, x@csc$p, x@dim[1], unname(cpp_type[x@type]),
    dn[[1]], dn[[2]], x@fail_at, x@sizes[1], x@sizes[2]
  )
})

external_matrix <- function(d, type = "double", fail_at = -1, sizes = c(1024, 1024)) {
  new("TestExternalMatrix",
    csc = list(i = d@i, x = d@x, p = d@p), type = type, fail_at = fail_at,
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

test_that("what a companion extends is exported and its headers are installed", {
  exports <- getNamespaceExports("BPCells")
  expect_true(all(c(
    "iterate_matrix", "matrix_inputs", "matrix_type", "short_description",
    ".__C__IterableMatrix"
  ) %in% exports))
  headers <- c(
    "R_xptr_wrapper.h", "arrayIO/array_interfaces.h", "arrayIO/bp128.h",
    "matrixIterators/MatrixIterator.h", "matrixIterators/MatrixOps.h",
    "matrixIterators/MatrixStats.h", "matrixIterators/StoredMatrix.h",
    "simd/dense-multiply.h"
  )
  for (h in headers) {
    path <- system.file("include", "BPCells", h, package = "BPCells")
    expect_true(nzchar(path) && file.exists(path), info = h)
  }
})

test_that("a matrix built by another package behaves as a BPCells matrix", {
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

  dir <- tempfile("companion_")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  written <- write_matrix_dir(m, dir)
  expect_equal(as(written, "dgCMatrix"), d, ignore_attr = TRUE)
})

test_that("dense multiplication goes through the companion's copy of the loader", {
  # MatrixLoader's dense multiplication is virtual: BPCells calls it on an
  # object whose class was compiled into the companion. For doubles it needs
  # the SIMD helpers that the companion defines itself (see the stand-in).
  B <- matrix(rnorm(12 * 5), 12, 5)
  A <- matrix(rnorm(4 * 30), 4, 30)
  v <- rnorm(12)
  for (type in c("double", "float")) {
    m <- external_matrix(d, type)
    expect_equal(m %*% B, as.matrix(d %*% B), ignore_attr = TRUE)
    expect_equal(A %*% m, as.matrix(A %*% d), ignore_attr = TRUE)
    expect_equal(as.numeric(m %*% v), as.numeric(d %*% v))
  }
  expect_error(external_matrix(d) %*% matrix(1, 5, 3))
})

test_that("a matrix can be iterated many times, each from the start", {
  m <- external_matrix(d)
  for (i in 1:3) expect_equal(colSums(m), Matrix::colSums(d))
  for (i in 1:20) invisible(m %*% matrix(1, 12, 2))
  gc()
  expect_equal(colSums(m), Matrix::colSums(d))
})

test_that("small buffers and read sizes give the same matrix", {
  for (sizes in list(c(1, 1), c(7, 3), c(64, 64), c(4096, 1024))) {
    m <- external_matrix(d, sizes = sizes)
    expect_equal(as(m, "dgCMatrix"), d, ignore_attr = TRUE)
  }
})

test_that("names that R converts lazily are copied on the main thread", {
  # Rcpp turns a numeric vector into character through a deferred conversion
  # whose elements are built when first read; BPCells reads names on another
  # thread, so the companion has to take a plain copy first (VecNames).
  setClass("TestLazyNamesMatrix", contains = "TestExternalMatrix")
  setMethod("iterate_matrix", "TestLazyNamesMatrix", function(x) {
    if (x@transpose) x <- t(x)
    companion$companion_loader(
      x@csc$i, x@csc$x, x@csc$p, x@dim[1], "double",
      as.numeric(seq_len(x@dim[1])) * 1000, as.numeric(seq_len(x@dim[2]) - 1)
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

test_that("a matrix without names has none", {
  loader_names <- function(m) dimnames(as(m, "dgCMatrix"))
  nameless <- d
  dimnames(nameless) <- NULL
  expect_identical(loader_names(external_matrix(nameless)), list(NULL, NULL))
})

test_that("a reader that fails while loading is an R error, not a crash", {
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
