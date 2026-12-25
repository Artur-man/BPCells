// A stand-in for a companion package, compiled by test-companion.R against the
// headers BPCells installs (LinkingTo: BPCells): it builds BPCells' own
// StoredMatrix from vectors held in C++, and hands it to R as an external
// pointer, which is all a companion has to do.

// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::depends(BPCells, RcppEigen)]]

#define RCPP_EIGEN
#define EIGEN_PERMANENTLY_DISABLE_STUPID_WARNINGS

#include <BPCells/R_xptr_wrapper.h>
#include <BPCells/arrayIO/array_interfaces.h>
#include <BPCells/matrixIterators/StoredMatrix.h>

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using namespace BPCells;

// MatrixLoader<double>'s default dense multiplication calls these two helpers,
// which BPCells.so defines but a companion's copy of the class cannot reach: a
// companion has to define them itself, or its library does not load. They are
// plain loops here (BPCells' own are SIMD); see simd/dense-multiply.h for the
// contract.
namespace BPCells::simd {
void denseMultiplyRightHelper(const uint32_t *row_data, const double *val_data, uint32_t count, double *res, const double *B_row, uint32_t dim) {
    for (uint32_t e = 0; e < count; e++) {
        double *r = res + static_cast<size_t>(dim) * row_data[e];
        for (uint32_t d = 0; d < dim; d++) r[d] += val_data[e] * B_row[d];
    }
}
void denseMultiplyLeftHelper(const uint32_t *row_data, const double *val_data, uint32_t count, double *res_col, const double *B, uint32_t dim) {
    for (uint32_t e = 0; e < count; e++) {
        const double *b = B + static_cast<size_t>(dim) * row_data[e];
        for (uint32_t d = 0; d < dim; d++) res_col[d] += val_data[e] * b[d];
    }
}
} // namespace BPCells::simd

namespace {

// fail_at >= 0 makes a load that starts at or after that position throw
template <class T> class VecReader final : public BulkNumReader<T> {
    std::vector<T> v;
    uint64_t pos = 0;
    double fail_at;

  public:
    VecReader(const Rcpp::NumericVector &x, double fail_at) : v(x.begin(), x.end()), fail_at(fail_at) {}
    uint64_t size() const override { return v.size(); }
    void seek(uint64_t p) override { pos = p; }
    uint64_t load(T *out, uint64_t count) override {
        if (fail_at >= 0 && static_cast<double>(pos) >= fail_at) {
            throw std::runtime_error("injected failure at position " + std::to_string(pos));
        }
        const uint64_t n = std::min<uint64_t>(count, v.size() - pos);
        std::copy_n(v.begin() + pos, n, out);
        pos += n;
        return n;
    }
};

// Names are copied here, on the main thread: BPCells reads them later from
// another thread, where R must not be used (not even to read a character vector
// that R converts lazily).
class VecNames final : public StringReader {
    std::vector<std::string> v;

  public:
    explicit VecNames(const Rcpp::CharacterVector &x) {
        for (R_xlen_t i = 0; i < x.size(); i++) v.push_back(Rcpp::as<std::string>(x[i]));
    }
    // BPCells reads names until get() returns NULL
    const char *get(uint64_t i) override { return i < v.size() ? v[i].c_str() : nullptr; }
    uint64_t size() override { return v.size(); }
};

template <class T>
SEXP build(const Rcpp::NumericVector &index, const Rcpp::NumericVector &value, const Rcpp::NumericVector &col_ptr,
           uint32_t row_count, const Rcpp::CharacterVector &row_names, const Rcpp::CharacterVector &col_names,
           double fail_value_at, uint32_t buffer_size, uint32_t read_size) {
    std::unique_ptr<MatrixLoader<T>> loader = std::make_unique<StoredMatrix<T>>(
        NumReader<uint32_t>(std::make_unique<VecReader<uint32_t>>(index, -1), buffer_size, read_size),
        NumReader<T>(std::make_unique<VecReader<T>>(value, fail_value_at), buffer_size, read_size),
        NumReader<uint64_t>(std::make_unique<VecReader<uint64_t>>(col_ptr, -1), buffer_size, read_size),
        row_count,
        std::make_unique<VecNames>(row_names),
        std::make_unique<VecNames>(col_names)
    );
    return unique_xptr<MatrixLoader<T>>(std::move(loader));
}

} // namespace

// Build a loader from the three arrays of a CSC matrix. `fail_value_at` makes
// the value reader throw from that position on.
// [[Rcpp::export]]
SEXP companion_loader(Rcpp::NumericVector index, Rcpp::NumericVector value, Rcpp::NumericVector col_ptr,
                      double row_count, std::string value_type, Rcpp::CharacterVector row_names,
                      Rcpp::CharacterVector col_names, double fail_value_at = -1, double buffer_size = 1024,
                      double read_size = 1024) {
    const uint32_t rows = static_cast<uint32_t>(row_count), buffer = static_cast<uint32_t>(buffer_size),
                   read = static_cast<uint32_t>(read_size);
    if (value_type == "uint32") return build<uint32_t>(index, value, col_ptr, rows, row_names, col_names, fail_value_at, buffer, read);
    if (value_type == "uint64") return build<uint64_t>(index, value, col_ptr, rows, row_names, col_names, fail_value_at, buffer, read);
    if (value_type == "float") return build<float>(index, value, col_ptr, rows, row_names, col_names, fail_value_at, buffer, read);
    if (value_type == "double") return build<double>(index, value, col_ptr, rows, row_names, col_names, fail_value_at, buffer, read);
    Rcpp::stop("unknown type");
}
