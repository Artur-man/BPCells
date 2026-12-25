// Copyright 2025 BPCells contributors
//
// Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
// https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
// <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
// option. This file may not be copied, modified, or distributed
// except according to those terms.

// The C interface other R packages use to supply the data of a BPCells matrix
// (see inst/include/BPCells/companion_tools.h for the contract). This file is R-only on
// purpose: nothing here is shared with the Python package or the C++ library.

#include "R_array_io.h"
#include "R_xptr_wrapper.h"
#include "bpcells-cpp/arrayIO/array_interfaces.h"
#include "bpcells-cpp/matrixIterators/MatrixIterator.h"
#include "bpcells-cpp/matrixIterators/StoredMatrix.h"

#include <BPCells/companion_tools.h>

#include <cstdio>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>

using namespace BPCells;

namespace {

template <class T> constexpr BPCells_type type_tag() {
    if constexpr (std::is_same_v<T, uint32_t>) return BPCELLS_UINT32;
    else if constexpr (std::is_same_v<T, uint64_t>) return BPCELLS_UINT64;
    else if constexpr (std::is_same_v<T, float>) return BPCELLS_FLOAT;
    else if constexpr (std::is_same_v<T, double>) return BPCELLS_DOUBLE;
    else return BPCELLS_TYPE_UNSUPPORTED;
}

const char *type_name(BPCells_type type) {
    switch (type) {
    case BPCELLS_UINT32: return "uint32";
    case BPCELLS_UINT64: return "uint64";
    case BPCELLS_FLOAT: return "float";
    case BPCELLS_DOUBLE: return "double";
    default: return "an unsupported type";
    }
}

// A BulkNumReader over a source supplied by another package. It owns the
// source: release() is called when the reader is destroyed.
template <class T> class ExternalNumReader final : public BulkNumReader<T> {
  private:
    BPCells_num_source src;

  public:
    explicit ExternalNumReader(const BPCells_num_source &src) : src(src) {}
    ExternalNumReader(const ExternalNumReader &) = delete;
    ExternalNumReader &operator=(const ExternalNumReader &) = delete;
    ~ExternalNumReader() override {
        if (src.release != nullptr) src.release(src.ctx);
    }

    uint64_t size() const override { return src.size(src.ctx); }

    void seek(uint64_t pos) override { src.seek(src.ctx, pos); }

    uint64_t load(T *out, uint64_t count) override {
        uint64_t loaded = 0;
        char err[512];
        err[0] = '\0';
        if (src.load(src.ctx, out, count, &loaded, err, sizeof err) != 0) {
            err[sizeof err - 1] = '\0';
            throw std::runtime_error(
                err[0] != '\0' ? std::string(err) : std::string("error reading an external matrix source")
            );
        }
        return loaded;
    }
};

// Owns a source until it moves into a reader, so that any error before then
// still releases it exactly once.
struct SourceGuard {
    BPCells_num_source src;
    bool owned = true;
    explicit SourceGuard(const BPCells_num_source &s) : src(s) {}
    SourceGuard(const SourceGuard &) = delete;
    SourceGuard &operator=(const SourceGuard &) = delete;
    ~SourceGuard() {
        if (owned && src.release != nullptr) src.release(src.ctx);
    }
};

template <class T>
NumReader<T> make_reader(SourceGuard &guard, const char *what, uint32_t buffer_size, uint32_t read_size) {
    if (guard.src.type != type_tag<T>()) {
        throw std::invalid_argument(
            std::string("BPCells companion_tools: the ") + what + " source has type " +
            type_name(guard.src.type) + " but " + type_name(type_tag<T>()) + " is required"
        );
    }
    if (guard.src.size == nullptr || guard.src.seek == nullptr || guard.src.load == nullptr) {
        throw std::invalid_argument(
            std::string("BPCells companion_tools: the ") + what + " source is missing a callback"
        );
    }
    auto reader = std::make_unique<ExternalNumReader<T>>(guard.src);
    guard.owned = false; // the reader owns it now; its constructor cannot throw
    return NumReader<T>(std::move(reader), buffer_size, read_size);
}

// The names are read later by the thread that runs the matrix, and R must not
// be used off the main thread. A character vector can still hide R work: a
// deferred conversion (as.character() of numbers, or Rcpp coercing a numeric
// vector to character) builds each element the first time it is read, which
// allocates. So take a plain copy of the elements here, on the main thread.
Rcpp::StringVector as_names(SEXP x, const char *what) {
    if (Rf_isNull(x)) return Rcpp::StringVector(0);
    if (TYPEOF(x) != STRSXP) {
        throw std::invalid_argument(std::string("BPCells companion_tools: ") + what + " must be a character vector");
    }
    const R_xlen_t n = Rf_xlength(x);
    Rcpp::StringVector out(n);
    for (R_xlen_t i = 0; i < n; i++) SET_STRING_ELT(out, i, STRING_ELT(x, i));
    return out;
}

template <class T>
SEXP make_loader(
    SourceGuard &index,
    SourceGuard &value,
    SourceGuard &col_ptr,
    uint32_t row_count,
    SEXP row_names,
    SEXP col_names,
    uint32_t buffer_size,
    uint32_t read_size
) {
    NumReader<uint32_t> row = make_reader<uint32_t>(index, "index", buffer_size, read_size);
    NumReader<T> val = make_reader<T>(value, "value", buffer_size, read_size);
    NumReader<uint64_t> ptr = make_reader<uint64_t>(col_ptr, "col_ptr", buffer_size, read_size);

    if (ptr.size() == 0) throw std::invalid_argument("BPCells companion_tools: col_ptr must have at least one entry");
    if (row.size() != val.size())
        throw std::invalid_argument("BPCells companion_tools: the index and value sources have different sizes");

    Rcpp::StringVector rn = as_names(row_names, "row_names");
    Rcpp::StringVector cn = as_names(col_names, "col_names");
    if (rn.size() != 0 && static_cast<uint64_t>(rn.size()) != row_count)
        throw std::invalid_argument("BPCells companion_tools: row_names must be empty or have row_count entries");
    if (cn.size() != 0 && static_cast<uint64_t>(cn.size()) != ptr.size() - 1)
        throw std::invalid_argument("BPCells companion_tools: col_names must be empty or have one entry per column");

    std::unique_ptr<MatrixLoader<T>> loader = std::make_unique<StoredMatrix<T>>(
        std::move(row),
        std::move(val),
        std::move(ptr),
        row_count,
        std::make_unique<RcppStringReader>(rn),
        std::make_unique<RcppStringReader>(cn)
    );
    return unique_xptr<MatrixLoader<T>>(std::move(loader));
}

void set_error(char *err, size_t err_len, const char *message) {
    if (err != nullptr && err_len > 0) std::snprintf(err, err_len, "%s", message);
}

int tools_make_csc_matrix(
    BPCells_csc_matrix *matrix,
    struct SEXPREC *row_names,
    struct SEXPREC *col_names,
    uint32_t buffer_size,
    uint32_t read_size,
    struct SEXPREC **out,
    char *err,
    size_t err_len
) {
    if (matrix == nullptr || out == nullptr) {
        set_error(err, err_len, "BPCells companion_tools: matrix and out must not be NULL");
        return 1;
    }
    // Take ownership of all three sources before anything can throw
    SourceGuard index(matrix->index), value(matrix->value), col_ptr(matrix->col_ptr);
    try {
        if (read_size == 0 || buffer_size < read_size)
            throw std::invalid_argument("BPCells companion_tools: need 0 < read_size <= buffer_size");
        const uint32_t rows = matrix->row_count;
        switch (value.src.type) {
        case BPCELLS_UINT32:
            *out = make_loader<uint32_t>(index, value, col_ptr, rows, row_names, col_names, buffer_size, read_size);
            break;
        case BPCELLS_UINT64:
            *out = make_loader<uint64_t>(index, value, col_ptr, rows, row_names, col_names, buffer_size, read_size);
            break;
        case BPCELLS_FLOAT:
            *out = make_loader<float>(index, value, col_ptr, rows, row_names, col_names, buffer_size, read_size);
            break;
        case BPCELLS_DOUBLE:
            *out = make_loader<double>(index, value, col_ptr, rows, row_names, col_names, buffer_size, read_size);
            break;
        default:
            throw std::invalid_argument("BPCells companion_tools: the value source must be uint32, uint64, float or double");
        }
        return 0;
    } catch (const std::exception &e) {
        set_error(err, err_len, e.what());
    } catch (...) {
        set_error(err, err_len, "BPCells companion_tools: unknown error");
    }
    return 1;
}

const BPCells_companion_tools tools = {sizeof(BPCells_companion_tools), BPCELLS_COMPANION_TOOLS_VERSION, tools_make_csc_matrix};

const BPCells_companion_tools *tools_get() { return &tools; }

} // namespace

// Make the interface available to other packages through R_GetCCallable().
// Rcpp calls this from R_init_BPCells.
// [[Rcpp::init]]
void BPCells_register_companion_tools(DllInfo *dll) {
    R_RegisterCCallable("BPCells", "companion_tools", reinterpret_cast<DL_FUNC>(&tools_get));
}
