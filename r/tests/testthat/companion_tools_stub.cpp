// A stand-in for a companion package, compiled against the installed
// BPCells/companion_tools.h by test-companion_tools.R: its sources are vectors held in C++.

// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::depends(BPCells)]]

#include <Rcpp.h>
#include <BPCells/companion_tools.h>

#include <algorithm>
#include <cstdio>
#include <vector>

static int g_released = 0;

template <class T> struct VecCtx {
    std::vector<T> v;
    uint64_t pos = 0;
    double fail_at;   // fail loads that start at or after this position; < 0: never
};

template <class T> uint64_t v_size(void *c) { return static_cast<VecCtx<T> *>(c)->v.size(); }
template <class T> void v_seek(void *c, uint64_t p) { static_cast<VecCtx<T> *>(c)->pos = p; }
template <class T> void v_release(void *c) {
    delete static_cast<VecCtx<T> *>(c);
    g_released++;
}
template <class T>
int v_load(void *c, void *out, uint64_t count, uint64_t *loaded, char *err, size_t err_len) {
    auto *x = static_cast<VecCtx<T> *>(c);
    if (x->fail_at >= 0 && static_cast<double>(x->pos) >= x->fail_at) {
        std::snprintf(err, err_len, "injected failure at position %llu", (unsigned long long)x->pos);
        return 1;
    }
    const uint64_t n = std::min<uint64_t>(count, x->v.size() - x->pos);
    std::copy_n(x->v.begin() + x->pos, n, static_cast<T *>(out));
    x->pos += n;
    *loaded = n;
    return 0;
}

template <class T>
BPCells_num_source make_source(const Rcpp::NumericVector &values, double fail_at = -1) {
    auto *ctx = new VecCtx<T>();
    ctx->v.assign(values.begin(), values.end());
    ctx->fail_at = fail_at;
    BPCells_num_source s;
    s.ctx = ctx;
    s.size = v_size<T>;
    s.seek = v_seek<T>;
    s.load = v_load<T>;
    s.release = v_release<T>;
    return s;
}

// The value source and the BPCells_type that goes with it. "unsupported" is a
// source of doubles tagged BPCELLS_TYPE_UNSUPPORTED.
BPCells_num_source value_source(const std::string &type, const Rcpp::NumericVector &v, double fail_at,
                                BPCells_type *tag) {
    if (type == "uint32") { *tag = BPCELLS_UINT32; return make_source<uint32_t>(v, fail_at); }
    if (type == "uint64") { *tag = BPCELLS_UINT64; return make_source<uint64_t>(v, fail_at); }
    if (type == "float") { *tag = BPCELLS_FLOAT; return make_source<float>(v, fail_at); }
    if (type == "double") { *tag = BPCELLS_DOUBLE; return make_source<double>(v, fail_at); }
    if (type == "unsupported") { *tag = BPCELLS_TYPE_UNSUPPORTED; return make_source<double>(v, fail_at); }
    Rcpp::stop("unknown type");
}

// [[Rcpp::export]]
int companion_tools_version() {
    const BPCells_companion_tools *tools = BPCells_load_comp_tools();
    if (tools == nullptr) Rcpp::stop("BPCells_load_comp_tools() returned NULL");
    return tools->version;
}

// [[Rcpp::export]]
int released_count() { return g_released; }

// Build a loader from the three arrays of a CSC matrix. `fail_value_at` makes
// the value source fail from that position on.
// [[Rcpp::export]]
SEXP companion_loader(Rcpp::NumericVector index, Rcpp::NumericVector value,
                      Rcpp::NumericVector col_ptr, double row_count, std::string value_type,
                      Rcpp::CharacterVector row_names, Rcpp::CharacterVector col_names,
                      double fail_value_at = -1, double buffer_size = 1024,
                      double read_size = 1024) {
    const BPCells_companion_tools *tools = BPCells_load_comp_tools();
    if (tools == nullptr) Rcpp::stop("BPCells_load_comp_tools() returned NULL");
    BPCells_csc_matrix m;
    m.index = make_source<uint32_t>(index);
    m.value = value_source(value_type, value, fail_value_at, &m.value_type);
    m.col_ptr = make_source<uint64_t>(col_ptr);
    m.row_count = static_cast<uint32_t>(row_count);
    SEXP loader = R_NilValue;
    char err[512];
    if (tools->make_csc_matrix(&m, row_names, col_names, static_cast<uint32_t>(buffer_size),
                             static_cast<uint32_t>(read_size), &loader, err, sizeof err)) {
        Rcpp::stop("%s", err);
    }
    return loader;
}
