/* A companion package (for example one that reads zarr) hands BPCells the
 * three arrays of a column-major sparse matrix as "sources": streams of
 * numbers with size(), seek() and load() callbacks. BPCells builds its own
 * matrix loader from them, so the companion gets a first-class IterableMatrix
 * (delayed transforms, statistics, writing to BPCells formats, ...) without
 * sharing any C++ class with BPCells.
 *
 * This header is plain C and does not include any BPCells or R header, so a
 * package that includes it needs LinkingTo: BPCells and nothing else of it.
 * The functions are found at run time (R_GetCCallable) once the BPCells
 * namespace is loaded; Imports: BPCells guarantees that.
 *
 *   // the R method iterate_matrix(<your class>) calls into your C++:
 *   const BPCells_companion_tools *tools = BPCells_load_comp_tools();   // NULL if incompatible
 *   BPCells_csc_matrix m;
 *   m.index   = my_source(..., BPCELLS_UINT32);             // row of each entry
 *   m.value   = my_source(..., BPCELLS_FLOAT);              // the entries
 *   m.col_ptr = my_source(..., BPCELLS_UINT64);             // ncol + 1 offsets
 *   m.row_count = n_rows;
 *   SEXP loader; char err[256];
 *   if (tools->make_csc_matrix(&m, row_names, col_names, 16384, 1024, &loader, err, sizeof err)) {
 *       // err holds the message; the sources are already released
 *   }
 *   return loader;                       // what iterate_matrix() must return
 *
 * Conventions
 *  - All callbacks run on the thread that called make_csc_matrix() or that
 *    runs the iteration (R's main thread), never concurrently for one source.
 *  - A source is a read-only array of `size()` numbers of one type. Its
 *    position starts at 0. seek(pos) sets the position of the next load()
 *    (pos <= size()). load() copies up to `count` numbers starting at the
 *    position into `out`, stores how many it copied in *loaded, advances the
 *    position and returns 0. It copies fewer than `count` only at the end of
 *    the array and always copies at least one while count > 0 and the
 *    position is before the end. A non-zero return is a failure, with a
 *    NUL-terminated message in `err` (truncated to `err_len`).
 *  - BPCells never asks for more than size() numbers in total, and never
 *    after a failure.
 *  - Ownership: make_csc_matrix() takes ownership of the three sources, also
 *    when it fails. It calls release(ctx) on each exactly once, when the
 *    loader is destroyed, or before returning on failure. release may be NULL
 *    if there is nothing to free.
 *  - The matrix a loader describes must be a valid CSC matrix: col_ptr is
 *    non-decreasing, starts at 0 and ends at size(index) == size(value), and
 *    each index is below row_count. BPCells does not re-check this on every
 *    load.
 *
 * Compatibility: BPCELLS_COMPANION_TOOLS_VERSION changes when an existing field of a
 * struct here changes. New functions are appended to BPCells_companion_tools and only
 * grow `size`.
 */
#ifndef BPCELLS_COMPANION_TOOLS_H
#define BPCELLS_COMPANION_TOOLS_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define BPCELLS_COMPANION_TOOLS_VERSION 1

/* element types of a source */
typedef enum BPCells_type {
    BPCELLS_TYPE_UNSUPPORTED = 0,
    BPCELLS_UINT32 = 1,
    BPCELLS_UINT64 = 2,
    BPCELLS_FLOAT = 3,   /* 32 bit */
    BPCELLS_DOUBLE = 4   /* 64 bit */
} BPCells_type;

/* One array, as a stream of numbers of `type` (little- or big-endian: the
 * machine's own). See the conventions above. */
typedef struct BPCells_num_source {
    BPCells_type type;
    void *ctx;
    uint64_t (*size)(void *ctx);
    void (*seek)(void *ctx, uint64_t pos);
    int (*load)(void *ctx, void *out, uint64_t count, uint64_t *loaded, char *err, size_t err_len);
    void (*release)(void *ctx);
} BPCells_num_source;

/* The arrays of a column-major (CSC) sparse matrix. A row-major (CSR) matrix is
 * passed as its transpose, as BPCells' own readers do, with t() applied in R. */
typedef struct BPCells_csc_matrix {
    BPCells_num_source index;     /* row of each stored entry, 0-based; BPCELLS_UINT32 */
    BPCells_num_source value;     /* the stored entries; UINT32, UINT64, FLOAT or DOUBLE */
    BPCells_num_source col_ptr;   /* number of columns + 1 offsets into index; BPCELLS_UINT64 */
    uint32_t row_count;
} BPCells_csc_matrix;

typedef struct BPCells_companion_tools {
    size_t size;   /* sizeof(BPCells_companion_tools) in the BPCells that provides it */
    int version;   /* BPCELLS_COMPANION_TOOLS_VERSION of that BPCells */

    /* Build the matrix loader of a CSC matrix.
     *
     * `row_names` and `col_names` are R character vectors (length 0 for none),
     * with the lengths of the matrix dimensions when not empty. They must be
     * character vectors (BPCells refuses other types); BPCells copies them
     * before returning, so the caller keeps ownership and nothing is read
     * from them off the main thread.
     * `buffer_size` is how many numbers each of the three arrays keeps in
     * memory, and `read_size` (<= buffer_size, 1024 in BPCells' own readers)
     * the most it hands out at once.
     *
     * On success returns 0 and stores in *out an R external pointer to the
     * loader; that is what an iterate_matrix() method returns. On failure
     * returns non-zero with a message in `err`. In both cases the sources have
     * been taken over (see Ownership above). */
    int (*make_csc_matrix)(BPCells_csc_matrix *matrix, struct SEXPREC *row_names,
                           struct SEXPREC *col_names, uint32_t buffer_size, uint32_t read_size,
                           struct SEXPREC **out, char *err, size_t err_len);
} BPCells_companion_tools;

#ifdef __cplusplus
}   /* extern "C" */

#include <R_ext/Rdynload.h>

/* The tools of the installed BPCells, or NULL if it is older than this header.
 * The BPCells namespace must be loaded first (R_GetCCallable raises an R error
 * otherwise): list BPCells in Imports and the namespace is loaded whenever
 * your package is. */
inline const BPCells_companion_tools *BPCells_load_comp_tools() {
    typedef const BPCells_companion_tools *(*getter_t)(void);
    // a plain static pointer, not a function-local static initialised by the
    // call: R_GetCCallable() raises an R error (a longjmp) if BPCells is not
    // loaded, which must not leave a C++ initialisation guard half-set
    static getter_t get = NULL;
    if (get == NULL) {
        get = reinterpret_cast<getter_t>(R_GetCCallable("BPCells", "companion_tools"));
    }
    const BPCells_companion_tools *tools = get();
    if (tools == NULL || tools->version != BPCELLS_COMPANION_TOOLS_VERSION || tools->size < sizeof(BPCells_companion_tools)) {
        return NULL;
    }
    return tools;
}
#endif

#endif /* BPCELLS_COMPANION_TOOLS_H */
