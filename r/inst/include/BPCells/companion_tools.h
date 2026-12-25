// Copyright 2023 BPCells contributors
// 
// Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
// https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
// <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
// option. This file may not be copied, modified, or distributed
// except according to those terms.

#ifndef BPCELLS_COMPANION_TOOLS_H
#define BPCELLS_COMPANION_TOOLS_H

// What BPCells provides to the native code of companion packages: packages
// that supply the data of a BPCells matrix from somewhere else (another file
// format, a remote store). A companion describes its arrays as sources and
// hands them to BPCells, which builds the matrix loader. There are two parts:
//
// - plain C types that describe the data: BPCells_num_source (one array) and
//   BPCells_csc_matrix (the three arrays of a sparse matrix);
// - BPCells_companion_tools, the functions BPCells provides, which
//   BPCells_load_comp_tools() gets from the installed BPCells.
//
// Conventions
//
// - Errors: a function returns 0 on success and non-zero on failure, with a
//   NUL-terminated message in `err` (`err_len` bytes, truncated if longer).
//   Nothing may throw a C++ exception or raise an R error across this
//   boundary.
// - Threads: make_csc_matrix() is called from R's main thread. The callbacks
//   of a source are called later, from whichever thread BPCells runs the matrix
//   on, so they must not use the R API.
// - Ownership: make_csc_matrix() takes the three sources of the matrix, whether
//   it succeeds or fails, and calls release() exactly once on each: at once on
//   failure, when the matrix loader is destroyed on success. The caller must
//   not use or release them after the call. A source that is never passed to
//   BPCells is the caller's to release. Names are copied during the call.
// - Sources: size() is the number of elements and does not change. seek(pos)
//   sets where the next load starts (0 <= pos <= size). load() copies up to
//   `count` elements from there into `out`, sets `*loaded` to the number copied
//   and moves the position on by that much. BPCells never asks for more than
//   remain, and `*loaded` must be above 0 whenever `count` is: it may be
//   less than `count`. Elements are in the machine's own byte order.
// - A valid CSC matrix: col_ptr starts at 0 and does not decrease; its last
//   entry is the number of stored entries, which is also the size of `index`
//   and of `value`; in each column the rows increase and are below row_count.
//   BPCells checks the sizes and names but not the contents of the sources.

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

// The version of this interface. This file is compiled into the companion
// package, and the BPCells installed on the user's system may come from a
// different version of it: BPCells_load_comp_tools() compares the two at run
// time and gives up on a mismatch. Increase it whenever a type or a function
// below changes.
#define BPCELLS_COMPANION_TOOLS_VERSION 1

/* the element types a matrix can hold */
typedef enum BPCells_type {
    BPCELLS_TYPE_UNSUPPORTED = 0,
    BPCELLS_UINT32 = 1,
    BPCELLS_UINT64 = 2,
    BPCELLS_FLOAT = 3,   /* 32 bit */
    BPCELLS_DOUBLE = 4   /* 64 bit */
} BPCells_type;

/* One array, as a stream of numbers in the machine's own byte order. The type
 * of the numbers is not part of the source: the field of BPCells_csc_matrix
 * that holds it fixes it. */
typedef struct BPCells_num_source {
    void *ctx;
    uint64_t (*size)(void *ctx);
    void (*seek)(void *ctx, uint64_t pos);
    int (*load)(void *ctx, void *out, uint64_t count, uint64_t *loaded, char *err, size_t err_len);
    void (*release)(void *ctx);
} BPCells_num_source;

/* The arrays of a column-major (CSC) sparse matrix. A row-major (CSR) matrix is
 * passed as its transpose, as BPCells' own readers do, with t() applied in R. */
typedef struct BPCells_csc_matrix {
    BPCells_num_source index;     /* row of each stored entry, 0-based; uint32 */
    BPCells_num_source value;     /* the stored entries, of type value_type */
    BPCells_num_source col_ptr;   /* number of columns + 1 offsets into index; uint64 */
    BPCells_type value_type;      /* BPCELLS_UINT32, _UINT64, _FLOAT or _DOUBLE */
    uint32_t row_count;
} BPCells_csc_matrix;

typedef struct BPCells_companion_tools {
    size_t size;   /* sizeof(BPCells_companion_tools) in the BPCells that provides it */
    int version;   /* BPCELLS_COMPANION_TOOLS_VERSION of that BPCells */
    /* Build the matrix loader of a CSC matrix. */
    int (*make_csc_matrix)(BPCells_csc_matrix *matrix, struct SEXPREC *row_names,
                           struct SEXPREC *col_names, uint32_t buffer_size, uint32_t read_size,
                           struct SEXPREC **out, char *err, size_t err_len);
} BPCells_companion_tools;

#ifdef __cplusplus
}   /* extern "C" */

#include <R_ext/Rdynload.h>

/* The tools of the installed BPCells, or NULL if they do not match this header
 * (another version of the interface). The BPCells namespace must be loaded
 * first (R_GetCCallable raises an R error otherwise): list BPCells in Imports
 * and the namespace is loaded whenever your package is. */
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
