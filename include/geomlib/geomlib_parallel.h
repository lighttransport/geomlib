/**
 * @file geomlib_parallel.h
 * @brief Minimal portable parallel-for used by geomlib batch APIs.
 *
 * Uses pthreads (POSIX) or Win32 threads when the library is built with
 * GEOMLIB_THREADS=ON; otherwise (and on WebAssembly) runs serially. Work is
 * split into contiguous chunks that are claimed dynamically with an atomic
 * counter, so the body must be safe to run concurrently on disjoint ranges.
 */
#ifndef GEOMLIB_PARALLEL_H
#define GEOMLIB_PARALLEL_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/** Body invoked for the half-open range [begin, end) by worker `thread_id`. */
typedef void (*geomlib_parallel_fn)(size_t begin, size_t end,
                                    unsigned thread_id, void *user);

/** Number of hardware threads (>= 1). 1 when built without threads. */
unsigned geomlib_parallel_hardware_threads(void);

/**
 * Run fn over [0, n) in chunks of `grain` items (0 = automatic) on up to
 * `num_threads` workers (0 = hardware threads). Returns the worker count used.
 */
unsigned geomlib_parallel_for(size_t n, size_t grain, unsigned num_threads,
                              geomlib_parallel_fn fn, void *user);

#ifdef __cplusplus
}
#endif
#endif
