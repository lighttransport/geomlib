/* Portable parallel-for. See geomlib_parallel.h. */
#if defined(GEOMLIB_HAVE_THREADS) && !defined(_WIN32)
#define _POSIX_C_SOURCE 200809L
#endif
#include "geomlib/geomlib_parallel.h"

#include <stdlib.h>

#if defined(GEOMLIB_HAVE_THREADS) && !defined(__STDC_NO_ATOMICS__)
#define GEOMLIB_PAR_ENABLED 1
#include <stdatomic.h>
#if defined(_WIN32)
#include <windows.h>
#else
#include <pthread.h>
#include <unistd.h>
#endif
#endif

#define GEOMLIB_PAR_MAX_THREADS 256

unsigned geomlib_parallel_hardware_threads(void) {
#if defined(GEOMLIB_PAR_ENABLED)
#if defined(_WIN32)
    SYSTEM_INFO si;
    GetSystemInfo(&si);
    return si.dwNumberOfProcessors > 0 ? (unsigned)si.dwNumberOfProcessors : 1u;
#else
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    if (n < 1) return 1u;
    if (n > GEOMLIB_PAR_MAX_THREADS) n = GEOMLIB_PAR_MAX_THREADS;
    return (unsigned)n;
#endif
#else
    return 1u;
#endif
}

#if defined(GEOMLIB_PAR_ENABLED)
typedef struct par_shared {
    atomic_size_t next;
    size_t n, grain;
    geomlib_parallel_fn fn;
    void *user;
} par_shared;

typedef struct par_worker {
    par_shared *sh;
    unsigned id;
} par_worker;

static void par_run(par_shared *sh, unsigned id) {
    for (;;) {
        size_t b = atomic_fetch_add(&sh->next, sh->grain);
        size_t e;
        if (b >= sh->n) break;
        e = b + sh->grain;
        if (e > sh->n) e = sh->n;
        sh->fn(b, e, id, sh->user);
    }
}

#if defined(_WIN32)
static DWORD WINAPI par_entry(LPVOID p) {
    par_worker *w = (par_worker *)p;
    par_run(w->sh, w->id);
    return 0;
}
#else
static void *par_entry(void *p) {
    par_worker *w = (par_worker *)p;
    par_run(w->sh, w->id);
    return NULL;
}
#endif
#endif

unsigned geomlib_parallel_for(size_t n, size_t grain, unsigned num_threads,
                              geomlib_parallel_fn fn, void *user) {
    unsigned nt;
    if (!fn || n == 0) return 0;
    nt = num_threads ? num_threads : geomlib_parallel_hardware_threads();
    if (nt > GEOMLIB_PAR_MAX_THREADS) nt = GEOMLIB_PAR_MAX_THREADS;
    if (grain == 0) {
        grain = n / ((size_t)nt * 8u);
        if (grain < 1) grain = 1;
    }
    if ((size_t)nt > (n + grain - 1) / grain) nt = (unsigned)((n + grain - 1) / grain);
#if defined(GEOMLIB_PAR_ENABLED)
    if (nt > 1) {
        par_shared sh;
        par_worker workers[GEOMLIB_PAR_MAX_THREADS];
#if defined(_WIN32)
        HANDLE th[GEOMLIB_PAR_MAX_THREADS];
#else
        pthread_t th[GEOMLIB_PAR_MAX_THREADS];
#endif
        unsigned i, started = 0;
        atomic_init(&sh.next, (size_t)0);
        sh.n = n;
        sh.grain = grain;
        sh.fn = fn;
        sh.user = user;
        for (i = 1; i < nt; ++i) {
            workers[i].sh = &sh;
            workers[i].id = i;
#if defined(_WIN32)
            th[i] = CreateThread(NULL, 0, par_entry, &workers[i], 0, NULL);
            if (!th[i]) break;
#else
            if (pthread_create(&th[i], NULL, par_entry, &workers[i]) != 0) break;
#endif
            started = i;
        }
        par_run(&sh, 0);
        for (i = 1; i <= started; ++i) {
#if defined(_WIN32)
            WaitForSingleObject(th[i], INFINITE);
            CloseHandle(th[i]);
#else
            pthread_join(th[i], NULL);
#endif
        }
        return started + 1;
    }
#endif
    fn(0, n, 0, user);
    return 1;
}
