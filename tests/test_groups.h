/*
 * Lets one test executable be registered as several ctest tests, so slow cases
 * run in parallel. Usage: list the groups with TEST_GROUPS("a", "b"), guard
 * each part with `if (test_group("a"))`, and start main() with test_groups_init.
 *
 *   test_x                   runs every group
 *   test_x a                 runs group a only
 *   test_x --groups a b ...  runs nothing; fails unless the names are exactly
 *                            the groups of the executable
 */
#ifndef GEOMLIB_TEST_GROUPS_H
#define GEOMLIB_TEST_GROUPS_H

#include <cstdio>
#include <cstdlib>
#include <cstring>

#define TEST_GROUPS(...) static const char *const g_test_groups[] = {__VA_ARGS__}

static const char *g_selected_group = nullptr;
static long g_checks_run = 0;

template <size_t N>
static bool test_group_exists(const char *const (&groups)[N], const char *name)
{
    for (const char *g : groups)
        if (std::strcmp(g, name) == 0) return true;
    return false;
}

template <size_t N>
static bool test_group_selected(const char *const (&groups)[N], const char *name)
{
    if (!test_group_exists(groups, name)) {
        std::printf("FAIL group '%s' is missing from TEST_GROUPS\n", name);
        std::exit(1);
    }
    return !g_selected_group || std::strcmp(g_selected_group, name) == 0;
}
#define test_group(name) test_group_selected(g_test_groups, name)

template <size_t N>
static void test_groups_start(const char *const (&groups)[N], int argc, char **argv)
{
    if (argc < 2) return;
    if (std::strcmp(argv[1], "--groups") == 0) {
        bool ok = (size_t)(argc - 2) == N;
        for (int i = 2; i < argc; ++i) ok = ok && test_group_exists(groups, argv[i]);
        for (const char *g : groups) {
            bool found = false;
            for (int i = 2; i < argc; ++i) found = found || std::strcmp(argv[i], g) == 0;
            if (!found) std::printf("FAIL group '%s' is not registered\n", g);
            ok = ok && found;
        }
        std::exit(ok ? 0 : 1);
    }
    if (argc != 2 || !test_group_exists(groups, argv[1])) {
        std::printf("FAIL unknown test group '%s'\n", argv[1]);
        std::exit(1);
    }
    g_selected_group = argv[1];
}
#define test_groups_init(argc, argv) test_groups_start(g_test_groups, argc, argv)

static inline void test_groups_report()
{
    std::printf("checks run: %ld\n", g_checks_run);
}

#endif
