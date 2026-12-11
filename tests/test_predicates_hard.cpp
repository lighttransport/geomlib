/* Exact predicates on near-degenerate, mixed-magnitude inputs whose
 * differences and lifted terms are not representable in double. Expected
 * signs come from exact rational arithmetic (tests/predicates_hard_cases.h). */
#include <geomlib/geomlib_predicates.h>
#include <stdio.h>
#include <string.h>
#include "predicates_hard_cases.h"

int main() {
    int fail = 0, n = 0;
    for (const hard_case &c : kHardCases) {
        const double *v = c.v;
        int s = 0;
        if (!strcmp(c.kind, "o3"))
            s = geomlib_pred_orient3d(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11]);
        else if (!strcmp(c.kind, "is"))
            s = geomlib_pred_insphere(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14]);
        else
            s = geomlib_pred_incircle(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7]);
        ++n;
        if (s != c.sign) { if (++fail < 6) fprintf(stderr, "case %d (%s): got %d want %d\n", n, c.kind, s, c.sign); }
    }
    if (fail) { fprintf(stderr, "%d/%d failures\n", fail, n); return 1; }
    printf("test_predicates_hard: %d cases passed\n", n);
    return 0;
}
