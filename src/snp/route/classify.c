#include "router.c"

/* Unknown evidence is not permission to override a more specific warning. */
int combined_branch(int heterogeneous, int a, int b) {
    if (heterogeneous < 0 || heterogeneous > 1 ||
        a < 0 || a > 1 || b < 0 || b > 1) return -1;
    if (a || b) return 1;
    return heterogeneous ? 2 : 0;
}
