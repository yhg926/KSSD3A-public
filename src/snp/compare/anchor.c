#include "../events/majority_unitig.c"

/* Bit 0/1 records a shared outward anchor on the corresponding side. */
int anchor_match(const uint64_t *a, const uint8_t *al,
                 const uint64_t *b, const uint8_t *bl, unsigned reverse) {
    if (!a || !al || !b || !bl || reverse > 1) return -1;
    for (unsigned s = 0; s < 2; s++)
        if (al[s] > STEPS || bl[s] > STEPS) return -1;
    int match = 0;
    for (unsigned s = 0; s < 2; s++) {
        unsigned t = s ^ reverse;
        for (unsigned i = 32; i <= al[s] && !(match & (1 << s)); i++)
            for (unsigned j = 32; j <= bl[t]; j++)
                if (a[s * STRIDE + i] == b[t * STRIDE + j]) {
                    match |= 1 << s;
                    break;
                }
    }
    return match;
}
