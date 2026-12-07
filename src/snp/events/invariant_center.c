#define main archived_center_entry
#include "center_filter.c"
#undef main

int center_required(const uint64_t k[4]) {
    if (k[0]==k[2] && k[1]==k[3]) return 1;
    unsigned char a[63], b[63];
    decode(k[0],k[1],a); decode(k[2],k[3],b);
    return edit(a,b,1)>edit(a,b,0);
}
