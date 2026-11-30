#include <math.h>
#include <stddef.h>

/* -1 means invalid/unresolved; 0 preserves native WGS; 1 requests local handling. */
int local_branch(int global_supported, unsigned positives, unsigned probed) {
    if(global_supported!=0 && global_supported!=1)return -1;
    if(global_supported)return 0;
    if(!probed || positives>probed)return -1;
    double z=1.96, n=probed, p=(double)positives/n;
    double lower=(p+z*z/(2*n)-z*sqrt(p*(1-p)/n+z*z/(4*n*n)))/(1+z*z/n);
    return lower>.01;
}
int pair_branch(int a, int b) {
    if(a<0 || a>1 || b<0 || b>1)return -1;
    return a || b;
}
