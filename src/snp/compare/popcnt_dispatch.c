#include <stdio.h>
#include <stdlib.h>
#include "route.h"
#ifndef QC_POPCNT_BUILT
#define QC_POPCNT_BUILT 0
#endif

int endpoint_portable(int, char **);
#if QC_POPCNT_BUILT
int endpoint_popcnt(int, char **);
#endif

int endpoint_search_main(int argc, char **argv) {
    int supported=0;
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
    __builtin_cpu_init();
    supported=!!__builtin_cpu_supports("popcnt");
#endif
    int route=qc_popcount_route(QC_POPCNT_BUILT,supported,getenv("KSSD3A_QC_POPCOUNT"));
    if (route<0) {
        fprintf(stderr,"endpoint: invalid or unsupported KSSD3A_QC_POPCOUNT override\n");
        return 64;
    }
    fprintf(stderr,"{\"popcount_route\":\"%s\",\"hardware_built\":%d,\"cpu_supports_popcnt\":%d}\n",
            route?"popcnt":"portable",QC_POPCNT_BUILT,supported);
#if QC_POPCNT_BUILT
    if(route) return endpoint_popcnt(argc,argv);
#endif
    return endpoint_portable(argc,argv);
}

#ifndef QC_DISPATCH_NO_MAIN
int main(int argc,char **argv) {return endpoint_search_main(argc,argv);}
#endif
