#include "classify.c"
#include <stdio.h>
#include <stdlib.h>
int main(int argc,char **argv){
    if(argc!=4)return 64;
    int values[3];
    for(unsigned i=0;i<3;i++){
        char *end;long v=strtol(argv[i+1],&end,10);
        if(end==argv[i+1]||*end||v< -1||v>1)return 64;values[i]=(int)v;
    }
    printf("%d\n",combined_branch(values[0],values[1],values[2]));return 0;
}
