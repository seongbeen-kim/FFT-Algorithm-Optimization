#include "fft.h"
#include <stdlib.h>
#include <string.h>
/* Reverse reachability on value nodes (stage,index). Each pair is disjoint.
   Reverse scan writes operations in reverse topological order. */
static size_t trace(int n,int k,const int *bins,unsigned char *need,Op *ops,size_t *adds){
    memset(need,0,(size_t)n);
    for(int i=0;i<k;i++) need[bins[i]]=1;
    size_t count=0; *adds=0;
    for(int len=n;len>=2;len/=2){
        int h=len/2;
        for(int base=0;base<n;base+=len) for(int j=0;j<h;j++){
            int a=base+j,b=a+h;
            unsigned m=need[a]|(need[b]<<1);
            if(!m) continue;
            if(ops) ops[count]=(Op){a,b,j,len,m};
            count++; *adds+=(m&1)+((m>>1)&1);
            need[a]=need[b]=1;
        }
    }
    return count;
}
int make_schedule(Plan *p){
    unsigned char *need=malloc((size_t)p->n);
    if(!need) return 0;
    p->count=trace(p->n,p->k,p->bins,need,NULL,&p->adds);
    if(p->count){
        p->ops=malloc(p->count*sizeof(Op));
        if(!p->ops){free(need);return 0;}
        trace(p->n,p->k,p->bins,need,p->ops,&p->adds);
    }
    free(need); return 1;
}
