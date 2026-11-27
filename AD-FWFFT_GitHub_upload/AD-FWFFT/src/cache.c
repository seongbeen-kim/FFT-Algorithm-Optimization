#include "fft.h"
#include <stdlib.h>
#include <math.h>
/* Cache only coefficients, never signal-dependent intermediate results. */
int make_twiddles(Plan *p){
    if(p->n==1) return 1;
    p->w=malloc((size_t)(p->n/2)*sizeof(Complex));
    if(!p->w) return 0;
    for(int i=0;i<p->n/2;i++){
        double a=-2.0*PI*i/p->n;
        p->w[i]=(Complex){cos(a),sin(a)};
    }
    return 1;
}
