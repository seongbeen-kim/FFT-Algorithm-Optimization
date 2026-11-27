#include "fft.h"
#include <stdlib.h>
#include <string.h>
int make_schedule(Plan *);
int make_twiddles(Plan *);
void plan_free(Plan *p){free(p->bins);free(p->ops);free(p->w);memset(p,0,sizeof(*p));}
/* Initialize an empty/freed plan. Bins must be sorted and unique. */
int plan_init(Plan *p,int n,const int *bins,int k,Mode mode){
    if(!p) return 0;
    memset(p,0,sizeof(*p));
    if(n<1||n>MAX_N||(n&(n-1))||!bins||k<1||k>n||mode<BASE||mode>PRUNE_CACHE) return 0;
    for(int i=0;i<k;i++) if(bins[i]<0||bins[i]>=n||(i&&bins[i]<=bins[i-1])) return 0;
    p->n=n;p->k=k;p->mode=mode;
    p->bins=malloc((size_t)k*sizeof(int));if(!p->bins) goto fail;
    memcpy(p->bins,bins,(size_t)k*sizeof(int));
    for(int len=n;len>=2;len/=2) p->count+=n/2;
    p->adds=2*p->count;
    if(mode==PRUNE_CACHE&&!make_schedule(p)) goto fail;
    if(mode!=BASE&&!make_twiddles(p)) goto fail;
    return 1;
fail: plan_free(p);return 0;
}
static void reverse(Complex *a,int n){
    for(int i=1,j=0;i<n;i++){
        int bit=n>>1;while(j&bit){j^=bit;bit>>=1;}j^=bit;
        if(i<j){Complex t=a[i];a[i]=a[j];a[j]=t;}
    }
}
static void butterfly(Complex *a,int i,int j,Complex w,unsigned mask){
    Complex u=a[i],z=a[j];
    Complex v={w.re*z.re-w.im*z.im,w.re*z.im+w.im*z.re};
    if(mask&1) a[i]=(Complex){u.re+v.re,u.im+v.im};
    if(mask&2) a[j]=(Complex){u.re-v.re,u.im-v.im};
}
void execute(const Plan *p,const Complex *x,Complex *work,Complex *out){
    memcpy(work,x,(size_t)p->n*sizeof(Complex));
    if(p->mode==BASE) baseline(work,p->n);
    else {
        reverse(work,p->n);
        if(p->mode==FULL_CACHE){
            for(int len=2;len<=p->n;len*=2) for(int b=0;b<p->n;b+=len) for(int j=0;j<len/2;j++)
                butterfly(work,b+j,b+j+len/2,p->w[j*(p->n/len)],3);
        }else{
            for(size_t i=p->count;i>0;i--){Op o=p->ops[i-1];
                butterfly(work,o.a,o.b,p->w[o.j*(p->n/o.len)],o.mask);
            }
        }
    }
    for(int i=0;i<p->k;i++) out[i]=work[p->bins[i]];
}
