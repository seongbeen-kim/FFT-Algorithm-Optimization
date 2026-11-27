#include "ad_fwfft.h"
#include <math.h>
#include <string.h>
double amplitude(Complex z,int k){return hypot(z.re,z.im)*(k==0||k==N/2?1.0:2.0)/N;}
/* Learn only verified healthy frames. Welford mean/variance. */
void learn(Normal *m,const Plan *full,const Complex frames[TRAIN][N]){
    memset(m,0,sizeof(*m)); double m2[K]={0}; Complex work[N],out[K];
    for(int t=0;t<TRAIN;t++){
        execute(full,frames[t],work,out);
        for(int k=0;k<K;k++){
            double a=amplitude(out[k],k),delta=a-m->mean[k];
            m->freq[k]+=(a>=PRESENCE);m->mean[k]+=delta/(t+1);m2[k]+=delta*(a-m->mean[k]);
        }
    }
    for(int k=0;k<K;k++){m->freq[k]/=TRAIN;m->tol[k]=fmax(ABS_TOL,6*sqrt(fmax(0,m2[k]/(TRAIN-1))));}
}
void detector_init(Detector *d,const Normal *m,const Plan *full,int adaptive,int period,double threshold){
    memset(d,0,sizeof(*d));d->normal=m;d->full=full;d->adaptive=adaptive;d->period=period;d->threshold=threshold;
}
/* Unknown/unobserved bins are not treated as zero; only observed bins update. */
int detector_step(Detector *d,const Complex x[N],int t){
    const Plan *p=d->full; int bins[K],n=0;
    if(d->adaptive && t%d->period!=0){
        for(int k=0;k<K;k++)
            if(fmax(d->normal->freq[k],d->adaptive==2?d->anomaly[k]:0.0)>=d->threshold) bins[n++]=k;
        if(n){
            if(n!=d->partial.k||memcmp(bins,d->partial.bins,(size_t)n*sizeof(int))){
                plan_free(&d->partial);
                if(!plan_init(&d->partial,N,bins,n,PRUNE_CACHE))return 0;
                d->rebuilds++;
            }
            if(d->partial.count<d->full->count) p=&d->partial;
        }
    }
    execute(p,x,d->work,d->out);memset(d->alarm,0,sizeof(d->alarm));
    for(int j=0;j<p->k;j++){
        int k=p->bins[j];double a=amplitude(d->out[j],k);
        int abnormal=fabs(a-d->normal->mean[k])>d->normal->tol[k];
        d->alarm[k]=(unsigned char)abnormal;
        if(d->adaptive==2)d->anomaly[k]=(1-ALPHA)*d->anomaly[k]+ALPHA*abnormal;
    }
    d->used=p;return 1;
}
void detector_free(Detector *d){plan_free(&d->partial);}
