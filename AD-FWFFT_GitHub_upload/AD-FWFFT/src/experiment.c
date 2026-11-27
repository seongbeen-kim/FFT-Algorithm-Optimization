#include "ad_fwfft.h"
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#define FRAMES 600
#define REPS 7
#define SCENARIOS 4
static Complex train[TRAIN][N],frames[FRAMES][N],ref[FRAMES][K];
static unsigned char truth[FRAMES][K];
static uint32_t seed;
static double rnd(void){seed=1664525u*seed+1013904223u;return (seed>>8)/8388608.0-1;}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return 1e6*t.tv_sec+1e-3*t.tv_nsec;}
static const char *scenarios[]={"stable","persistent","burst","known_drop"};
static void signal(Complex *x,int t,int s){
    double phase=PI*rnd(),a41=.60+.02*rnd(),a20=1+.02*rnd(),a73=.4+.02*rnd();
    if(s==3&&t>=250&&t<270)a41=.05;
    for(int i=0;i<N;i++){
        double a=2*PI*i/N;
        double v=a20*cos(20*a+phase)+a41*cos(41*a-phase)+a73*cos(73*a+2*phase)+.04*rnd();
        if(s==1&&t>=201)v+=.8*cos(137*a+phase);
        if(s==2&&t>=353&&t<357)v+=.9*cos(211*a-phase);
        x[i]=(Complex){v,0};
    }
}
static void generate(int s,const Plan *full){
    seed=20261126;Complex work[N];
    for(int t=0;t<FRAMES;t++){
        signal(frames[t],t,s);execute(full,frames[t],work,ref[t]);
        for(int k=0;k<K;k++)truth[t][k]=(s==1&&t>=201&&k==137)||(s==2&&t>=353&&t<357&&k==211)||(s==3&&t>=250&&t<270&&k==41);
    }
}
typedef struct {double us,energy,err;size_t mul,adds,coeff,tp,fp,fn,tn,main_hit,main_total;int scans,rebuilds,delay;} Result;
static Result run(const Normal *model,const Plan *full,int adaptive,int period,double threshold,FILE *trace,const char *scenario){
    Detector d;detector_init(&d,model,full,adaptive,period,threshold);Result r={0};r.delay=-1;int onset=-1;double lost=0,total=0;
    for(int t=0;t<FRAMES;t++){
        double start=now();if(!detector_step(&d,frames[t],t))exit(2);r.us+=now()-start;
        const Plan *p=d.used;r.mul+=p->count;r.adds+=p->adds;r.coeff+=p->k;r.scans+=p==full;
        int j=0,frame_truth=0,frame_tp=0,frame_fp=0;
        for(int k=0;k<K;k++){
            int observed=j<p->k&&p->bins[j]==k,actual=truth[t][k],alarm=d.alarm[k];
            if(actual){frame_truth++;if(onset<0)onset=t;if(alarm){r.tp++;frame_tp++;if(r.delay<0)r.delay=t-onset;}else r.fn++;}else if(alarm){r.fp++;frame_fp++;}else r.tn++;
            double a=amplitude(ref[t][k],k),e=a*a*(k==0||k==N/2?1:.5);total+=e;
            if(a>=PRESENCE){r.main_total++;if(observed&&amplitude(d.out[j],k)>=PRESENCE)r.main_hit++;}
            if(observed){double err=hypot(d.out[j].re-ref[t][k].re,d.out[j].im-ref[t][k].im);if(err>r.err)r.err=err;j++;}else lost+=e;
        }
        if(trace)fprintf(trace,"%s,%d,%d,%d,%d,%d,%d,%.6f,%.6f\n",scenario,t,p==full,p->k,frame_truth,frame_tp,frame_fp,d.anomaly[137],d.anomaly[211]);
    }
    double end=now();r.rebuilds=d.rebuilds;detector_free(&d);r.us+=now()-end;r.energy=lost/total;return r;
}
static int cmp(const void *a,const void *b){double x=*(const double*)a,y=*(const double*)b;return (x>y)-(x<y);}
static void row(const char *scenario,const char *mode,int period,double th,const Normal *m,const Plan *p,int adaptive,FILE *trace){
    double times[REPS];Result r={0};
    for(int i=0;i<REPS;i++){r=run(m,p,adaptive,period,th,i==0?trace:NULL,scenario);times[i]=r.us;}
    qsort(times,REPS,sizeof(double),cmp);
    printf("%s,%s,%d,%.2f,%.3f,%.3f,%.3f,%zu,%zu,%zu,%d,%d,%zu,%zu,%zu,%zu,%zu,%zu,%.9g,%.9g,%d\n",scenario,mode,period,th,times[REPS/2],times[0],times[REPS-1],r.mul,r.adds,r.coeff,r.scans,r.rebuilds,r.tp,r.fp,r.fn,r.tn,r.main_hit,r.main_total,r.energy,r.err,r.delay);
    if(r.err>1e-8){fprintf(stderr,"coefficient mismatch\n");exit(3);}
}
int main(void){
    int bins[K];for(int k=0;k<K;k++)bins[k]=k;Plan full,base;
    if(!plan_init(&full,N,bins,K,FULL_CACHE)||!plan_init(&base,N,bins,K,BASE))return 2;
    seed=20261125;for(int t=0;t<TRAIN;t++)signal(train[t],t,0);Normal model;double t0=now();learn(&model,&full,(const Complex (*)[N])train);fprintf(stderr,"training_us=%.3f\n",now()-t0);
    FILE *tr=fopen("results/trace.csv","w");if(!tr)return 2;fputs("scenario,frame,full_scan,bins,truth,tp,fp,weight137,weight211\n",tr);
    puts("scenario,mode,period,threshold,median_us,min_us,max_us,muls,adds,coefficients,full_scans,rebuilds,tp,fp,fn,tn,main_hit,main_total,omitted_energy,max_error,delay_frames");
    for(int s=0;s<SCENARIOS;s++){
        generate(s,&full);row(scenarios[s],"original",1,0,&model,&base,0,NULL);row(scenarios[s],"cached",1,0,&model,&full,0,NULL);
        row(scenarios[s],"fw_only",10,.3,&model,&full,1,NULL);
        for(int p=5;p<=20;p*=2)for(int h=0;h<2;h++){
            double th=h?.7:.3;row(scenarios[s],"ad",p,th,&model,&full,2,p==10&&!h?tr:NULL);
        }
    }
    fclose(tr);plan_free(&base);plan_free(&full);return 0;
}
