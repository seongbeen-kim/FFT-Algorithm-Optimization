#include "ad_fwfft.h"
#include <stdio.h>
#include <math.h>
#include <string.h>
static double maxerr;static int checks;
static Complex direct(const Complex *x,int n,int k){Complex y={0};for(int i=0;i<n;i++){double a=-2*PI*i*k/n,c=cos(a),s=sin(a);y.re+=x[i].re*c-x[i].im*s;y.im+=x[i].re*s+x[i].im*c;}return y;}
int main(void){
    for(int n=1;n<=128;n*=2){Complex x[128],w[128],out[128];int bins[128];
        int patterns=n==8?255:4;
        for(int pat=0;pat<patterns;pat++){
            int k=0;for(int i=0;i<n;i++)if(n==8?((pat+1)>>i)&1:pat==0?1:pat==1?i==0:pat==2?i==n-1:i%3==0)bins[k++]=i;
            for(int m=BASE;m<=PRUNE_CACHE;m++){
                Plan p;if(!plan_init(&p,n,bins,k,(Mode)m))return 1;
                for(int frame=0;frame<2;frame++){
                    for(int i=0;i<n;i++)x[i]=(Complex){sin(.37*i+frame),cos(.12*i+2*frame)};
                    execute(&p,x,w,out);
                    for(int j=0;j<k;j++){Complex q=direct(x,n,bins[j]);double e=hypot(q.re-out[j].re,q.im-out[j].im);if(e>maxerr)maxerr=e;checks++;if(e>1e-9)return 2;}
                }plan_free(&p);
            }
        }
    }
    Plan p;int b[]={1,5};if(!plan_init(&p,8,b,2,PRUNE_CACHE)||p.count!=7||p.adds!=8)return 3;plan_free(&p);
    int invalid[]={2,1};if(plan_init(&p,8,invalid,2,PRUNE_CACHE))return 4;
    static Complex training[TRAIN][N],x[N];int all[K];for(int k=0;k<K;k++)all[k]=k;
    if(!plan_init(&p,N,all,K,FULL_CACHE))return 5;
    for(int t=0;t<TRAIN;t++)for(int i=0;i<N;i++)training[t][i]=(Complex){cos(2*PI*20*i/N),0};
    Normal m;learn(&m,&p,(const Complex (*)[N])training);if(m.freq[20]!=1||m.freq[137]!=0)return 6;
    Detector d;detector_init(&d,&m,&p,2,5,.3);
    for(int t=0;t<=7;t++){
        for(int i=0;i<N;i++)x[i]=(Complex){cos(2*PI*20*i/N)+(t>=1&&t<=6?.8*cos(2*PI*137*i/N):0),0};
        if(!detector_step(&d,x,t))return 7;
        if(t>=1&&t<5&&(d.alarm[137]||d.anomaly[137]!=0||d.used==&p))return 8;
        if((t==5||t==6)&&(!d.alarm[137]||d.anomaly[137]<.3))return 9;
        if(t==6&&d.used==&p)return 10;
        if(t==7&&d.alarm[137])return 11;
    }
    detector_free(&d);plan_free(&p);
    printf("PASS: %d direct DFT coefficient checks; max abs error %.12g\n",checks,maxerr);
    puts("PASS: N=8 all nonempty bin masks, 2 frames, 3 modes; N=1..128 patterns; DAG count; invalid input; unseen anomaly, full scan, tracking, clearing");return 0;
}
