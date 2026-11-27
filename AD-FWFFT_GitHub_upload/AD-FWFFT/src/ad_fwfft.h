#ifndef AD_FWFFT_H
#define AD_FWFFT_H
#include "fft.h"
#define N 1024
#define K (N/2+1)
#define TRAIN 40
#define PRESENCE 0.15
#define ABS_TOL 0.12
#define ALPHA 0.6
/* Fixed-size real signal prototype: N=1024, one-sided spectrum. */
typedef struct {double freq[K],mean[K],tol[K];} Normal;
typedef struct {
    const Normal *normal; const Plan *full;
    Plan partial; double anomaly[K];
    int period, adaptive, rebuilds; /* 0=full, 1=frequency only, 2=AD */ double threshold;
    Complex work[N],out[K]; unsigned char alarm[K];
    const Plan *used;
} Detector;
double amplitude(Complex z,int k);
void learn(Normal *m,const Plan *full,const Complex frames[TRAIN][N]);
void detector_init(Detector *d,const Normal *m,const Plan *full,int adaptive,int period,double threshold);
int detector_step(Detector *d,const Complex x[N],int t);
void detector_free(Detector *d);
#endif
