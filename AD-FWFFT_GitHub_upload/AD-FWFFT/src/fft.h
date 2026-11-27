#ifndef FFT_H
#define FFT_H
#include <stddef.h>
#define MAX_N 65536
#define PI 3.14159265358979323846
typedef struct { double re, im; } Complex;
typedef enum { BASE, FULL_CACHE, PRUNE_CACHE } Mode;
typedef struct { int a,b,j,len; unsigned mask; } Op;
typedef struct { int n,k; Mode mode; int *bins; Op *ops; Complex *w; size_t count,adds; } Plan;
int baseline(Complex *a,int n);
int plan_init(Plan *p,int n,const int *bins,int k,Mode mode);
void plan_free(Plan *p);
void execute(const Plan *p,const Complex *x,Complex *work,Complex *out);
#endif
