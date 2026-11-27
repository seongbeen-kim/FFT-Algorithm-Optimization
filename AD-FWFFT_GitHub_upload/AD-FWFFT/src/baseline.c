/* Preserve the submitted FFT function verbatim, including its arithmetic. */
#define main original_cli_main
#include "original.c"
#undef main
int baseline(Complex *a,int n) { return fft(a,n); }
