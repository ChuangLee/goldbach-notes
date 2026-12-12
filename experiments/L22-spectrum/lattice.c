// L22: divisor and circle problem error terms at integers x<=M.
// RUN: tools/run-limited.sh -m 3 ./lattice   Memory: spf int32 (4M bytes) + two float32 outputs (4M each) = 12M bytes; M=6.4e7 -> 768MB.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define M 64000000
int main(){
  int *spf=calloc(M+1,sizeof(int)); float *D=malloc((size_t)(M+1)*4), *P=malloc((size_t)(M+1)*4);
  if(!spf||!D||!P){fprintf(stderr,"alloc\n");return 1;}
  for(long i=2;i<=M;i++) if(!spf[i]) for(long j=i;j<=M;j+=i) if(!spf[j]) spf[j]=(int)i;
  const double g=0.57721566490153286, pi=3.14159265358979323846;
  long double sd=0, sr=1; // r2(0)=1
  D[0]=P[0]=0;
  for(long n=1;n<=M;n++){
    long m=n; long d=1, r=1;
    while(m>1){int p=spf[m]; int a=0; while(m%p==0){m/=p;a++;}
      d*=(a+1);
      if(p==2){} else if(p%4==1) r*=(a+1); else r*=(a%2==0);}
    // value at integer: half of the jump
    double x=(double)n;
    D[n]=(float)((double)(sd+0.5L*d) - x*(log(x)+2*g-1) - 0.25);
    P[n]=(float)((double)(sr+2.0L*r) - pi*x);
    sd+=d; sr+=4*r;
  }
  FILE*f=fopen("data/D.f32","wb"); fwrite(D,4,M+1,f); fclose(f);
  f=fopen("data/P.f32","wb"); fwrite(P,4,M+1,f); fclose(f);
  printf("done D(1e6)=%.3f P(1e6)=%.3f\n",D[1000000],P[1000000]);
  return 0;}
