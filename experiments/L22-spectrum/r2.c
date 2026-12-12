// L22: r(n)=r_2(n)/4 pointwise dilation moments. RUN: tools/run-limited.sh -m 2 ./r2   Memory: spf int32 256MB + r int16 128MB.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define M 64000000
int main(){
  int *spf=calloc(M+1,sizeof(int)); short *r=malloc((size_t)(M+1)*2);
  for(long i=2;i<=M;i++) if(!spf[i]) for(long j=i;j<=M;j+=i) if(!spf[j]) spf[j]=(int)i;
  r[0]=0;
  for(long n=1;n<=M;n++){ long m=n; long v=1;
    while(m>1){int p=spf[m]; int a=0; while(m%p==0){m/=p;a++;}
      if(p==2){} else if(p%4==1) v*=(a+1); else v*=(a%2==0);} r[n]=(short)v;}
  int ks[]={2,3,5,7,9,10,11,13,15,17,25,65}; int nk=12;
  double preds[]={1,0,5.0/3,0,1,5.0/3,0,26.0/14,0,34.0/18,(3-0.2)/1.2,(10.0/6)*(26.0/14)};
  long Xs[]={100000,984615}; // second: M/65
  printf("# k  pred(limit)  R_k(X)=sum r(N)r(kN)/sum r(N)^2 at X=1e5, X=984615 ; centred corr at X=984615 (mean pi/4 removed)\n");
  for(int i=0;i<nk;i++){int k=ks[i]; printf("%3d  %.4f ",k,preds[i]);
    for(int j=0;j<2;j++){long X=Xs[j]; double s=0,t=0,u=0,m1=0,m2=0; for(long n=1;n<=X;n++){s+=(double)r[n]*r[n]; t+=(double)r[n]*r[k*n]; u+=(double)r[k*n]*r[k*n]; m1+=r[n]; m2+=r[k*n];}
      printf("  %.4f",t/s); if(j==1){double c=t/X-(m1/X)*(m2/X), va=s/X-(m1/X)*(m1/X), vb=u/X-(m2/X)*(m2/X); printf("   %.4f",c/sqrt(va*vb));}}
    printf("\n");}
  // Hecke identity check p=5: R_5(X) = 2 S(X) - R_5(X/5)
  {long X=10000000; double S=0,R=0,Rs=0; for(long n=1;n<=X;n++){S+=(double)r[n]*r[n]; R+=(double)r[n]*r[5*n]; if(n<=X/5) Rs+=(double)r[n]*r[5*n];}
   printf("# Hecke check p=5, X=1e7: R=%.0f  2S-R(X/5)=%.0f\n",R,2*S-Rs);}
  return 0;}
