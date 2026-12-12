// 第二种独立方法复核分次阶梯例外：Omega 用最小素因子递推（不是按素数幂累加），
// 和集用逐个 N 直接找见证（不是 FFT）。用法: ./recheck X
#include <stdio.h>
#include <stdlib.h>
int main(int argc,char**argv){
  int X=argc>1?atoi(argv[1]):1000000;
  int *spf=calloc(X+1,sizeof(int)); unsigned char *Om=calloc(X+1,1);
  for(int i=2;i<=X;i++) if(!spf[i]) for(long j=i;j<=X;j+=i) if(!spf[j]) spf[j]=i;
  for(int i=2;i<=X;i++) Om[i]=Om[i/spf[i]]+1;
  int ms[]={2,3,4,5,6,8};
  int *A=malloc(sizeof(int)*(X+1));
  for(int k=0;k<6;k++){
    int m=ms[k]; int nA=0;
    for(int n=1;n<=X;n++) if(Om[n]%m==1%m) A[nA++]=n;
    int cnt=0,mx=0,cnte=0;
    for(int N=2;N<=X;N++){
      int ok=0;
      for(int i=0;i<nA && 2*A[i]<=N;i++){ int b=N-A[i]; if(Om[b]%m==1%m){ok=1;break;} }
      if(!ok){cnt++; mx=N; if(N%2==0)cnte++; if(X<=200000||m<=3) ; }
    }
    printf("m=%d |A|=%d exceptions in [2,%d]: %d (even %d), largest %d\n",m,nA,X,cnt,cnte,mx);
  }
  // m=3 的例外逐个打印
  {int m=3; printf("E_3:"); for(int N=2;N<=X;N++){int ok=0; for(int a=1;2*a<=N;a++) if(Om[a]%m==1&&Om[N-a]%m==1){ok=1;break;} if(!ok)printf(" %d",N);} printf("\n");}
  return 0;}
