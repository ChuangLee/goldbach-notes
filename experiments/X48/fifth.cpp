// Fifth-slot supplement, after fourth.cpp or fourthmid.cpp only.
// c++ -O3 -std=c++17 fifth.cpp -o fifth
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
using namespace std;
using I=__int128_t;
using L=long long;
constexpr L Q=100000000000000000LL;
int peak,mu,N;
inline int V(int x){return min(32*(N+x),57*N-96*x);}
inline int hi(int x,int width){return V(max(x,min(mu,x+width)));}
inline int lo(int x,int width){return min(V(x),V(x+width));}
inline int active(int x,int width,int complement){
  return V(x)>64*complement ? hi(x,width) : 0;
}
inline int pick(int x,int width,int complement){
  int v=lo(x,width);return v>64*complement ? v : 0;
}
void run(int n){
  assert(n%128==0&&n>=512&&n<=3072);
  N=n;peak=153*n/4;mu=25*n/128;
  L hist[6]={},cnt[6]={},visited=0,charged=0;
  I sum=0;
  for(int i=n*9/100;i+1<=22*n/100;++i){
    int T=lo(i,1);
    if(128*(i+1)>=T)continue;
    for(int j=n/25;j<i&&64*(i+1+3*(j+1))<T;++j){
      int t2=max(hi(i,1),hi(i+j,2));
      for(int k=n/30;k<j;++k){
        int P=i+j+k;
        int T3=max(max(t2,hi(i+k,2)),max(hi(P,3),active(j+k,2,2*i+j+k)));
        if(T3>=peak)continue;
        int last=min(k-1,(T-1-64*(P+6))/(64*3));
        for(int h=max(n/50,(T3-64*P)/(64*5)+1);h<=last;++h){
          int U=max(T3,active(i+h,2,i+h+max(2*j,j+2*k)));
          U=max(U,active(j+h,2,j+h+max(2*i,i+2*k)));
          U=max(U,active(k+h,2,k+h+max(2*i,i+2*j)));
          U=max(U,active(j+k+h,3,j+k+h+2*i));
          if(U>=peak)continue;
          int P4=P+h;
          int a=i+1,c=j+1,d=k+1,e=h+1;
          int u1=a+max(max(2*c,c+2*d),c+d+2*e);
          int u2=c+max(max(2*a,a+2*d),a+d+2*e);
          int u3=d+max(max(2*a,a+2*c),a+c+2*e);
          int u23=c+d+max(2*a,a+2*e);
          int u24=c+e+max(2*a,a+2*d);
          int u34=d+e+max(2*a,a+2*c);
          int D=U-64*P4;
          for(int b=max(n/100,D/256+1);b<h;++b){
            ++visited;
            int W=U,key=-1;
            auto hit=[&](int q,int v){if(v>W){W=v;key=q;}};
            hit(0,pick(i+b,2,u1+b+1));
            hit(1,pick(j+b,2,u2+b+1));
            hit(2,pick(k+b,2,u3+b+1));
            hit(3,pick(j+k+b,3,u23+b+1));
            hit(4,pick(j+h+b,3,u24+b+1));
            hit(5,pick(k+h+b,3,u34+b+1));
            if(key<0)continue;
            L B=64*b,C=64*(b+1),X=D-B;
            assert(B<X&&X<3*B);
            L Y=min(3*B*C,X*C+(W-U)*B);
            // F0(x)-F0(x+delta) >= 2*(B/X-BC/Y), x=X/B, delta=(W-U)/C.
            L fee=L((I(Q)*2*B*(Y-X*C))/(I(X)*Y));
            L term=L((I(fee)*16*n)/(I(2*i+1)*(2*j+1)*(2*k+1)*(2*h+1)*b*(b+1)));
            if(term<=0)continue;
            hist[key]+=term;sum+=term;++charged;++cnt[key];assert(sum<Q);
          }
        }
      }
    }
  }
  cout<<"{\"n\":"<<n<<",\"scale\":"<<Q<<",\"visited\":"<<visited<<",\"charged\":"<<charged<<",\"units\":"<<L(sum)<<",\"slots\":[";
  for(int i=0;i<6;i++){
    cout<<(i?",":"")<<"[\""<<array<const char*,6>{"15","25","35","235","245","345"}[i]<<"\","<<cnt[i]<<","<<hist[i]<<"]";
  }
  cout<<"]}"<<endl;
}
int main(int argc,char**argv){for(int i=1;i<argc;i++)run(atoi(argv[i]));}
