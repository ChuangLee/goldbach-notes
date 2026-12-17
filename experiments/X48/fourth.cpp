// Integer lower sums for the fourth alternative. Tighter weights use
// the exact z^{-2} integral and midpoint convexity on the other axes.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
using I = __int128_t;
using L = long long;
constexpr L Q=100000000000000000LL;
constexpr int M=65536, TOP=10*M;
L flo(I a, L b){return (L)(a/b);}
L cei(I a,L b){return (L)((a+b-1)/b);}
struct Table {
  vector<L> lo,hi;
  Table():lo(TOP+1),hi(TOP+1) {
    // Directed DDE sums. First enclose L=x*f0 and U=x*F0.
    vector<L> A(TOP+1),B(TOP+1),C(TOP+1,2*Q),D(TOP+1,2*Q);
    for(int j=2*M;j<TOP;++j){
      int i=j-M;
      A[j+1]=A[j]+C[i]/(i+1);
      B[j+1]=B[j]+cei(D[i+1],i);
      C[j+1]=C[j]+A[i]/(i+1);
      D[j+1]=D[j]+cei(B[i+1],i);
    }
    for(int j=2*M;j<=TOP;++j){
      lo[j]=flo(I(A[j])*M,j);
      hi[j]=cei(I(B[j])*M,j);
      assert(0<=lo[j]&&lo[j]<=hi[j]&&hi[j]<=Q);
    }
    // Exact series on the first arc narrows the DDE bounds.
    for (int j=2*M;j<=4*M;++j){
      L m=j-2*M;
      L x=flo(I(m)*Q,j),X=cei(I(m)*Q,j);
      L a=0,b=1; // Q*(1/2)^61/(1-1/4)<1 covers tail from term 61.
      for(int i=1;i<=59;i+=2){
        a+=x/i;b+=(X+i-1)/i;
        x=flo(I(x)*m*m,L(j)*j);
        X=cei(I(X)*m*m,L(j)*j);
      }
      lo[j]=max(lo[j],flo(I(a)*4*M,j));hi[j]=min(hi[j],cei(I(b)*4*M,j));
      assert(0<=lo[j]&&lo[j]<=hi[j]&&hi[j]<=Q);
    }
  }
};
void run(int n,const Table &F){
  assert(n%128==0&&n<=8192&&n>=512);
  // Exponents i,j,k,h in 1/n. Level integers in 1/(64 n).
  const int mu=25*n/128,peak=153*n/4;
  auto V=[&](int x){return min(32*(n+x),57*n-96*x);};
  auto top=[&](int a,int width){return V(max(a,min(mu,a+width)));};
  auto low=[&](int a,int width){return min(V(a),V(a+width));};
  L hist[4]={},cnt[4]={},tot=0,visited=0,charged=0;
  for(int i=n*9/100;i+1<=n*22/100;++i){
    int cap=low(i,1);
    if(cap<=128*(i+1))continue;
    for(int j=n/25;j<i&&64*(i+1+3*(j+1))<cap;++j){
      int t2=max(top(i,1),top(i+j,2));
      for(int k=n/30;k<j;++k){
        int P=i+j+k;
        int T=max(t2,max(top(i+k,2),top(P,3)));
        int sr=top(j+k,2);
        if(sr>64*(j+k+2*i))T=max(T,sr);
        if(T>=peak)continue;
        // A positive contribution needs X<TOP/M, W > P3max+3zmax.
        // U3-P3 is coordinatewise decreasing on each feasible branch.
        // The 23 branch is included whenever it might be feasible.
        int tail=max({V(i),V(i+j),V(i+k),V(P)});
        if(sr>64*(j+k+2*i))tail=max(tail,V(j+k));
        tail-=64*P;
        int last=min(k-1,(peak-1-64*(P+6))/(64*3));
        for(int h=max(n/40,tail/(64*11)+1);h<=last;++h){
          ++visited;
          int B=max(T,64*(P+3+3*(h+1)));
          int W=B,route=-1;
          auto hit=[&](int key,int x,int width,int complement){
            int w=low(x,width);
            if(w>W&&w>64*complement){W=w;route=key;}
          };
          hit(0,i+h,2,i+h+2+max(2*(j+1),j+1+2*(k+1)));
          hit(1,j+h,2,j+h+2+max(2*(i+1),i+1+2*(k+1)));
          hit(2,k+h,2,k+h+2+max(2*(i+1),i+1+2*(j+1)));
          hit(3,j+k+h,3,j+k+h+3+2*(i+1));
          if(route<0)continue;
          int x=max(2*M,int(cei(L(tail)*M,64*h))-M);
          if(x>=TOP)continue;
          int y=min(TOP,x+int(L(W-B)*M/(64*(h+1))));
          L fee=F.lo[y]-F.hi[x];
          if(fee<=0)continue;
          L term=flo(I(8)*fee*n,L(2*i+1)*(2*j+1)*(2*k+1)*h*(h+1));
          if(term<=0)continue;
          assert(term<90*Q-tot);
          ++cnt[route];hist[route]+=term;tot+=term;++charged;
        }
      }
    }
  }
  cout<<"{\"n\":"<<n<<",\"f_mesh\":"<<M<<",\"scale\":"<<Q<<",\"visited\":"<<visited<<",\"charged\":"<<charged<<",\"units\":"<<tot<<",\"slots\":[";
  for(int i=0;i<4;i++){
    cout<<(i?",":"")<<"[\""<<array<const char*,4>{"14","24","34","234"}[i]<<"\","<<cnt[i]<<","<<hist[i]<<"]";
  }
  cout<<"]}"<<endl;
}
int main(int argc,char**argv){
  Table F;
  for(int i=1;i<argc;i++)run(atoi(argv[i]),F);
}
