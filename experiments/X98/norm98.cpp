// L1 majorant for the finite short-marker dual. No floating point quadrature.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
using namespace std;
using U=__uint128_t;
using I=int64_t;
constexpr U S=U(1)<<72;
struct Range{int lo,hi;};
Range hit(int lo,int hi,int x){return {lo>=x,hi>x};} // open box
Range operator+(Range x,Range y){return {x.lo+y.lo,x.hi+y.hi};}
Range operator-(Range x,Range y){return {x.lo-y.hi,x.hi-y.lo};}
Range operator*(int n,Range y){assert(n>=0); return {n*y.lo,n*y.hi};}
int norm(Range x){return max(abs(x.lo),abs(x.hi));}
struct Bound{
  int n,D,A,B,C,Q,L;
  U count[6]={};
  I blocks[6]={};
  explicit Bound(int size):n(size),D(n/3),A(4*n/15),B(3*n/8),C(11*n/24),Q(7*n/9),L(n/15){
    assert(n>=360 && n%360==0 && n<=7200);
  }
  // The dependent last coordinate lives strictly between w-h and w.
  void add(int k,int v,I denom){
    if(!v)return;
    assert(v<=9 && denom>0);
    U den=5*U(denom);
    U z=(S*2*n*v+den-1)/den;
    count[k]+=z;assert(count[k] >= z);
    blocks[k]++;
  }
  void run(){
    for(int u=A;u<n/2;u++){
      int v=u<D ? 1 : (u<B ? 0 : (u<C ? 3 : 2));
      add(u<D?0:1,v,I(u)*(n-u-1));
    }
    for(int x=L;x<D;x++){
      for(int y=x;2*y<n-x;y++){
        int w=n-x-y, h=max(w-2,y);
        if(w<=D)continue;
        if(y<D){
          int v=w-2<B ? 3 : ((w>C && w-2<n-C) ? 1:0);
          add(2,v,I(x)*y*max(D,h));
        }else{
          // v(T)=3 1[T<B,2x+T>Q]. For the last T use 2x+T=n+x-y.
          Range V={y<B && 2*x+y>=Q,y<B && 2*x+y+3>Q};
          Range W={w<=B && n+x-y-1>=Q,h<B && n+x-y+1>Q};
          add(3,norm(3*(V+W)-2*hit(x,x+1,A)),I(x)*y*h);
        }
      }
    }
    for(int x=L;x<n/4;x++)for(int y=x;3*y<n-x;y++){
      int z0=max(y,n-x-y-B-2);
      for(int z=z0;z<D && 2*z<n-x-y;z++){
        int w=n-x-y-z, h=max(w-3,z);
        if(h>=B)continue;
        int vs=0,vl=0;
        if(h<D){
          // Count a complementary matching by its unique pair containing x.
          int h0=min(D,w);
          Range K=hit(x,x+1,A)+hit(y,y+1,A)+hit(z,z+1,A)+hit(h,h0,A);
          auto middle=[&](int s)->Range{return {s>=C && s+2<=n-C,s+2>C && s<n-C};};
          Range R=middle(x+y)+middle(x+z)+middle(y+z);
          // x+w=n-y-z, and the interval is symmetric.
          vs=norm(2*K+R-Range{6,6});
        }
        if(w>D){
          // T=w. Using independent boxes here is an outer enclosure.
          auto small=[&](int u)->Range{return {min(w,B)+2*u+2<=Q,max(h,D)+2*u<Q};};
          vl=3*norm(small(x)+small(y)+small(z)-Range{1,1});
        }
        if(vs>=vl)add(4,vs,I(x)*y*z*h);
        else add(5,vl,I(x)*y*z*h);
      }
    }
    cout<<"{\"n\":"<<n<<",\"boxes\":[";
    for(int i=0;i<6;i++)cout<<(i?",":"")<<blocks[i];
    cout<<"],\"ceiling_e12\":[";
    uint64_t tot=0;
    for(int i=0;i<6;i++){
      assert(count[i] <= S*2);
      uint64_t cost=uint64_t((count[i]*1000000000000ULL+S-1)/S);
      tot+=cost;
      cout<<(i?",":"")<<cost;
    }
    cout<<"],\"sum_e12\":"<<tot<<"}\n";
  }
};
int main(int c,char** v){
  for(int i=1;i<c;i++)Bound(atoi(v[i])).run();
}
