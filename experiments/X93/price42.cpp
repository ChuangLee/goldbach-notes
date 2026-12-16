#include <algorithm>
#include <cstdint>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <limits>
using namespace std;
using U=__uint128_t;
using L=uint64_t;
constexpr L D=L(1)<<45;
constexpr U Scale=U(1)<<92;
static inline void add(U& a,U z){assert(~U(0)-a>=z);a+=z;}
static inline U ceildiv(U x,L y){return (x+y-1)/y;}

int main(int argc,char**argv){
 int n=argc>1?atoi(argv[1]):3200;if(n%800||n<800||n>16000)return 1;
 int d=n*89/200;
 const int c=16, R=c*n;
 vector<L> G(R/2+1),P(R/2+1);
 for(int i=R/5;i<R/2;i++){
   L den=L(i)*(R-i);
   G[i+1]=G[i]+ceildiv(U(D)*R,den);
   P[i+1]=P[i]+ceildiv(U(D)*min(R,5*(i+1)-R),den);
 }
 U A=0,B=0,H=0;
 long long count=0;
 for(int t=n*3/10;t*24<11*n;t++)for(int u=n/2-t-1;3*u<n-t;u++){
   int x=t+1,y=u+1;
   int h=min(n/2,n*7/32-t+3*y);
   int Z=min({n/2,max(y,n*103/32-4*t-3*u),max(n-t-u,h)});
   if(t<d&&Z<=d)continue;
   int B2=(c*(n*3+4*y)+6)/7;
   int L3=(2*c*(55*n/32-t)+4)/5;
   int L1=(c*(199*n/32-t+3*y)+12)/13;
   int B21=c*(2*n+2*y-t)/4;
   for(int v=max(u,(n+5)/6-y-1);2*v<n-t-u;v++){
     int w=n-t-u-v;int wl=max(v,w-3),z=v+1;
     if(min(wl,u+v)>2*n-4*t)continue;
     int key=min({Z,max(z,n*103/32-4*t-3*v),max(n-t-v,7*n/32-t+3*z),
        max(y+z,103*n/32-4*t-3*(u+v)),max(w,7*n/32-t+3*(y+z)),2*(y+z)});
     L mass=L(t)*u*v*wl;
     if(t<d){
       if(key<=d)continue;
       int b1=c*(3*n/2+2*y+z)/4, l2=c*(n/2+y+z-t);
       int high=min(c*key,max({min(b1,l2),min({b1,L1,L3}),min({B2,l2,B21}),min(B2,L3)}));
       if(high<=c*d)continue;
       int f=min(n,5*x-n)+min({0,5*x-2*n,5*(x+y)-3*n,5*(x+y+z)-4*n});
       if(f<=0)continue;
       add(A,ceildiv((U(4*f)*(G[high]-G[c*d]))<<47,mass));
     }else{
       int low=max({R/5,c*(n-2*key),c*(n/2-y-z),2*c*(t+9*n/32)/7});
       if(low>=c*key)continue;
       add(B,ceildiv((U(4*n)*(P[c*key]-P[low]))<<47,mass));
     }
     count++;
   }
 }
 // H(delta) < 2 T (1-log T)/(1-T^2), T=11/100; -log T<2.21.
 vector<L> logs(n+1),h(n/10+1);
 h[0]=ceildiv(U(7062)*D,9879);
 for(int j=2;j<=n;j++) {
   logs[j]=logs[j-1];
   for(int i=128*(j-1);i<128*j;i++)logs[j]+=ceildiv(D,i);
 }
 // A lower cutoff l on the two remaining coordinates of a marked C.
 for(int l=1;l<=n/10;l++) {
   U val=0;
   for(int z=0;z<n/2-d;z++) {
     L lg=z<l?logs[n/2+z+1-l]-logs[l]:logs[n]-logs[2*z];
     val+=ceildiv(U(lg)*n,L(n/2-z-1)*(n/2+z+1));
   }
   h[l]=L(min(val,U(h[0])));
 }
 // For u+t<1/2 use 4P(u), otherwise 2(3-10t), apart from the common factor 2.
 for(int t=n/4;t<3*n/10;t++)for(int u=n/5;3*u<n-t;u++){
   int f=0;
   if(u+t<=n/2)f=max(f,4*(5*(u+1)-n));
   if(u+t+2>=n/2)f=max(f,2*(3*n-10*t));
   for(int v=max(u,n-2*t-u-3);2*v<n-t-u;v++){
     int w=max(v,n-t-u-v-3);
     int l=max(0,n/2-u-v-2);
     add(H,ceildiv((U(2*f)*h[l])<<47,L(t)*u*v*w));
   }
 }
 auto report=[](U z){assert(z<Scale/16);return static_cast<unsigned long long>((z*1000000000000ULL+Scale-1)/Scale);};
 printf("{\"n\":%d,\"count\":%lld,\"h42a_e12\":%llu,\"h42b_e12\":%llu,\"c43_e12\":%llu}\n",n,count,report(A),report(B),report(H));
}
