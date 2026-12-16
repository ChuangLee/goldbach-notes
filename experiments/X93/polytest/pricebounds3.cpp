#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
#include <cstdint>
using namespace std;
using I=int64_t;
using T=array<I,3>;
using J=array<I,4>;
I S;
long long n33=0,n43=0,nopen=0,n5=0,nmatch=0,ntouch=0,ntails=0;
bool PP(I x,I d,I t){
  return 2*x>S&&0<d&&d<t&&t<x&&x<S&&32*(4*x-3*d)<25*S+32*t&&4*x-d-t<2*S;
}
bool raw(J q,T l){
  sort(q.begin(),q.end());
  auto [u,v,w,t]=q;auto [a,b,c]=l;
  if(2*(u+v+a)<S)return false;
  for(I p:{u,v,w})if(min(p,S-t-p)>2*S-4*t)return false;
  for(I p:{a,b}){
    if(2*S-4*c+u<p&&p<3*c-S-2*u)return false;
    if(PP(a+b,p,t))return false;
  }
  for(I p:{u,v,w,u+v,u+w,v+w})if(PP(S-t,p,c))return false;
  return true;
}
I E(I s){return 200*s>89*S;}
I L0(I s){return max(I(0),min(S,5*s-S));}
I P0(I s){return E(s)?0:L0(s);}
I E0(T c,T h){
  I z=16*S;
  for(I x:c)for(I y:h)z-=8*(P0(x)*E(y)+E(x)*P0(y))+3*S*E(x)*E(y);
  return z;
}

long long pairs0=0,bad0=0,pos=0,negA=0,negB=0;
I F4(J q,I s){
   auto k=[&](I x){return I(8)*(P0(x)*E(s)+E(x)*P0(s))+3*S*E(x)*E(s);};
   if(2*(q[0]+q[3])<S)return 2*k(q[0]);
   return k(q[0])+k(q[1])+k(q[2])-k(q[3]);
}
void check(J q,T cc,I a,int n){
  I F=F4(q,a);if(!F)return;
  auto [uu,vv,ww,tt]=q;
  if(uu==vv||vv==ww||ww==tt||2*(uu+tt)==S||200*tt==89*S||10*tt==3*S)return;
  int u=uu*n/S,v=vv*n/S,t=tt*n/S,c=16,d=89*n/200;
  if(F>0){
    assert(t>=n/4&&t<3*n/10);
    assert(u>=n/5&&3*u<n-t);
    assert(v>=max(u,n-2*t-u-3)&&2*v<n-t-u);
    int f=0;
    if(u+t<=n/2)f=max(f,4*(5*(u+1)-n));
    if(u+t+2>=n/2)f=max(f,2*(3*n-10*t));
    assert(200*a>89*S&&F*n<=f*4*S);
    assert(max(0,n/2-u-v-2)*S<=cc[0]*n);
    pos++;return;
  }
  assert(t>=n*3/10&&t*24<11*n);
  assert(u>=n/2-t-1&&3*u<n-t);
  assert(v>=max(u,(n+5)/6-u-2)&&2*v<n-t-u);
  int x=t+1,y=u+1,z=v+1;
  int h=min(n/2,n*7/32-t+3*y);
  int Z=min({n/2,max(y,n*103/32-4*t-3*u),max(n-t-u,h)});
  int w=n-t-u-v;int wl=max(v,w-3);
  assert(I(wl)*S<=n*ww);
  assert(min(wl,u+v)<=2*n-4*t);
  int key=min({Z,max(z,n*103/32-4*t-3*v),max(n-t-v,7*n/32-t+3*z),
       max(y+z,103*n/32-4*t-3*(u+v)),max(w,7*n/32-t+3*(y+z)),2*(y+z)});
  assert(a*n<=I(key)*S);
  if(t<d){
    int B2=(c*(n*3+4*y)+6)/7;
    int L3=(2*c*(55*n/32-t)+4)/5;
    int L1=(c*(199*n/32-t+3*y)+12)/13;
    int B21=c*(2*n+2*y-t)/4;
    int b1=c*(3*n/2+2*y+z)/4,l2=c*(n/2+y+z-t);
    int high=min(c*key,max({min(b1,l2),min({b1,L1,L3}),min({B2,l2,B21}),min(B2,L3)}));
    assert(a*c*n<=I(high)*S&&a*n>I(d)*S);
    int f=min(n,5*x-n)+min({0,5*x-2*n,5*(x+y)-3*n,5*(x+y+z)-4*n});
    assert(-2*F*n<=4*I(f)*4*S);
    negA++;
  }else{
    int low=max({c*n/5,c*(n-2*key),c*(n/2-y-z),2*c*(t+9*n/32)/7});
    assert(I(low)*S<=c*n*a);
    assert(-2*F<=4*L0(a)*4);
    negB++;
  }
}
int main(){
  for(int b:{32,47,64,73,96,127,160,200}){
    S=b;vector<T> cc;
    for(int a=1;a*3<=b;a++)for(int h=a;2*h<=b-a;h++)if(2*(b-a-h)<b)cc.push_back({a,h,b-a-h});
    for(int u=1;4*u<=b;u++)for(int v=u;3*v<=b-u;v++)for(int w=v;2*w<=b-u-v;w++){
      int t=b-u-v-w;if(2*t>=b)continue;
      J q={u,v,w,t};
      for(auto c:cc){
        pairs0++;if(!raw(q,c))continue;bad0++;
        for(I s:c)for(int n:{800,12800})check(q,c,s,n);
      }
    }
    cout<<b<<" "<<pairs0<<" "<<bad0<<" "<<pos<<" "<<negA<<" "<<negB<<"\n"<<flush;
  }
}
