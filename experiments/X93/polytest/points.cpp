#define main poly93_entry
#include "../poly93.cpp"
#undef main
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
bool call(Calc& o,T h,T c,I z,int part){
  Poly p(1);
  p[0].h={c[0]*D,c[2]*D,h[0]*D,h[2]*D,z*D,S};
  o.v=&p;o.part=part;
  bool yes=o.accept();
  if(yes){
     I e=E0(c,h)*(part?-2:1);
     assert(o.weight.at(p[0])==D*e);
     if(part){int y=3-part;I den[]={c[0],c[1],c[2],h[0],h[y],z,h[part]-z};
       for(int j=0;j<7;j++)assert(o.denom[j].at(p[0])==D*den[j]);
     }
  }
  return yes;
}
bool hit(Calc& o,T h,T c,I e){
  bool any=false;
  for(int j:{1,2}){
    int n=0;
    for(I z=1;2*z<=h[j];z++){
      J q={h[0],h[3-j],z,h[j]-z};
      bool p=raw(q,c);n43++;
      if(p){n++;nmatch++;}
      if((e<0&&(p||z%11==0))||z==1||2*z==h[j]){
        auto cand=call(o,h,c,z,j);
        assert(cand==(e<0&&p));n5++;
      }
    }
    any|=n>0;
    ntouch+=n==1;
  }
  return any;
}
int main(){
  Calc o;
  for(int b:{32,64,96,128}){
    S=12*b;vector<T> all;
    for(int a=1;a*3<=b;a++)for(int t=a;2*t<=b-a;t++){
      int c=b-a-t;
      if(2*c<b)all.push_back({a*12,t*12,c*12});
    }
    for(auto h:all)for(auto c:all){
      I e=E0(c,h);
      bool yes=2*(h[0]+c[0])>=S;
      bool one=hit(o,h,c,e);
      bool two=hit(o,c,h,e);
      bool x=call(o,h,c,0,0);n33++;
      if(x!=(e>0&&(yes||one||two)))abort();
      nopen+=x;
    }
    cout<<b<<" "<<n33<<" "<<n43<<" "<<nmatch<<" "<<nopen<<" "<<n5<<" "<<ntouch<<"\n"<<flush;
  }
}
