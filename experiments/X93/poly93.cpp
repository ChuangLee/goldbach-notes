// Continuous seven-layer certificate, BOUND (9).
// c++ -std=c++17 -O3 -I/opt/homebrew/include poly93.cpp -o /tmp/poly93
// All geometrical decisions, charges and volume calculations are exact or upper bounds.
// The adaptive rule can be changed without affecting correctness.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
#include <boost/multiprecision/cpp_int.hpp>
using namespace std;
using boost::multiprecision::cpp_int;
using I=int64_t;using W=__int128_t;
constexpr int N=5, D=20000; // length one and units
constexpr I half=D/2,delta=89*D/200, k103=103*D/32, k25=25*D/32;
using Faces=bitset<192>;
struct Vertex{
  array<I,N+1> h{};
  Faces on;
};
using Poly=vector<Vertex>;
I narrow(W v){assert(v>=-INT64_MAX && v<=INT64_MAX);return I(v);}
W gcdW(W a,W b){if(a<0)a=-a;if(b<0)b=-b;while(b){W t=a%b;a=b;b=t;}return a;}
struct Lin{
  array<I,N+1> w{};
  Lin(I c=0){w[N]=c;}
  static Lin axis(int i){Lin r;r.w[i]=1;return r;}
  Lin operator+(Lin t)const{for(int i=0;i<=N;i++)t.w[i]+=w[i];return t;}
  Lin operator*(I j)const{Lin t=*this;for(auto&u:t.w)u*=j;return t;}
  Lin operator-(Lin t)const{return *this+t*(-1);}
  I at(const Vertex& v)const{
    W a=0;for(int j=0;j<=N;j++){assert(abs(w[j])<1000000000);a+=W(v.h[j])*w[j];}
    return narrow(a);
  }
};
struct Cut{Lin a;};
struct Fiber{ // Affine function of z. The two inequalities in a hole are strict.
  Lin c; int z;
  Fiber operator+(Fiber v)const{return {c+v.c,z+v.z};}
  Fiber operator-(Fiber v)const{return {c-v.c,z-v.z};}
  Fiber operator*(int v)const{return {c*v,z*v};}
};
struct Frac{Lin n;I d=1;};
struct Triple{Lin a,b,c;};
struct Mask{Lin p;I g;};
using ID=vector<int>;
constexpr I U=I(1)<<40, V=I(1)<<19;
constexpr int OUT=68;
struct Sample{
  I x[7],e,f;
  void calc(int n){
    f=V;
    for(int j=0;j<n;j++){
      assert(x[j]>0&&x[j]<U);
      f=narrow((W(f)*U-1)/x[j]+1);
    }
  }
};
struct Calc{
  int dim,part; // part 0: 33. 1,2: kappa, middle or top slot.
  int tolerance;
  long long nodes=0,leaves=0,simplices=0,evals=0;
  int max_depth=0;
  const Poly* v=nullptr;
  cpp_int fee=0,volume=0;
  bool keep=false;
  long long pieces=0;
  array<Lin,7> denom;
  Lin weight;
  bool ge(Lin a) const{
    bool pos=false,neg=false;
    for(auto&p:*v){auto u=a.at(p);if(u<0)neg=true;if(u>0)pos=true;if(pos&&neg)throw Cut{a};}
    return !neg;
  }
  bool gt(Lin a)const{return !ge(a*(-1));}
  bool lt(Frac a,Frac b)const{return gt(b.n*a.d-a.n*b.d);}
  Lin small(Lin a,Lin b)const{return ge(b-a)?a:b;}
  Lin big(Lin a,Lin b)const{return ge(b-a)?b:a;}
  Frac lowU(Triple C)const{
    Lin m=C.c*4-2*D,l=C.a+m,r=C.b+m;
    return ge(r-l*2)?Frac{l}:Frac{r,2};
  }
  Lin upZ(Triple C)const{return C.b+big(0,C.a*4-k25);}
  Mask mask(Triple C)const{
    Mask m{0,0};
    for(auto v:{C.a,C.b,C.c}){
      if(gt(v-delta))m.g++;
      else if(ge(v*5-2*D))m.p=m.p+D;
      else if(gt(v*5-D))m.p=m.p+v*5-D;
    }
    return m;
  }
  // Test if [lo,hi] has a point outside the union of open intervals cut out on a z-line.
  bool ztest(Triple C,Lin d,Lin r,Lin y,bool fixed)const{
    Frac lo{Lin(half)-C.a-d}, hi{r,2};
    if(lt(hi,lo))return false;
    if(!fixed&&ge(y-r))return false;
    if(!fixed&&lt(Frac{r-y},hi))hi={r-y};
    if(lt(hi,lo))return false;
    Lin Z=upZ(C);
    if(gt(y-Z))return false;
    if(fixed&&lt(lo,Frac{r-y}))lo={r-y};
    if(!fixed&&lt(lo,Frac{r-Z}))lo={r-Z};
    if(lt(hi,lo))return false;
    Frac u=lowU(C);
    if(lt(Frac{d},u))return false;
    if(lt(lo,u))lo=u;
    if(lt(hi,lo))return false;
    Fiber t=fixed?Fiber{y,0}:Fiber{r,-1};
    Fiber other=fixed?Fiber{r,-1}:Fiber{y,0};
    array<pair<Frac,Frac>,9> holes;int n=0;
    auto block=[&](Fiber a,Fiber b){
      Frac l{-2*D},h{2*D};
      for(auto m:{a,b}){
        if(!m.z){if(!gt(m.c))return false;}
        else if(m.z>0){
          Frac z={m.c*(-1),m.z};if(lt(l,z))l=z;
        }else{
          Frac z={m.c,-m.z};if(lt(z,h))h=z;
        }
      }
      if(!lt(l,h)||!lt(l,hi)||!lt(lo,h))return false;
      if(lt(l,lo)&&lt(hi,h))return true;
      holes[n++]={l,h};return false;
    };
    for(Fiber p:{Fiber{d,0},Fiber{0,1},other}){
      if(block(p+t*4-Fiber{2*D,0},t*3-Fiber{D,0}-p))return false;
      for(auto q:{p,Fiber{D,0}-t-p})
        if(block(q*3+t*4-Fiber{Lin(k103)-C.c,0},Fiber{C.c,0}-q))return false;
    }
    for(int j=0;j<n;j++){
      Frac end=lo;
      for(int i=0;i<n;i++)
        if(lt(holes[i].first,lo)&&lt(end,holes[i].second))end=holes[i].second;
      if(!lt(lo,end))return true;
      if(lt(hi,end))return false;
      lo=end;
    }
    return true;
  }
  bool exposed(Triple H,Triple C)const{
    if(ge(H.a+C.a-half))return true;
    auto split=[&](Triple H,Triple C){
      for(int j=0;j<2;j++){
        Lin r=j?H.b:H.c,y=j?H.c:H.b;
        if(ge(r+C.a-half)&&(ztest(C,H.a,r,y,true)||ztest(C,H.a,r,y,false)))return true;
      }
      return false;
    };
    return split(H,C)||split(C,H);
  }
  bool accept(){
    Lin a=Lin::axis(0),c=Lin::axis(1),d=Lin::axis(2),f=Lin::axis(3),z=Lin::axis(4);
    Lin b=Lin(D)-a-c,e=Lin(D)-d-f;
    Triple C{a,b,c},H{d,e,f};
    auto g=mask(C),h=mask(H);
    // e0 * 4D
    auto w=Lin(16*D-3*D*g.g*h.g)-(g.p*h.g+h.p*g.g)*8;
    if(!part){
      denom={a,b,c,d,e,f,Lin(1)};
      weight=w;
      return gt(w)&&exposed(H,C);
    }
    if(ge(w))return false;
    Lin r=part==1?e:f,y=part==1?f:e;
    if(!ge(r-z*2)||!ge(z+d+a-half)||!ge(r+a-half))return false;
    auto lo=lowU(C);
    if(lt(Frac{d},lo)||lt(Frac{z},lo))return false;
    Lin t=big(y,r-z),p3=small(y,r-z);
    if(gt(t-upZ(C)))return false;
    for(auto p:{d,z,p3}){
      if(gt(p+t*4-2*D)&&gt(t*3-p-D))return false;
      for(auto q:{p,Lin(D)-t-p})
        if(gt(q*3+t*4+c-k103)&&gt(c-q))return false;
    }
    weight=w*(-2);
    denom={a,b,c,d,y,z,r-z};
    return true;
  }
  // Returns an upper bound for the simplex mean, units 1/V.
  // Sample x are rounded DOWN, e rounded UP. Recursion uses bisection.
  I avg(array<Sample,6>& A,int depth=0){
    evals++;
    int n=dim+1;
    W se=0,sf=0,sef=0;
    for(int i=0;i<n;i++){auto&p=A[i];se+=p.e;sf+=p.f;sef+=W(p.e)*p.f;}
    I top=narrow((se*sf+sef-1)/(W(n)*(n+1)*U)+1);
    if(!tolerance||depth==34)return top;
    // Floating point only chooses where to refine; every leaf pays the same integer bound.
    double approx=double(se)/U/n*V;
    for(int j=0;j<=n;j++){
      double a=0;
      for(int i=0;i<n;i++)a+=A[i].x[j]*(1.+A[i].e/double(se));
      approx*=double(U)*(n+1)/a;
    }
    if(top<=approx*(1.+tolerance*.0001)+.001*V || top<.001*V)return top;
    int k=-1,l=-1;double err=0;
    for(int i=0;i<n;i++)for(int h=0;h<i;h++){
      double d=0;
      for(int j=0;j<=n;j++){
        const double x=A[i].x[j],y=A[h].x[j];d+=(x-y)*(x-y)/(x*y);
      }
      if(d>err){k=i;l=h;err=d;}
    }
    if(k<0||err<1e-15)return top;
    Sample mid{};
    for(int j=0;j<=n;j++)mid.x[j]=(A[k].x[j]+A[l].x[j])/2;
    mid.e=(A[k].e+A[l].e+1)/2;mid.calc(n+1);
    auto save=A[k];A[k]=mid;I u=avg(A,depth+1);A[k]=save;
    save=A[l];A[l]=mid;I w=avg(A,depth+1);A[l]=save;
    return narrow((W(u)+w+1)/2);
  }
  void integrate(array<int,6> ix){
    cpp_int m[6][6],bot=1;
    for(int i=0;i<=dim;i++){
      auto&h=(*v)[ix[i]].h;
      for(int j=0;j<dim;j++)m[i][j]=h[j];
      m[i][dim]=h[N];bot*=h[N];
      if(i)bot*=D*i;
    }
    cpp_int den=1;
    for(int k=0;k<dim;k++){
      int p=k;while(p<=dim&&!m[p][k])p++;
      if(p>dim)return;
      if(p>k)for(int j=k;j<=dim;j++)swap(m[k][j],m[p][j]);
      for(int i=k+1;i<=dim;i++)for(int j=k+1;j<=dim;j++)m[i][j]=(m[i][j]*m[k][k]-m[i][k]*m[k][j])/den;
      den=m[k][k];
    }
    cpp_int num=abs(m[dim][dim]);
    if(!num)return;
    pieces++;
    volume+=(num<<100)/bot;
    if(!keep)return;
    simplices++;
    array<Sample,6>A{};
    for(int i=0;i<=dim;i++){
      auto&p=(*v)[ix[i]];I scale=narrow(W(p.h[N])*D);
      for(int j=0;j<dim+2;j++){
        auto l=denom[j].at(p);assert(l>0);
        A[i].x[j]=narrow(W(l)*U/scale);
      }
      assert(scale<=INT64_MAX/4);
      I a=weight.at(p);assert(a>=0);
      A[i].e=narrow((W(a)*U+4*scale-1)/(4*scale));
      A[i].calc(dim+2);
    }
    I mean=avg(A);bot*=V;
    fee+=((num*mean<<OUT)+bot-1)/bot;
  }
  // Pulling triangulation. Lower-dimensional contacts have zero determinant.
  void triangulate(const ID& face,int d,array<int,6>& ix){
    if((int)face.size()<=d)return;
    if((int)face.size()==d+1){
      copy(face.begin(),face.end(),ix.begin());integrate(ix);return;
    }
    int s=face[0];Faces all;
    for(int i:face){all|=(*v)[i].on;if((*v)[i].on.count()>(*v)[s].on.count())s=i;}
#ifdef X93_ALTERNATE_ANCHOR
    s=face.back();
#endif
    ix[d]=s;
    Faces bits=all&~(*v)[s].on;
    vector<ID> done;
    for(int j=0;bits.any();j++){
      if(!bits.test(j))continue;
      bits.reset(j);ID sub;
      for(int i:face)if((*v)[i].on.test(j))sub.push_back(i);
      if((int)sub.size()>=d&&find(done.begin(),done.end(),sub)==done.end()){
        done.push_back(sub);triangulate(sub,d-1,ix);
      }
    }
  }
  void tree(const Poly&P,int h){
    assert(h<190);max_depth=max(max_depth,h);v=&P;nodes++;
    try{
      keep=accept();if(keep)leaves++;
      ID id(P.size());iota(id.begin(),id.end(),0);array<int,6> ix{};
      triangulate(id,dim,ix);
    }catch(Cut pl){
      Poly L,H;vector<I> x;
      for(auto&p:P){
        auto a=pl.a.at(p);x.push_back(a);auto q=p;if(!a)q.on.set(h);
        if(a<=0)L.push_back(q);
        if(a>=0)H.push_back(q);
      }
      for(int i=0;i<(int)x.size();i++)if(x[i]<0)for(int j=0;j<(int)x.size();j++)if(x[j]>0){
        Faces common=P[i].on & P[j].on;
        if((int)common.count()<dim-1)continue;
        bool edge=true;
        for(int k=0;k<(int)x.size();k++)if(k!=i&&k!=j&&(P[k].on&common)==common){edge=false;break;}
        if(!edge)continue;
        Vertex p;p.on=common;p.on.set(h);
        array<W,N+1> y{};W t=0;
        for(int k=0;k<=N;k++){
          y[k]=W(P[i].h[k])*x[j]-W(P[j].h[k])*x[i];t=gcdW(t,y[k]);}
        for(int k=0;k<=N;k++)p.h[k]=narrow(y[k]/t);
        assert(p.h[N]>0);
        L.push_back(p);H.push_back(p);
      }
      assert((int)L.size()>dim&&(int)H.size()>dim);
      tree(L,h+1);tree(H,h+1);
    }
  }
  void run(int part_,int tol){
    part=part_;dim=part?5:4;tolerance=tol;
    Poly P;
    // (a,c) polygon in units of 1/D. Face bits 0..3 and 4..7.
    I tri[4][3]={{2,D-1,2},{1,half,1},{D/4,half,1},{D,D,3}};
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int l=0;l<=(part!=0);l++){
      Vertex p;I g=tri[i][2]*tri[j][2];
      p.h={tri[i][0]*tri[j][2],tri[i][1]*tri[j][2],tri[j][0]*tri[i][2],tri[j][1]*tri[i][2],l*D/4*g,g};
      for(int k:{i,(i+1)%4,4+j,4+(j+1)%4})p.on.set(k);
      if(part)p.on.set(8+l);
      P.push_back(p);
    }
    tree(P,10);
    // Single triangle has area 1/48. The small omitted triangle has area 1/(4D^2).
    // Each summand of volume was rounded down by < 2^-100.
    cpp_int a=D*D-12,z=cpp_int(48)*D*D; a*=a;z*=z;if(part)z*=4;
    assert(volume*z<=(a<<100)&&(a<<100)<(volume+pieces)*z);
    cout<<"{\"part\":"<<part<<",\"tol\":"<<tol<<",\"nodes\":"<<nodes<<",\"depth\":"<<max_depth
        <<",\"cells\":"<<leaves<<",\"simplices\":"<<simplices<<",\"all_simplices\":"<<pieces<<",\"samples\":"<<evals
        <<",\"numerator_2p68\":\""<<fee<<"\",\"upper_e12\":"<<((fee*1000000000000LL+((cpp_int(1)<<OUT)-1))>>OUT)<<"}\n"<<flush;
  }
};
int main(int n,char**argv){
  int tol=n>1?atoi(argv[1]):24;
  for(int p=0;p<=2;p++)if(n<3||p==atoi(argv[2])){Calc c;c.run(p,tol);}
  return 0;
}
