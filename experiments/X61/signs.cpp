#include <algorithm>
#include <cmath>
#include <vector>
#include <random>
#include <cstdio>
#include <cstdlib>
using namespace std;
struct pt{double x;int sign;};
void step(vector<pt>&v,vector<pt>&w,double t){
 size_t i=0,j=0;w.clear();while(i<v.size()||j<v.size()){
 if(j==v.size()||(i<v.size()&&v[i].x-t<=v[j].x+t)){w.push_back({v[i].x-t,-v[i].sign});i++;}
 else{w.push_back({v[j].x+t,v[j].sign});j++;}}
 swap(v,w);
}
void fit(int k,int ns,mt19937_64&rng){
 const double beta=1.50;
 uniform_real_distribution<double>un;gamma_distribution<double> gd(k-1,1/beta);
 double p=0,n=0,p2=0,n2=0,mx=0;
 vector<pt>v,w,a;int hit=0;
 for(int r=0;r<ns;r++){
  double d=gd(rng),h=exp(-d);double xs[70],s=1+h;for(int i=0;i<k-2;i++){xs[i]=exp(-d*un(rng));s+=xs[i];}
  if(s<2)continue;
  v.clear();a.clear();v.push_back({1,1});a.push_back({0,1});for(int i=0;i<k-2;i++)step((i%2?v:a),w,xs[i]);
  size_t lo=0,hi=0;long long cnt=0;double sum=0,F=0;
  for(pt x:v){
    while(hi<a.size()&&a[hi].x<=x.x+h){sum+=a[hi].x*a[hi].sign;cnt+=a[hi].sign;hi++;}
    while(lo<a.size()&&a[lo].x<x.x-h){sum-=a[lo].x*a[lo].sign;cnt-=a[lo].sign;lo++;}
    F+=x.sign*(cnt*(x.x+h)-sum);
  }
  // the inner difference has a constant part on a < x-h; add it separately.
  long long val=0;lo=0;for(pt x:v){while(lo<a.size()&&a[lo].x<x.x-h){val+=a[lo].sign;lo++;}
    F+=x.sign*2*h*val;}
  // multiplication by two restores the largest sign, dividing by two for the |.| formula is already handled by x_+.
  F*=2*(k/2%2==0?-1:1)*exp(d*(beta-1)-(k-1)*log(beta))/h/s;
  if(abs(F)>1e-8)hit++;
  if(F>0){p+=F;p2+=F*F;}else{n-=F;n2+=F*F;}mx=max(mx,abs(F));
 }
 p/=ns;n/=ns;
 printf("%d %d %.9g %.9g %.9g %.9g %.9g %.9g %d\n",k,ns,p,n,sqrt(max(0.,p2/ns-p*p)/ns),sqrt(max(0.,n2/ns-n*n)/ns),p-n,mx,hit);fflush(stdout);
}
int main(int argc,char**argv){mt19937_64 rng(582412);for(int k=4;k<=atoi(argv[1]);k+=2)fit(k,max(4000,(int)(atoi(argv[2])*exp2(-max(0,k-10)/2.))),rng);}
