// clang++ -std=c++17 -O3 audit.cpp -o audit
// Input is a list of targets, partial sums are accumulated before normalization.
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <string>
#include <algorithm>
#include <vector>
using namespace std;
using Vec = array<double,3>;
struct Tap {
    array<Vec,16> total{}, pos{};
    array<int,16> count{};
    void take(int k, Vec a) {
        count[k]++;
        for (int j=0;j<3;j++) {
            total[k][j]+=a[j];
            pos[k][j]+=max(0.,a[j]);
        }
    }
    void print(double unit) const {
        cout<<"{\"count\":[";
        for(int k=0;k<11;k++) cout<<(k?",":"")<<count[k];
        cout<<"],\"unit\":"<<unit;
        for(int j=0;j<3;j++){
            double all=0,low=0,debit=0,tail=0;
            cout<<",\"r"<<(j+1)<<"\":{\"layers\":[";
            for(int k=1;k<11;k++){
                double y=unit*total[k][j];
                cout<<(k>1?",":"")<<y;
                all+=y;
                if(k>=2 && k<=j+2) low+=y;
                if(k>=j+6) debit+=pos[k][j]*unit;
                if(k>=j+4) tail+=y;
            }
            assert(abs(all-unit*count[1]-low-tail)<1e-7);
            cout<<"],\"low\":"<<low<<",\"charge\":"<<debit<<",\"tail\":"<<tail<<",\"total\":"<<all<<",\"residual\":"<<all-2*(j+1)<<"}";
        }
        cout<<"}";
    }
};
static vector<uint16_t> sp;
static bool prime(int p){return p>1&&!sp[p];}
static vector<int> factors(int n){
    vector<int> a;
    while(n>1){int q=sp[n]?sp[n]:n;a.push_back(q);n/=q;}
    return a;
}
static int layer(int n, Vec &out, double &err){
    if(prime(n)){out={1,1,1};return 1;}
    auto f=factors(n);
    for(size_t j=1;j<f.size();j++) if(f[j-1]==f[j]) return 0;
    int k=int(f.size());
    assert(k<=10);
    long double z[1024],a[3]={};
    int sign[1024]; sign[0]=1; z[0]=1;
    for(int j=0;j<k;j++){
        long double step=2*logl(f[j])/logl(n);
        for(int i=0;i<(1<<j);i++){z[(1<<j)+i]=z[i]-step;sign[(1<<j)+i]=-sign[i];}
    }
    for(int i=0;i<(1<<k);i++){
        long double u=sign[i];
        if(z[i]>0) for(auto &s:a){u*=z[i];s+=u;}
    }
    for(int j=0;j<3;j++){
        int r=j+1;
        if(k>r && ((k-r)%2==0)){
            err=max(err,double(abs(a[j])));a[j]=0;
        }
        if(k==r+3) assert(a[j]<1e-10);
        if(k>=2 && k<=r+1) assert(a[j]>-1e-10);
        out[j]=abs(a[j])<1e-13?0:double(a[j]);
    }
    return k;
}
// Post-review split at the reversal of the MF differential, on the same data.
struct Bands {
    double pieces[5][3]={};  // k=2, k=3 before deduction, deduction
    void take(int n,int k,double direct) {
        if(k!=2 && k!=3) return;
        auto f=factors(n);
        double L=log(n),x=log(f[0])/L;
        int bin=(x>1./8)+(x>(1-1/sqrt(2.))/2)+(x>.25)+(x>1./3);
        // b1 of the squarefree residual from its original short divisors
        double r1=(k==2)?1.:2*log(f[1])/log(n/f[0]);
        double base=4*x*(1-x)*r1;
        double s=(k==3)?max(0.,1-2*log(f[2])/L):0.;
        assert(abs(direct-(base-2*s*s))<1e-11);
        pieces[bin][k-2]+=base;
        pieces[bin][2]+=2*s*s;
    }
    void print(double unit) const {
        cout<<"[";
        for(int j=0;j<5;j++){
            auto a=pieces[j];
            cout<<(j?",":"")<<"["<<unit*a[0]<<","<<unit*a[1]<<","<<unit*a[2]<<"]";
        }
        cout<<"]";
    }
};
void test(int N,bool split){
    Bands w[2];
    const int lo=N/4+1,hi=N/3;
    assert(N>=20000 && N%2==0);
    double L=log(N),S=2*.66016181584686957,err=0;
    int prev=2;
    for(int q:factors(N)) {if(q!=prev) S*=double(q-1)/(q-2);prev=q;}
    double unit=12*L*L/N/S;
    Tap t[2];int a[210]={},b[210]={},hist[210]={};
    for(int p=lo;p<=hi;p++){
        int src=p-210;if(src<lo)src+=210*((hi-src)/210);
        assert(lo<=src && src<=hi && (src-p)%210==0);
        bool real=prime(p),rolled=prime(src);
        hist[p%210]+=int(real)-int(rolled);
        if(!real && !rolled && b[p%210]) continue;
        Vec v{};int k=layer(N-p,v,err);
        if(split && real)w[0].take(N-p,k,v[1]);
        if(split && rolled)w[1].take(N-p,k,v[1]);
        if(real){t[0].take(k,v);if(k==1&&!a[p%210])a[p%210]=p;}
        if(rolled)t[1].take(k,v);
        if(!real&&!k&&!b[p%210])b[p%210]=p;
    }
    assert(err<1e-10);
    int i=-1;
    for(int j=0;j<210;j++){assert(hist[j]==0);if(a[j]&&b[j]&&i<0)i=j;}
    assert(i>=0);
    cout<<"{\"N\":"<<N<<",\"swap\":["<<a[i]<<","<<b[i]<<"],\"real\":";
    if(split) w[0].print(unit);else t[0].print(unit);
    cout<<",\"roll\":";
    if(split) w[1].print(unit);else t[1].print(unit);
    cout<<"}";
}
int main(int argc,char **argv){
    vector<int> N;
    int lim=0;
    bool split=argc>1 && string(argv[1])=="--bands";
    for(int i=1+int(split);i<argc;i++) {N.push_back(stoi(argv[i]));lim=max(lim,N.back());}
    assert(0<lim&&lim<=1000000000);
    sp.assign(lim+1,0);
    for(int i=2;i<=lim/i;i++)if(!sp[i]) for(int j=i*i;j<=lim;j+=i)if(!sp[j])sp[j]=i;
    cout<<setprecision(11)<<"[";
    for(size_t i=0;i<N.size();i++){if(i) cout<<",";test(N[i],split);}
    cout<<"]\n";
}
