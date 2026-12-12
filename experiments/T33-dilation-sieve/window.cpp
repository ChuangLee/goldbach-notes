// Finite-window coefficients of the divisor generating function; exact NTT, no L18 data input.
// Memory estimate: one 2^24 x uint32_t transform (64 MiB), density < 61 MiB,
// 2 bytes per odd input (<16 MiB). Domain is sieved in odd coordinates. No full-size float FFT.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>
using U32=uint32_t;
using U64=uint64_t;
constexpr U32 mod=2013265921, root=31;
constexpr int primes[]={3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97};
constexpr int ks[]={2,3,5,7,11,13,4,8,9,6,10,15};
constexpr int H=30030, max_n=13*1200000+2*H;
U32 power(U32 a,U32 e) {
    U64 x=a, y=1;
    for(;e;e>>=1) { if(e&1) y=y*x%mod; x=x*x%mod; }
    return y;
}
void transform(std::vector<U32>& a,bool inverse) {
    int n=a.size();
    for(int i=1,j=0;i<n;++i) {
        int bit=n>>1;
        for(;j&bit;bit>>=1) j^=bit;
        j^=bit;
        if(i<j) std::swap(a[i],a[j]);
    }
    U32 omega=power(root,(mod-1)/n);
    if(power(omega,n)!=1 || power(omega,n/2)!=mod-1) throw std::logic_error("root order");
    if(inverse) omega=power(omega,mod-2);
    for(int len=2;len<=n;len*=2) {
        U32 s=power(omega,n/len);
        for(int beg=0;beg<n;beg+=len) {
            U64 w=1;
            for(int j=beg;j<beg+len/2;++j) {
                U32 u=a[j], v=w*a[j+len/2]%mod;
                a[j]=u+v>=mod ? u+v-mod : u+v;
                a[j+len/2]=u>=v ? u-v : u+mod-v;
                w=w*s%mod;
            }
        }
    }
    if(inverse) { U64 inv=power(n,mod-2); for(auto& x:a) x=x*inv%mod; }
}
struct Pairs {
    std::vector<int16_t> odd;
    std::vector<U32> count;
    std::vector<double> density;
    void divisors(int start,int d,int sign) {
        for(int j=(d-1)/2;j<int(odd.size());j+=d) odd[j]+=sign;
        for(int i=start;i<24 && primes[i]<=max_n/d;++i) divisors(i+1,d*primes[i],-sign);
    }
    Pairs():odd(max_n/2),density(max_n/2+1) {
        divisors(0,1,1);
        int len=1; while(len<2*int(odd.size())-1) len*=2;
        count.resize(len);
        for(size_t j=0;j<odd.size();++j) {
            if(odd[j]!=0 && odd[j]!=1) throw std::logic_error("divisor coefficient");
            count[j]=odd[j];
        }
        transform(count,false);
        for(auto& x:count) x=U64(x)*x%mod;
        transform(count,true);
        double base=.5; for(int p:primes) base*=1-2./p;
        std::fill(density.begin(),density.end(),base);
        for(int p:primes) for(size_t n=0;n<density.size();n+=p) density[n]*=(p-1.)/(p-2);
    }
    double D(int N) const { return count[N/2-1]-N*density[N/2]; }
    double z(int N,bool drop_one) const {
        double m=N*density[N/2];
        return (count[N/2-1]-m-(drop_one?2*odd[N/2-1]-(N==2):0))/std::sqrt(m);
    }
    double hp(int N,int h,bool drop_one=true) const {
        return z(N,drop_one)-(z(N-h,drop_one)+z(N+h,drop_one))*.5;
    }
};
struct Moments {
    int n=0; long double sx=0,sy=0,xx=0,yy=0,xy=0;
    void add(double x,double y) { ++n;sx+=x;sy+=y;xx+=x*x;yy+=y*y;xy+=x*y; }
    double corr() const { return (xy-sx*sy/n)/std::sqrt((xx-sx*sx/n)*(yy-sy*sy/n)); }
};
// Nondegenerate full-period test of the actual lag H for a nonzero shift at every odd prime.
void shifted_filter() {
    constexpr int P=510510, Q=P/2, c=2;
    int len=1; while(len<2*Q-1) len*=2;
    std::vector<U32> poly(len);
    for(int j=0;j<Q;++j) poly[j]=std::gcd(2*j+1-c,P)==1;
    transform(poly,false);
    for(auto& x:poly) x=U64(x)*x%mod;
    transform(poly,true);
    std::vector<int64_t> D(Q), hp(Q);
    std::vector<double> X(Q);
    for(int i=0;i<Q;++i) {
        int N=2*(i+1), local=1;
        for(int p:{3,5,7,11,13,17}) local*=p-2+((N-2*c)%p==0);
        D[i]=int64_t(P)*poly[i]-int64_t(N)*local;
        X[i]=D[i]/std::sqrt(double(P)*local);
    }
    auto shift=[&](int i,int dir) { return (i+Q+dir*(H/2))%Q; };
    auto filtered=[&](int i) { return X[i]-.5*(X[shift(i,-1)]+X[shift(i,1)]); };
    for(int i=0;i<Q;++i) hp[i]=2*D[i]-D[shift(i,-1)]-D[shift(i,1)];
    __int128 cov=0,var=0;
    Moments standardized;
    for(int i=0;i<Q;++i) {
        int j=(2*i+1)%Q;
        cov+=__int128(hp[i])*hp[j]; var+=__int128(hp[i])*hp[i];
        standardized.add(filtered(i),filtered(j));
    }
    // Both moments have the common factor 1/(Q*(2P)^2); doubling permutes Q.
    std::cout<<"w=17 c=2 k=2 H="<<H<<" corr(HD) "<<double(cov)/double(var)
             <<" corr(HX) "<<standardized.corr()<<" exact cross sum nonzero "<<(cov!=0)<<'\n';
}
int main() {
    Pairs pairs; std::cout<<std::fixed<<std::setprecision(6);
    for(auto bounds: {std::pair{400000,800000},std::pair{800000,1200000}}) {
        auto [lo,hi]=bounds; double max_abs=0; long double sum2=0;
        for(int N=lo;N<=hi;N+=2) { double d=pairs.D(N); max_abs=std::max(max_abs,std::abs(d)); sum2+=d*d; }
        std::cout<<lo<<' '<<hi<<" max|D| "<<max_abs<<" rms(D) "<<std::sqrt(sum2/((hi-lo)/2+1))<<'\n';
        std::cout<<"k raw_D raw_z hp hp_x1.5 hp2H_x1.5 keep_one_x1.5\n";
        for(int k:ks) {
            if(k*hi+2*H>max_n) continue;
            std::array<Moments,5> obs{};
            std::array<Moments,2> strata{};
            bool stratify=k!=2 && std::binary_search(std::begin(primes),std::end(primes),k);
            for(int N=lo;N<=hi;N+=2) {
                int m=k*N;
                obs[0].add(pairs.D(N),pairs.D(m));
                obs[1].add(pairs.z(N,true),pairs.z(m,true));
                double x=pairs.hp(N,H),y=pairs.hp(m,H);
                obs[2].add(x,y);
                if(stratify) strata[N%k==0].add(x,y);
                obs[3].add(pairs.hp(N,2*H),pairs.hp(m,2*H));
                obs[4].add(pairs.hp(N,H,false),pairs.hp(m,H,false));
            }
            std::cout<<k<<' '<<obs[0].corr()<<' '<<obs[1].corr()<<' '<<obs[2].corr()<<' '<<1.5*obs[2].corr()<<' '<<1.5*obs[3].corr()<<' '<<1.5*obs[4].corr()<<'\n';
            if(stratify) std::cout<<"strata "<<k<<" div "<<1.5*strata[1].corr()<<" nondiv "<<1.5*strata[0].corr()<<'\n';
        }
    }
    shifted_filter();
}
