// B, bus 527. See BIG.md and big.py. All indices k refer to N/2.
#include "blocked.hpp"
#include <array>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sys/resource.h>
using std::cout;
using std::array;

constexpr int halo=8192, block=1<<17;
constexpr double singular=1.3203236316937391;
constexpr int gaps[]={1,2,3,4,5,6,7,15,105};
static void require(bool ok,const char* msg) {
    if (!ok) { std::cerr<<msg<<"\n"; std::exit(1); }
}
static vector<int> odd_primes(int h) {
    vector<int> p;
    vector<bool> seen(h+1);
    for (int i=3;i<=h;i+=2) if (!seen[i]) {
        p.push_back(i);
        for (int j=i*i;j<=h;j+=2*i) seen[j]=true;
    }
    return p;
}

struct Counts {
    const int K,lo,hi;
    const vector<int> primes;
    vector<unsigned char> flags;
    vector<int> G;
    vector<double> integral;
    double max_err=0;
    explicit Counts(int b,int first): K(1<<b),lo((1<<(first-1))-halo),hi(K+halo),
        primes(odd_primes(int(std::sqrt(2*hi))+1)),flags(hi),G(hi-lo) {
        // With the halo the cyclic square wraps only into indices <2*halo.
        require(lo-1>=2*halo,"alias risk");
    }

    void sieve(double z) {
        parallel_for((hi+block-1)/block,[&](int,auto next) {
            for (int t;(t=next())*block<hi;) {
                int l=t*block,h=std::min(l+block,hi);
                std::fill(flags.begin()+l,flags.begin()+h,1);
                for (int p:primes) {
                    if (z && p>z) break;
                    int first=z ? (p-1)/2 : (p*p-1)/2;
                    if (first>=h) break;
                    if (first<l) first+=((l-first+p-1)/p)*p;
                    for (int i=first;i<h;i+=p) flags[i]=0;
                }
            }
        });
        flags[0]=0;
    }

    void count(Cyclic &fft) {
        vector<double> err(workers());
        fft.square([&](int,size_t i,double *a,int len) {
            for (int j=0;j<len;++j) a[j]=(i+j<flags.size()) ? flags[i+j] : 0.;
        },[&](int w,size_t i,double *a,int len) {
            // (2i+1)+(2j+1)=2k iff i+j=k-1.
            if (i+len<size_t(lo) || i+1>=size_t(hi)) return;
            for (int j=0;j<len;++j) {
                int k=int(i)+j+1;
                if (k<lo || k>=hi) continue;
                int v=int(std::nearbyint(a[j]));
                require(v>=0 && v<=k && (v&1)==((k&1) && flags[k/2]),"count/diagonal mismatch");
                err[w]=std::max(err[w],std::abs(v-a[j]));
                G[k-lo]=v;
            }
        });
        max_err=*std::max_element(err.begin(),err.end());
        require(max_err<0.01,"rounding check failed");
        // Direct counts before the lower edge, at an interior point and after the upper edge.
        for (int k:{lo, (lo+hi)/2+37, hi-1}) {
            int v=0;
            for (int i=0;i<k;++i) v+=flags[i]&flags[k-1-i];
            require(v==G[k-lo],"direct count mismatch");
        }
    }

    void smooth(Cyclic &fft) {
        integral.assign(hi-lo,0.);
        // ell[2i] and ell[2i+1] contribute separately, including the term a=2.
        for (int odd:{0,1}) {
            fft.square([&](int,size_t i,double *a,int len) {
                if (i>=size_t(hi)) { std::fill_n(a,len,0.); return; }
                for (int j=0;j<len;++j) a[j]=double(2*(i+j)+odd);
                if (!i) a[0]=2;
                vvlog(a,a,&len);
                for (int j=0;j<len;++j) a[j]=1./a[j];
                if (!i) a[0]=0;
            },[&](int,size_t i,double *a,int len) {
                if (i+len<size_t(lo) || i>=size_t(hi)) return;
                for (int j=0;j<len;++j) {
                    int k=int(i)+j+odd;
                    if (lo<=k && k<hi) integral[k-lo]+=a[j];
                }
            });
        }
        double x=0;
        for (int i=2;i<=2*lo-2;++i) x+=1/(std::log(i)*std::log(2*lo-i));
        require(std::abs(x-integral[0])<1e-9*x,"direct HL mismatch");
    }

    // Full product for disp.py, capped product for rough.py. In the full
    // case divide out all prime powers up to sqrt(h), then use the residual.
    vector<double> factors(int l,int h,double cap) const {
        vector<double> F(h-l,1.);
        vector<int> rem;
        if (!cap) {
            rem.resize(h-l);
            for (int k=l;k<h;++k) rem[k-l]=k>>__builtin_ctz(k);
        }
        for (int p:primes) {
            if (cap ? p>cap : p*p>h) break;
            double mult=(p-1.)/(p-2.);
            for (int i=(p-l%p)%p;i<h-l;i+=p) {
                F[i]*=mult;
                if (!cap) do { rem[i]/=p; } while (rem[i]%p==0);
            }
        }
        if (!cap) for (int i=0;i<h-l;++i)
            if (rem[i]>1) F[i]*=(rem[i]-1.)/(rem[i]-2.);
        return F;
    }
};

struct Moment {
    long long n=0;
    double a=0,b=0,c=0,d=0;
    void add(double x) { ++n; a+=x; b+=x*x; c+=x*x*x; d+=x*x*x*x; }
    void merge(const Moment &t) { n+=t.n; a+=t.a; b+=t.b; c+=t.c; d+=t.d; }
    double mean() const { return a/n; }
    double var() const { return b/n-mean()*mean(); }
    void print() const {
        double u=mean(),v=var();
        cout<<"{\"n\":"<<n<<",\"mean\":"<<u<<",\"var\":"<<v
            <<",\"skew\":"<<(c/n-3*u*b/n+2*u*u*u)/(v*std::sqrt(v))
            <<",\"kurt\":"<<(d/n-4*u*c/n+6*u*u*b/n-3*u*u*u*u)/(v*v)<<"}";
    }
};
struct Part {
    array<Moment,5> g;
    double total=0,raw=0,expected=0;
    array<double,9> cross{};
    void merge(const Part& p) {
        for(int i=0;i<5;++i) g[i].merge(p.g[i]);
        for(int i=0;i<9;++i) cross[i]+=p.cross[i];
        total+=p.total; raw+=p.raw; expected+=p.expected;
    }
};

void report(const Counts& x,int b,double s,double cap,int radius) {
    const int hi=1<<b,lo=hi/2;
    const bool hl=!radius;
    const int parts=(hi-lo+block-1)/block;
    vector<Part> sums(parts);
    vector<double> d(hi-lo);
    parallel_for(parts,[&](int,auto next) {
        for (int t;(t=next())<parts;) {
            int l=lo+t*block,h=std::min(l+block,hi);
            auto F=x.factors(l-radius,h+radius,cap);
            auto& out=sums[t];
            vector<double> y;
            double sm=0;
            if (!hl) {
                y.resize(F.size());
                for (int i=0;i<int(F.size());++i) y[i]=x.G[l-radius+i-x.lo]/F[i];
                sm=std::accumulate(y.begin(),y.begin()+2*radius+1,0.);
            }
            for (int k=l;k<h;++k) {
                int j=k-l;
                if (!hl && j) sm+=y[j+2*radius]-y[j-1];
                double f=F[j+radius],r=x.G[k-x.lo];
                double pred=hl ? singular*f*x.integral[k-x.lo] : f*(sm/(2*radius+1));
                require(pred>50,"mean below threshold");
                double v=d[k-lo]=(r-pred)/std::sqrt(2*pred);
                out.g[0].add(v);
                out.g[(k%3) ? 2 : 1].add(v);
                if (!(k%15)) out.g[3].add(v);
                if (k%3 && k%5 && k%7) out.g[4].add(v);
                out.total+=r;
                if (hl) { out.raw+=(r-pred)*(r-pred); out.expected+=pred; }
            }
        }
    });
    Part r;
    for (auto &p:sums) r.merge(p);
    double center=hl ? r.g[0].mean() : 0;
    parallel_for(parts,[&](int,auto next) {
        for (int t;(t=next())<parts;) {
            for (int z=0;z<9;++z) {
                int h=gaps[z];
                double a=0;
                for (int i=t*block;i<std::min((t+1)*block,hi-lo-h);++i)
                    a+=(d[i]-center)*(d[i+h]-center);
                sums[t].cross[z]=a;
            }
        }
    });
    for (auto &p:sums) for(int i=0;i<9;++i) r.cross[i]+=p.cross[i];
    cout<<"{\"b\":"<<b<<",\"s\":"<<s<<",\"cap\":"<<cap<<",\"radius\":"<<radius
        <<",\"max_roundoff\":"<<x.max_err<<",\"mean_count\":"<<r.total/(hi-lo);
    if (hl) cout<<",\"ratio_of_sums\":"<<r.raw/(2*r.expected);
    const char* names[]={"all","div3","not3","div15","pow_free"};
    for (int i=0;i<5;++i) { cout<<",\""<<names[i]<<"\":"; r.g[i].print(); }
    cout<<",\"acf\":[";
    for (int i=0;i<9;++i) cout<<(i ? "," : "")<<r.cross[i]/(hi-lo-gaps[i])/r.g[0].var();
    cout<<"]}"<<std::endl;
}

#include "half.hpp"
#include "shift.hpp"

int main(int argc,char**argv) {
    bool control=argc==5 && std::string(argv[4])=="--shift";
    require(argc==4 || control,"usage: big first_b last_b s [--shift] (s=0 for primes)");
    int first=std::atoi(argv[1]),last=std::atoi(argv[2]);
    double s=std::atof(argv[3]);
    require(17<=first && first<=last && last<=29 && (s==0 || (s>=2 && first==last)),"invalid bounds");
    auto start=std::chrono::steady_clock::now();
    cout<<std::setprecision(14);
    Counts x(last,first);
    double cap=s ? std::pow(1.5*x.K,1/s) : 0.;
    x.sieve(cap);
    if (control) {
        require(s>0,"--shift needs a rough set");
        shift(x,last,s,cap);
        return 0;
    }
    {
        Cyclic fft(last);
        x.count(fft);
        if (!s) x.smooth(fft);
    }
    for (int b=first;b<=last;++b) {
        if (!s) { report(x,b,0,0,0); half_side::report(x,b); }
        if (s || b%2) {
            report(x,b,s,cap,1024);
            if (!s) report(x,b,0,std::sqrt(1.5*(1<<b)),1024);
            else for (int rad:{128,8192}) report(x,b,s,cap,rad);
        }
    }
    struct rusage ru{};
    getrusage(RUSAGE_SELF,&ru);
    std::cerr<<"b="<<first<<".."<<last<<" s="<<s<<" peak_MiB="<<ru.ru_maxrss/1048576.
             <<" seconds="<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
}
