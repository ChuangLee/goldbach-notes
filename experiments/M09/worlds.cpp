// Job 42. Accumulate once per nonempty selector pattern and divisor, then
// expand to eight worlds. Input and raw layout are shared with worlds.py.
#include "sieve.hpp"
#include <array>
#include <cassert>

constexpr int W=8, G=17, K=20;
using Mask=uint8_t;
using Row=array<double,W>;
using Raw=array<Row,K>;
using Query=array<int32_t,5>;  // N, cuts for tw, tw55, typeI, t2. tw=0 for sig rows.

struct Data : Sieve {
    vector<Mask> group;
    vector<int8_t> lambda;
    vector<double> logs;
    vector<int> rho, phi, mu;
    array<Mask,G> pattern{};
    explicit Data(int hi, int dmax) : Sieve(hi), group(hi+1),lambda(hi+1),
        logs(hi+1),rho(hi+1),phi(dmax+1),mu(dmax+1) {
        vector<Mask> xi(hi+1);
        if (fread(xi.data(),1,xi.size(),stdin)!=xi.size()) exit(2);
        pattern[0]=1;
        for (int g=1; g<G; ++g) {
            int t=g-1, b=t/4;
            pattern[g]=1|16|((t&1)?32:2)|((t&2)?4:0)|(b>=1?8:0)|(b>=2?64:0)|(b>=3?128:0);
        }
        for (int i=1; i<=hi; ++i) {
            lambda[i]=lam(i);
            logs[i]=log(double(i));
            if (i>1 && !prime(i)) {
                int q=mf[i];
                group[i]=1+(om[i]&1)+2*xi[i]+4*((q>5)+(q>100)+(q>300));
            }
        }
        for (int x=1; 2*x*x<=hi; x+=2)
            for (int y=1; y*y+2*x*x<=hi; y+=2) ++rho[y*y+2*x*x];
        phi[1]=mu[1]=1;
        for (int d=2; d<=dmax; ++d) {
            int q=mf[d], a=d/q;
            phi[d]=phi[a]*(a%q ? q-1 : q);
            mu[d]=a%q ? -mu[a] : 0;
        }
    }
};

struct Work {
    vector<Mask> seen, multi;
    vector<int> touched;
    explicit Work(int hi): seen(hi/3+1), multi(hi/3+1) {}
    void hit(int q, Mask w) {
        if (!seen[q]) touched.push_back(q);
        multi[q]|=seen[q]&w;
        seen[q]|=w;
    }
    void clear() {
        for (int q:touched) seen[q]=multi[q]=0;
        touched.clear();
    }
};

void signal(const Data &s, int n, Raw &row) {
    int64_t S=0, A=0, B=0, pairs=0;
    for (int a=3; a<n; a+=16) {
        int b=n-a;
        S+=s.rho[a]*s.rho[b];
        if (s.prime(a)) {
            A+=s.rho[b];
            // lib._wsel is zero off the reflected prime support.
            if (s.prime(b)) { ++pairs; B+=s.rho[a]; }
        }
    }
    row[18][0]=pairs;
    for (int w=0; w<W; ++w) row[19][w]=double(A-S+(w==0?B:0))/max<int64_t>(1,S);
}

void collect(const Data &s, Work &scratch, Query t, Raw &row) {
    auto [n, tw, lim, ti, u]=t;
    int cut4=0,cut5=0;
    while (pow(double(cut4+1),4)<=n) ++cut4;
    while (pow(double(cut5+1),5)<=n) ++cut5;

    using Hist=array<int,G>;
    vector<Hist> count(lim+1);
    vector<array<double,G>> lg(u+1);
    Hist left{}, iso{};
    array<Hist,5> q4{}, q5{};
    int divs[512];
    for (int p:s.primes) {
        if (p==2) continue;
        if (p>=n-1) break;
        int m=n-p, g=s.group[m], q=s.mf[m];
        bool central=3*p>n && 3*p<2*n;
        if (!g && central) ++row[6][0];
        if (q>cut4) ++q4[s.om[m]][g];
        if (central && q>cut5) ++q5[s.om[m]][g];
        ++count[1][g];
        lg[1][g]+=s.logs[m];
        bool low=p<n/2;
        if (low) {
            ++left[g];
            if (!g && (n/2)%p) ++iso[g];
        }
        // For m>N/2 a prime m has no other multiple in the support.
        // Composite prime factors are <=n/3 since every m is odd.
        int len=1;
        divs[0]=1;
        for (int a=m; a>1;) {
            int f=s.mf[a];
            if (low && g) scratch.hit(f,s.pattern[g]);
            int old=len, power=1;
            do {
                a/=f;
                power*=f;
                if (power<=lim) {
                    for (int j=0; j<old; ++j) {
                        int d=divs[j]*power;
                        if (d<=lim) {
                            assert(len<512);
                            divs[len++]=d;
                            ++count[d][g];
                            if (d<=u) lg[d][g]+=s.logs[m];
                        }
                    }
                }
            } while (a>1 && s.mf[a]==f);
        }
    }
    row[5][0]=count[1][0];
    // Isolated complements can survive in only a subset of their worlds.
    int isolated[W]={iso[0]};
    for (int p:s.primes) {
        if (p==2) continue;
        if (p>=n/2) break;
        int m=n-p, g=s.group[m];
        if (!g) continue;
        Mask keep=s.pattern[g];
        for (int a=m; a>1 && keep; a/=s.mf[a]) keep&=~scratch.multi[s.mf[a]];
        if (keep && (n/2)%p) for (int w=0; w<W; ++w) isolated[w]+=(keep>>w)&1;
    }
    scratch.clear();
    int64_t corr=0;
    for (int m=1; m<n/2; ++m) corr+=s.lambda[m]*s.lambda[n-m];
    row[17].fill(1-abs(2*corr+1)*pow(log(double(n)),.9)/n);

    for (int w=0; w<W; ++w) {
        auto put=[&](int k,double x){ row[k][w]=x; };
        auto sum=[&](const auto &h, bool sign=false) {
            double r=0;
            for (int g=0; g<G; ++g) if ((s.pattern[g]>>w)&1)
                r+=sign && !(s.pattern[g]&2)?-h[g]:h[g];
            return r;
        };
        double l=sum(left), mass=sum(count[1]);
        put(0,isolated[w]?isolated[w]/l:-1.);
        double T=0,A=0,T55=0,A55=0,sharp=0,E=0;
        // Constant nonzero world weights cancel in these ratios.
        for (int d=1; d<=lim; d+=2) {
            double c=sum(count[d]);
            if (d<=u && s.mu[d]) sharp+=s.mu[d]*(sum(lg[d])-s.logs[d]*c);
            if (d==1 || gcd(d,n)>1) continue;
            if (d<=ti) E+=abs(c-mass/s.phi[d]);
            if (!s.mu[d] || !c) continue;
            double a=abs(sum(count[d],true));
            T55+=a; A55+=c;
            if (d<=tw) { T+=a; A+=c; }
        }
        if (A) put(1,.5-T/A);
        if (A55) put(2,.5-T55/A55);
        if (mass) put(3,.5-abs(sum(count[1],true))/(mass/log(double(n))));
        put(4,sharp>0?(w==0?lg[1][0]:0)/sharp:-1.);
        put(9,mass?.5-E/mass:-1.);
        auto support=[&](auto &hist, int k) {
            double a=sum(hist[1]), b=sum(hist[2]), c=sum(hist[3]), d=sum(hist[4]);
            double M=a+b+c+d, L=-a+b-c+d, S=-.5*a+.25*b-.125*c+.0625*d;
            if (!M) return;
            if (k==4) {
                put(10,-L/M); put(11,.4993-c/M);
            } else {
                put(12,.4-c/M); put(13,(1-2*.4-.02)-L/M); put(14,(M-L-2*c)/M);
                put(15,(-.125*M-S)/M); put(16,(.25*b-.125*c-S)/M);
            }
        };
        support(q4,4); support(q5,5);
    }
}

int main(int argc,char **argv) {
    if (argc!=5) return 1;
    int hi=atoi(argv[1]), num=atoi(argv[2]), dmax=atoi(argv[3]), workers=atoi(argv[4]);
    Data s(hi,dmax);
    vector<Query> tasks(num);
    if (fread(tasks.data(),sizeof(Query),num,stdin)!=size_t(num)) return 2;
    vector<Work> work;
    for (int j=0; j<workers; ++j) work.emplace_back(hi);
    vector<Raw> raw(num);
    parallel(num,workers,[&](int i,int j){
        auto &r=raw[i];
        for (auto &x:r) x.fill(NAN);
        if (tasks[i][1]) {
            r[5].fill(0); r[6].fill(0);
            collect(s,work[j],tasks[i],r);
        } else {
            r[18].fill(0);
            signal(s,tasks[i][0],r);
        }
    });
    return fwrite(raw.data(),sizeof(Raw),num,stdout)==size_t(num)?0:3;
}
