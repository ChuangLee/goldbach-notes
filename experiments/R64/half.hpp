// Rios, Table 2: one side is the real prime table. Keep the same k as R64.
// At each k use the *current* prefix moments, interpolating the coefficients
// of the kernel only. See BIG.md for the two truncation estimates.
#pragma once
namespace half_side {
constexpr int terms=48, cells=4096;
using Poly=array<double,terms>;
constexpr int starts[]={1000000,10000000,100000000,300000000,1000000000};
struct Stat {
    long long n=0;
    double raw=0,pred=0,total=0,total2=0;
    void put(double v,double m) {
        ++n; raw+=(v-m)*(v-m); pred+=m;
        double u=(v-m)/std::sqrt(m);
        total+=u; total2+=u*u;
    }
    void merge(const Stat& a) {
        n+=a.n; raw+=a.raw; pred+=a.pred; total+=a.total; total2+=a.total2;
    }
    void print() const {
        cout<<"{\"n\":"<<n<<",\"ratio_of_sums\":"<<raw/pred<<",\"mean\":"<<total/n
            <<",\"var\":"<<total2/n-(total/n)*(total/n)<<"}";
    }
};
static void add(Poly& m,double p) {
    double v=1;
    for (double& a:m) { a+=v; v*=p; }
}
static Poly kernel(int k,int K) {
    double f=1/std::log(2.*k), y=K/(2.*k), scale=1;
    Poly c{};
    c[0]=f;
    for (int j=1;j<terms;++j) {
        for (int i=1;i<=j;++i) c[j]+=c[j-i]/i;
        c[j]*=f;
    }
    for (double& a:c) { a*=scale; scale*=y; }
    return c;
}
static void report(const Counts& x,int b) {
    const int K=1<<b,lo=K/2,step=lo/cells;
    vector<Poly> sums(2*cells+1), coeff(cells+3);
    parallel_for(2*cells,[&](int,auto next) {
        for (int t;(t=next())<2*cells;) {
            for (int p=t*step+1;p<(t+1)*step;p+=2)
                if (x.flags[p/2]) add(sums[t+1],double(p)/K);
            if (t<=cells+2) coeff[t]=kernel(lo+(t-1)*step,K);
        }
    });
    for (int t=1;t<=2*cells;++t)
        for (int j=0;j<terms;++j) sums[t][j]+=sums[t-1][j];

    struct Cell { Stat full; array<Stat,std::size(starts)> cut; };
    vector<Cell> parts(cells);
    vector<double> errors(cells);
    parallel_for(cells,[&](int,auto next) {
        for (int t;(t=next())<cells;) {
            int l=lo+t*step;
            auto F=x.factors(l,l+step,0);
            auto m=sums[cells+t];
            for (int k=l;k<l+step;++k) {
                bool diagonal=(k&1) && x.flags[k/2];
                if (diagonal) add(m,double(k)/K);
                double u=double(k-l)/step;
                double weights[]={-u*(u-1)*(u-2)/6,(u+1)*(u-1)*(u-2)/2,
                                  -(u+1)*u*(u-2)/2,(u+1)*u*(u-1)/6};
                double X=0;
                for (int j=0;j<terms;++j) {
                    double a=0;
                    for (int i=0;i<4;++i) a+=coeff[t+i][j]*weights[i];
                    X+=a*m[j];
                }
                if (k==lo+step/2 || k==K-1) {
                    double direct=0,carry=0;
                    for (int p=3;p<=k;p+=2) if (x.flags[p/2]) {
                        double inc=1/std::log(2.*k-p)-carry, val=direct+inc;
                        carry=(val-direct)-inc;
                        direct=val;
                    }
                    errors[t]=std::abs(X/direct-1);
                    require(errors[t]<1e-10,"X direct check failed");
                }
                int r=(x.G[k-x.lo]+diagonal)/2;
                double mean=singular*F[k-l]*X;
                parts[t].full.put(r,mean);
                for (unsigned j=0;j<std::size(starts);++j)
                    if (unsigned(k-starts[j]/2)<1000) parts[t].cut[j].put(r,mean);
            }
        }
    });
    Cell result;
    for (auto& a:parts) {
        result.full.merge(a.full);
        for (unsigned i=0;i<std::size(starts);++i) result.cut[i].merge(a.cut[i]);
    }
    cout<<"{\"b\":"<<b<<",\"half\":";
    result.full.print();
    cout<<",\"check_rel\":"<<*std::max_element(errors.begin(),errors.end())<<",\"short\":{";
    bool sep=false;
    for (unsigned i=0;i<std::size(starts);++i) if (result.cut[i].n) {
        cout<<(sep?",":"")<<"\""<<starts[i]<<"\":";
        result.cut[i].print();
        sep=true;
    }
    cout<<"}}"<<std::endl;
}
} // namespace half_side
