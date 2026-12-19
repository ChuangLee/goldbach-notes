// Whole-period controls at H = Nmid/2. Keep the actual left half or
// translate both sides. The variance formulas are derived in SHIFT.md.
#pragma once
static void shift(const Counts& x,int b,double s,double z) {
    const int H=3*(x.K/4), J=H/2;
    vector<int> pairs(J);
    vector<double> err(workers());
    {
        Cyclic fft(b-1);
        fft.square([&](int,size_t i,double *a,int len) {
            for (int j=0;j<len;++j) a[j]=i+j<size_t(J) ? x.flags[i+j] : 0.;
        },[&](int w,size_t i,double *a,int len) {
            if (i>=size_t(J)) return;
            for (int j=0;j<len;++j) {
                int v=int(std::nearbyint(a[j]));
                err[w]=std::max(err[w],std::abs(v-a[j]));
                pairs[i+j]=v;
            }
        },true);
    }
    const long long n=std::accumulate(x.flags.begin(),x.flags.begin()+J,0LL);
    require(pairs[0]==n && std::accumulate(pairs.begin()+1,pairs.end(),0LL)==n*(n-1)/2,
            "wrong total for the ordered differences");
    for (int h:{1,J/3,J-29}) {
        int direct=0;
        for (int i=h;i<J;++i) direct+=x.flags[i]&x.flags[i-h];
        require(pairs[h]==direct,"direct difference mismatch");
    }
    double residual=*std::max_element(err.begin(),err.end());
    require(residual<.01,"difference rounding check failed");

    // For odd primes form K(2j) = product_{p does not divide j} (1-r_p).
    // Only even differences have positive weight. P2 = 2 phi(Q)/Q.
    double P2=1, base1=1,base2=1;
    struct Step { int p; double one,two; };
    vector<Step> steps;
    for (double p:x.primes) {
        if (p>z) break;
        double one=1-(p-1)/(p*(p-2)),two=1-(2*p-1)/(p*(p-1));
        P2*=1-1/p; base1*=one; base2*=two;
        steps.push_back({int(p),1/one,1/two});
    }
    int chunks=(J+block-1)/block;
    vector<double> first(chunks),second(chunks);
    parallel_for(chunks,[&](int,auto next) {
        vector<double> a(block),c(block);
        for (int t;(t=next())<chunks;) {
            int l=std::max(1,t*block),h=std::min(J,(t+1)*block);
            std::fill_n(a.data(),h-l,base1);
            std::fill_n(c.data(),h-l,base2);
            for (auto [p,f,g]:steps) {
                for (int i=(p-l%p)%p;i<h-l;i+=p) {
                    a[i]*=f; c[i]*=g;
                }
            }
            // Pairwise reduce small blocks to keep roundoff below printed precision.
            for (int j=l;j<h;j+=64) {
                double y=0,v=0;
                for (int r=j;r<std::min(h,j+64);++r) {
                    y+=pairs[r]*a[r-l]; v+=(H-2*r)*c[r-l];
                }
                first[t]+=y; second[t]+=v;
            }
        }
    });
    double one=1+(2./n)*std::reduce(first.begin(),first.end())-n*P2;
    double two=1+(2./H)*std::reduce(second.begin(),second.end())-H*P2*P2/2;
    cout<<"{\"b\":"<<b<<",\"s\":"<<s<<",\"H\":"<<H<<",\"A\":"<<n
        <<",\"right\":"<<one<<",\"both\":"<<two<<",\"max_roundoff\":"<<residual<<"}"<<std::endl;
}
