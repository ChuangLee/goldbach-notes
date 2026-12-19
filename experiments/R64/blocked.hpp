// B, R64. Double precision real cyclic square of length 2*K.
// First FFT the columns of x[i*m+j], then the rows after a phase rotation.
// Only the nonnegative column frequencies are stored. No full-size transpose.
#pragma once
#include <Accelerate/Accelerate.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <thread>
#include <vector>

using std::vector;
inline int workers() {
    const char* p = std::getenv("R64_THREADS");
    return std::clamp(p ? std::atoi(p) : 10, 1, 16);
}

template<class F> void parallel_for(int jobs, F f) {
    std::atomic<int> next{0};
    vector<std::thread> team;
    for (int w=0; w<std::min(workers(),jobs); ++w)
        team.emplace_back([&,w] {
            auto step = [&]() { return next.fetch_add(1, std::memory_order_relaxed); };
            f(w,step);
        });
    for (auto &t: team) t.join();
}

struct Plan {
    FFTSetupD plan;
    explicit Plan(int bits) : plan(vDSP_create_fftsetupD(bits,kFFTRadix2)) {
        if (!plan) std::abort();
    }
    ~Plan() { vDSP_destroy_fftsetupD(plan); }
};

struct Cyclic {
    static constexpr int stripe=32;
    const int nb,mb,n,m;
    const size_t L;
    std::unique_ptr<double[]> buf;
    vector<double> c,s;

    explicit Cyclic(int b) : nb(std::min(13,(b+1)/2)), mb(b+1-nb),
        n(1<<nb),m(1<<mb),L(size_t(n)*m),
        buf(new double[L+2*m]),c(m+n),s(m+n) {
        for (int i=0;i<n+m;++i) {
            double a=2*M_PI*(i<m ? double(i)/L : double(i-m)/n);
            c[i]=std::cos(a); s[i]=std::sin(a);
        }
    }

    // 'read' and 'write' operate on contiguous stripes. vDSP's real forward
    // transform packs DC and Nyquist together and includes a factor of two.
    template<bool forward, class IO> void columns(IO io) {
        parallel_for(m/stripe,[&](int w,auto next) {
            Plan p(nb);
            vector<double> re(n/2*stripe),im(n/2*stripe);
            for (int t; (t=next())<m/stripe;) {
                int j=t*stripe;
                if constexpr(forward) {
                    for (int i=0;i<n/2;++i) {
                        io(w,size_t(2*i)*m+j,re.data()+i*stripe,stripe);
                        io(w,size_t(2*i+1)*m+j,im.data()+i*stripe,stripe);
                    }
                } else {
                    std::copy_n(buf.get()+j,stripe,re.data());
                    std::copy_n(buf.get()+L+j,stripe,im.data());
                    for (int i=1;i<n/2;++i) {
                        auto a=buf.get()+size_t(2*i)*m+j;
                        std::copy_n(a,stripe,re.data()+i*stripe);
                        std::copy_n(a+m,stripe,im.data()+i*stripe);
                    }
                }
                for (int q=0;q<stripe;++q) {
                    DSPDoubleSplitComplex z{re.data()+q,im.data()+q};
                    vDSP_fft_zripD(p.plan,&z,stripe,nb,forward?FFT_FORWARD:FFT_INVERSE);
                }
                if constexpr(forward) {
                    std::copy_n(re.data(),stripe,buf.get()+j);
                    std::copy_n(im.data(),stripe,buf.get()+L+j);
                    for (int i=1;i<n/2;++i) {
                        auto a=buf.get()+size_t(2*i)*m+j;
                        std::copy_n(re.data()+i*stripe,stripe,a);
                        std::copy_n(im.data()+i*stripe,stripe,a+m);
                    }
                } else {
                    for (int i=0;i<n/2;++i) {
                        io(w,size_t(2*i)*m+j,re.data()+i*stripe,stripe);
                        io(w,size_t(2*i+1)*m+j,im.data()+i*stripe,stripe);
                    }
                }
            }
        });
    }

    void rows(bool differences) {
        parallel_for(n/2+1,[&](int,auto next) {
            Plan p(mb);
            vector<double> a(m),b(m);
            double scale=0.25/L;
            for (int r; (r=next())<=n/2;) {
                double* x=buf.get()+size_t(2*r)*m;
                double* y=x+m;
                if (r==0 || r==n/2) std::fill_n(y,m,0.);
                // exp(2 pi i r j/L), using exact integer reduction of r*j
                for (int j=0;j<m;++j) {
                    int u=r*j, lo=u&(m-1), hi=m+(u>>mb);
                    a[j]=c[lo]*c[hi]-s[lo]*s[hi];
                    b[j]=s[lo]*c[hi]+c[lo]*s[hi];
                }
                DSPDoubleSplitComplex z{x,y},phase{a.data(),b.data()};
                vDSP_zvmulD(&phase,1,&z,1,&z,1,m,-1);
                vDSP_fft_zipD(p.plan,&z,1,mb,FFT_FORWARD);
                vDSP_zvmulD(&z,1,&z,1,&z,1,m,differences ? -1 : 1);
                vDSP_fft_zipD(p.plan,&z,1,mb,FFT_INVERSE);
                vDSP_zvmulD(&phase,1,&z,1,&z,1,m,1);
                vDSP_vsmulD(x,1,&scale,x,1,m);
                vDSP_vsmulD(y,1,&scale,y,1,m);
            }
        });
    }

    template<class Read,class Write> void square(Read read,Write write,bool differences=false) {
        columns<true>(read);
        rows(differences);
        columns<false>(write);
    }
};
