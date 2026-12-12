// Job 41. Odd m=2i+1, p=2j+1. Intersect four planes with j=N/2-1-i.
// Output raw rows of four uint32 counts, in even N order.
#include "sieve.hpp"
#include <array>
#ifdef __ARM_NEON
#include <arm_neon.h>
#endif

using Word = uint64_t;
using Plane = vector<Word>;
using Counts = array<uint32_t,4>;

Counts count4(const Word *p, const array<Plane,4>& m, int lo, int hi) {
    Counts out{};
    int i=lo/64;
    auto one = [&](Word mask) {
        for (int c=0; c<4; ++c) out[c]+=__builtin_popcountll(m[c][i] & p[i] & mask);
        ++i;
    };
    if (lo>=hi) return out;
    if (i==hi/64) {
        one((~Word(0) << (lo%64)) & ((Word(1) << (hi%64))-1));
        return out;
    }
    if (lo%64) one(~Word(0) << (lo%64));
#ifdef __ARM_NEON
    // At most 31 x 8 one-bits per byte before widening.
    uint32x4_t total[4]{};
    for (; i+62<=hi/64; i+=62) {
        uint8x16_t acc[4]{};
        for (int j=i; j<i+62; j+=2) {
            auto v=vreinterpretq_u8_u64(vld1q_u64(p+j));
            for (int c=0; c<4; ++c) {
                auto w=vreinterpretq_u8_u64(vld1q_u64(&m[c][j]));
                acc[c]=vaddq_u8(acc[c],vcntq_u8(vandq_u8(v,w)));
            }
        }
        for (int c=0; c<4; ++c) total[c]=vpadalq_u16(total[c],vpaddlq_u8(acc[c]));
    }
    for (int c=0; c<4; ++c) out[c]+=vaddvq_u32(total[c]);
#endif
    while (i<hi/64) one(~Word(0));
    if (hi%64) one((Word(1) << (hi%64))-1);
    return out;
}

int main(int argc, char **argv) {
    if (argc!=4) return 1;
    int lo=atoi(argv[1]), hi=atoi(argv[2]), workers=atoi(argv[3]);
    Sieve s(hi);
    int words=(hi/2+63)/64, bits=words*64;
    vector<Plane> rev(64, Plane(words+1));
    for (int p:s.primes) if (p>2) {
        int i=bits-1-p/2;
        rev[0][i/64]|=Word(1)<<(i%64);
    }
    for (int a=1; a<64; ++a)
        for (int j=0; j<words; ++j)
            rev[a][j]=(rev[0][j]>>a) | (rev[0][j+1]<<(64-a));

    for (int q:s.primes) {
        if (lo>=hi) break;
        int end=min<double>(hi,pow(double(q),5)+1); // q^5 odd
        if (end<=lo) continue;
        array<Plane,4> planes;
        for (auto &v:planes) v.resize(words);
        for (int m=3; m<end-1; m+=2) if (s.mf[m]>=q) {
            int i=m/2;
            planes[s.om[m]-1][i/64]|=Word(1)<<(i%64);
        }
        int num=(end-lo)/2;
        vector<Counts> result(num);
        parallel((num+255)/256,workers,[&](int block,int) {
            for (int k=block*256; k<min(num,block*256+256); ++k) {
                int n=lo+2*k, off=bits-n/2;
                result[k]=count4(&rev[off%64][off/64],planes,(n+3)/6,(2*n+2)/6);
            }
        });
        fprintf(stderr,"C1..4 %d..%d, q=%d\n",lo,end,q);
        if (fwrite(result.data(),sizeof(Counts),num,stdout)!=size_t(num)) return 2;
        lo=end;
    }
}
