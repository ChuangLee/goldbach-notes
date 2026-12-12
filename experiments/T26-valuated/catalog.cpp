// Exact exterior powers, using signed integer coefficients on the cyclic group.
// Build: g++ -O3 -std=c++20 -mavx2 -fopenmp catalog.cpp -o catalog
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fcntl.h>
#include <fstream>
#include <immintrin.h>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <string>
#include <unistd.h>
#include <vector>

using Mask = uint32_t;
struct Drop {
    uint16_t parent;
    uint8_t unit, offset, point;
    int8_t sign;
};
struct Orbit {
    Mask mask;
    int size;
    std::vector<Drop> drops;
    std::vector<int> children;
    int parent = 0, unit = 1, offset = 0, point = 0, row_sum = 0;
};
struct Poly { __m256i low, high; };  // Two bytes of each signed coefficient, in separate lanes.
struct Shuffle { __m256i same, cross; };
struct Accum { __m256i first, second; };

class Catalog {
    int n, p, q, degree, top, fd;
    std::array<std::vector<Orbit>, 14> orbits;
    std::array<int, 14> base{}, scale{}, inverse_scale{};
    std::array<int64_t, 14> start{};
    std::array<std::array<Shuffle, 27>, 27> shuffles{};
    std::array<int, 27> inv{};
    static constexpr int digit_limit = 32768;
    std::array<uint8_t, digit_limit + 1> vp{};
    std::vector<std::vector<uint8_t>> digits;
    std::vector<uint8_t> orders;
    int pascal[6][6]{};

    void build_tree() {
        // Each entry describes an affine image of a representative of its own size.
        const Mask full = (1u << n) - 1;
        std::vector<uint32_t> images(1u << n);
        for (int k = 0; k < top; ++k) {
            for (int i = 0; i < (int)orbits[k].size(); ++i) {
                for (int u = 1; u < n; ++u) if (inv[u]) {
                    Mask image = 0;
                    int parity = 0;
                    for (Mask b = orbits[k][i].mask; b; b &= b-1) {
                        int t = u * std::countr_zero(b) % n;
                        parity ^= std::popcount(image >> (t+1)) & 1;
                        image |= 1u << t;
                    }
                    for (int a = 0; a < n; ++a) {
                        images[image] = i | (u << 16) | (a << 21) | (parity << 26);
                        const int wrap = image >> (n-1);
                        image = ((image << 1) & full) | wrap;
                        parity ^= wrap & ((k-1) & 1);
                    }
                }
            }
        }
        for (int k = 1; k <= top; ++k) {
            for (int i = 0; i < (int)orbits[k].size(); ++i) {
                auto &child = orbits[k][i];
                int position = 0;
                for (Mask b = child.mask; b; b &= b-1, ++position) {
                    const int s = std::countr_zero(b);
                    const uint32_t code = images[child.mask ^ (1u << s)];
                    assert(code);
                    const int parity = (code >> 26) ^ ((k-1+position) & 1);
                    child.drops.push_back({(uint16_t)code, (uint8_t)((code>>16)&31),
                        (uint8_t)((code>>21)&31), (uint8_t)s, (int8_t)(parity ? -1 : 1)});
                }
                const auto edge = *std::min_element(child.drops.begin(), child.drops.end(),
                    [](const Drop &a, const Drop &b) { return a.parent < b.parent; });
                auto &parent = orbits[k-1][edge.parent];
                parent.children.push_back(i);
                child.parent = edge.parent;
                child.unit = parent.unit * inv[edge.unit] % n;
                child.offset = (parent.offset + n*n - child.unit*edge.offset) % n;
                child.point = (child.unit*edge.point + child.offset) % n;
                child.row_sum = (parent.row_sum + child.point) % n;
            }
        }
    }

    void setup_arithmetic() {
        for (int u = 1; u < n; ++u) for (int v = 1; v < n; ++v)
            if (u*v%n == 1) inv[u] = v;
        for (int u = 1; u < n; ++u) if (inv[u]) {
            for (int shift = 0; shift < n; ++shift) {
                alignas(32) uint8_t same[32], cross[32];
                for (int i = 0; i < 32; ++i) {
                    int j = (i+n-shift)*inv[u]%n;
                    same[i] = i < n && (i>>4) == (j>>4) ? j%16 : 128;
                    cross[i] = i < n && (i>>4) != (j>>4) ? j%16 : 128;
                }
                shuffles[u][shift] = {_mm256_load_si256((__m256i*)same),
                                      _mm256_load_si256((__m256i*)cross)};
            }
        }
        for (int k = 1; k <= top; ++k) {
            base[k] = base[k-1];
            for (int diff = 1; diff < k; ++diff) {
                int power = 1;
                while (diff % (power*p) == 0) power *= p;
                base[k] += power;
            }
            scale[k] = base[k]/degree;
            int factor = 1;
            for (int i = scale[k-1]; i < scale[k]; ++i) factor *= p;
            if (p == 2) inverse_scale[k] = std::countr_zero((unsigned)factor);
            else {
                int a = 1;
                while ((a*factor)%65536 != 1) a += 2;
                inverse_scale[k] = a;
            }
        }
        vp[0] = 100;
        for (int i = 1; i <= digit_limit; ++i)
            vp[i] = i%p ? 0 : 1+vp[i/p];
        for (int power = 1; power <= digit_limit; power *= p) {
            std::vector<uint8_t> row(2*digit_limit+1);
            for (int v = -digit_limit; v <= digit_limit; ++v)
                row[digit_limit+v] = ((v/power)%p+p)%p;
            digits.push_back(std::move(row));
        }
        for (int i = 0; i <= p; ++i) {
            pascal[i][0] = pascal[i][i] = 1;
            for (int j = 1; j < i; ++j) pascal[i][j] = pascal[i-1][j-1] + pascal[i-1][j];
        }
        // q <= 9. Table of multiplicities at 1 for every degree < q polynomial mod p.
        int states = 1;
        for (int i = 0; i < q; ++i) states *= p;
        orders.resize(states);
        for (int code = 0; code < states; ++code) {
            int coeff[9]{}, digits_code = code;
            for (int i = 0; i < q; ++i) {
                coeff[i] = digits_code % p;
                digits_code /= p;
            }
            int first = q;
            // Shift X -> 1+Y, using triangular additions in place.
            for (int j = 1; j < q; ++j)
                for (int i = q-2; i >= j-1; --i) coeff[i] = (coeff[i]+coeff[i+1])%p;
            for (int i = 0; i < q; ++i) if (coeff[i]) { first = i; break; }
            orders[code] = first;
        }
    }

    static __m256i permute(__m256i v, const Shuffle &s) {
        const auto swapped = _mm256_permute2x128_si256(v,v,1);
        return _mm256_or_si256(_mm256_shuffle_epi8(v,s.same),
                               _mm256_shuffle_epi8(swapped,s.cross));
    }
    static Poly pack(Accum v) {
        const auto mask = _mm256_set1_epi16(255);
        return {_mm256_packus_epi16(_mm256_and_si256(v.first,mask),_mm256_and_si256(v.second,mask)),
                _mm256_packus_epi16(_mm256_srli_epi16(v.first,8),_mm256_srli_epi16(v.second,8))};
    }
    static Accum unpack(const Poly &v) {
        return {_mm256_unpacklo_epi8(v.low,v.high), _mm256_unpackhi_epi8(v.low,v.high)};
    }

    template<int P, int Q>
    uint8_t valuation(Accum v, int k) const {
        constexpr int D = (P-1)*Q;
        alignas(32) int16_t h[32];
        _mm256_store_si256((__m256i*)h, _mm256_permute2x128_si256(v.first,v.second,0x20));
        _mm256_store_si256((__m256i*)(h+16), _mm256_permute2x128_si256(v.first,v.second,0x31));
        int a[D], m = 100;
        for (int i = 0; i < D; ++i) {
            a[i] = (h[i]-h[D+i%Q])/P;
            m = std::min(m,(int)vp[std::abs(a[i])]);
        }
        if (m == 100) return 255;
        const uint8_t *digit = digits[m].data()+digit_limit;
        int reduced[D];
        for (int i = 0; i < D; ++i) reduced[i] = digit[a[i]];
        for (int b = 0; b < P-1; ++b) {
            int code = 0;
            for (int t = Q-1; t >= 0; --t) {
                int sum = 0;
                for (int j = b; j < P-1; ++j) sum += pascal[j][b]*reduced[j*Q+t];
                code = P*code + sum%P;
            }
            if (code) {
                int excess = D*(scale[k]+m)+Q*b+orders[code]-base[k];
                if (excess < 0 || excess >= 255) std::abort();
                return excess;
            }
        }
        std::abort();
    }

    template<int P, int Q>
    std::vector<Poly> evaluate(int k, int row, const std::vector<Poly> &prior,
                               bool keep, bool emit) const {
        constexpr int N = P*Q;
        const auto &current = orbits[k][row];
        const int sum = orbits[k-1][current.parent].row_sum;
        const int last = current.point;
        const int count = keep ? orbits[k].size() : row+1;
        std::vector<Poly> values(keep ? count : 0);
        std::vector<uint8_t> output(emit ? row+1 : 0);
        int row_shift[N], col_shift[N];
        for (int t = 0; t < N; ++t) {
            row_shift[t] = sum*t%N;
            col_shift[t] = last*t%N;
        }
        for (int j = 0; j < count; ++j) {
            Accum acc{_mm256_setzero_si256(),_mm256_setzero_si256()};
            for (const auto &edge : orbits[k][j].drops) {
                int shift = row_shift[edge.offset]+col_shift[edge.point];
                if (shift >= N) shift -= N;
                const auto &pattern = shuffles[edge.unit][shift];
                const auto &parent = prior[edge.parent];
                const auto z = unpack({permute(parent.low,pattern),permute(parent.high,pattern)});
                const auto sign = _mm256_set1_epi16(edge.sign);
                acc.first = _mm256_add_epi16(acc.first,_mm256_sign_epi16(z.first,sign));
                acc.second = _mm256_add_epi16(acc.second,_mm256_sign_epi16(z.second,sign));
            }
            if constexpr (P == 2) {
                auto shift = _mm_cvtsi32_si128(inverse_scale[k]);
                acc.first = _mm256_sra_epi16(acc.first,shift);
                acc.second = _mm256_sra_epi16(acc.second,shift);
            } else {
                auto inverse = _mm256_set1_epi16((short)inverse_scale[k]);
                acc.first = _mm256_mullo_epi16(acc.first,inverse);
                acc.second = _mm256_mullo_epi16(acc.second,inverse);
            }
            if (keep) values[j] = pack(acc);
            if (emit && j <= row) output[j] = valuation<P,Q>(acc,k);
        }
        if (emit) {
            int64_t offset = start[k]+(int64_t)row*(row+1)/2;
            if (pwrite(fd,output.data(),row+1,offset) != row+1) std::abort();
        }
        return values;
    }

    template<int P, int Q>
    void traverse(int k, int row, const std::vector<Poly> &parent, int stop) const {
        const auto &children = orbits[k][row].children;
        bool descend = k < stop && !children.empty();
        auto values = evaluate<P,Q>(k,row,parent,descend,true);
        if (descend) for (int child : children) traverse<P,Q>(k+1,child,values,stop);
    }

public:
    Catalog(int order, int prime, int max_k, std::string source, std::string dest):
        n(order),p(prime),q(n/p),degree(n-q),top(max_k) {
        std::ifstream file(source);
        std::string header;
        std::getline(file,header);
        int k, size;
        Mask mask;
        while (file >> k >> mask >> size) if (k <= top) orbits[k].push_back({mask, size, {}, {}});
        if (orbits[0].size()!=1 || orbits[top].empty()) std::abort();
        setup_arithmetic();
        build_tree();
        fd = open(dest.c_str(), O_CREAT|O_EXCL|O_RDWR,0600);
        if (fd < 0) { perror("raw table"); std::exit(1); }
        int64_t length = 0;
        for (int t = 0; t <= top; ++t) {
            start[t] = length;
            int64_t width = orbits[t].size();
            length += width*(width+1)/2;
        }
        if (ftruncate(fd,length)) std::abort();
    }

    template<int P, int Q> void run() {
        alignas(32) uint8_t low[32]{}, high[32]{};
        low[0] = P-1;
        for (int j = 1; j < P; ++j) low[j*Q] = high[j*Q] = 255;
        std::vector<Poly> root{{_mm256_load_si256((__m256i*)low),_mm256_load_si256((__m256i*)high)}};
        const uint8_t zero = 0;
        if (pwrite(fd,&zero,1,0) != 1) std::abort();
        const int split = std::min(top, n >= 25 ? 8 : 3);
        if (split > 1) traverse<P,Q>(1,0,root,split-1);
        const int jobs = orbits[split].size();
        #pragma omp parallel for schedule(dynamic,1)
        for (int row = 0; row < jobs; ++row) {
            int path[14]{};
            path[split] = row;
            for (int k = split; k > 1; --k) path[k-1] = orbits[k][path[k]].parent;
            auto values = root;
            for (int k = 1; k < split; ++k) values = evaluate<P,Q>(k,path[k],values,true,false);
            traverse<P,Q>(split,row,values,top);
        }
        if (close(fd)) std::abort();
    }
};

int main(int argc, char **argv) {
    if (argc != 5) { std::cerr << "usage: catalog M max_k orbits.tsv new-raw-file\n"; return 1; }
    const int n = std::stoi(argv[1]), top = std::stoi(argv[2]);
    int p = n%2==0 ? 2 : n%3==0 ? 3 : 5;
    if (n != 4 && n != 8 && n != 9 && n != 16 && n != 25 && n != 27) return 1;
    if (top < 1 || top > n/2) return 1;
    Catalog catalog(n,p,top,argv[3],argv[4]);
    switch (n) {
        case 4: catalog.run<2,2>(); break;
        case 8: catalog.run<2,4>(); break;
        case 9: catalog.run<3,3>(); break;
        case 16: catalog.run<2,8>(); break;
        case 25: catalog.run<5,5>(); break;
        case 27: catalog.run<3,9>(); break;
        default: return 1;
    }
}
