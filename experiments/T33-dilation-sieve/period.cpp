// Whole-period character sum, evaluated by importance sampling. See RESULTS.md.
// Memory before running: 131072 character records < 21 MiB, lookup tables < 3 MiB.
// Build and run through tools/run-limited.sh. The largest integer (97#) fits in 128 bits.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>
using U64 = uint64_t;
using U128 = unsigned __int128;
using Complex = std::complex<double>;
constexpr int primes[] = {2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97};
constexpr int ks[] = {2,3,5,7,11,13,4,8,9,6,10,15};
constexpr int J = 25, K = 12;
const double pi = std::acos(-1.0);
struct Random {
    U64 state;
    U64 next() { // SplitMix64
        U64 z = (state += UINT64_C(0x9e3779b97f4a7c15));
        z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
        return z ^ (z >> 31);
    }
    double unit() { return (next() >> 11) * 0x1p-53; }
    unsigned index(unsigned bound) { // multiply-high with rejection of the incomplete bin
        U128 v = U128(next()) * bound;
        while (U64(v) < (U64(0) - bound) % bound) v = U128(next()) * bound;
        return unsigned(v >> 64);
    }
    U128 below(U128 bound, U128 mask) {
        for (;;) {
            U128 v = next();
            if (mask >> 64) v |= U128(next()) << 64;
            v &= mask;
            if (v < bound) return v;
        }
    }
};
struct Character {
    std::array<unsigned char, J> exponent{};
    uint32_t conductor_mask = 0;
    double weight = 0, standard_ratio = 1;
    std::array<double, K> twist{};
};
struct Bin { U128 first, length, mask; };
struct Period {
    int count;
    U128 P = 1;
    double norm = 4/(pi*pi), delta = 1;
    std::array<double,J> alpha{}, a{}, t{}, t_half{}, kernel_mean{};
    std::array<uint32_t,K> bad{};
    std::vector<std::array<std::array<U64,J>,97>> on_primes;
    std::vector<std::array<std::array<U64,97>,97>> on_residues;
    std::vector<Bin> bins;
    std::vector<std::pair<unsigned,double>> prefix;
    explicit Period(int w) : count(std::upper_bound(primes,primes+J,w)-primes), on_primes(count), on_residues(count) {
        if(w<3 || w>100) throw std::invalid_argument("3 <= w <= 100 required");
        for(int i=0;i<count;++i) {
            int p=primes[i]; P*=p; delta*=1-1.0/p;
            a[i]=(p-2.0)/(p-1); kernel_mean[i]=2.0*p/(p+1);
            t[i]=(1+(p-1)*a[i]*a[i])/p; t_half[i]=(1+(p-1)*a[i])/p;
            if(i==0) { norm*=kernel_mean[i]; continue; }
            double inside=a[i]; // p * Pr(p does not divide N) * a^2 / (p-2)
            double outside=t[i]*kernel_mean[i];
            alpha[i]=inside/(inside+outside); norm*=inside+outside;
            int g=2;
            std::array<int,97> log{};
            for(;g<p;++g) {
                int x=1, order=0;
                do { log[x]=order++; x=x*g%p; } while(x!=1);
                if(order==p-1) break;
            }
            for(int e=1;e<p-1;++e) {
                for(int r=1;r<p;++r) {
                    unsigned num=e*log[r]%(p-1);
                    on_residues[i][e][r]=U64(((U128(num)<<64)+(p-1)/2)/(p-1));
                }
                for(int j=0;j<count;++j) on_primes[i][e][j]=on_residues[i][e][primes[j]%p];
            }
            for(int j=0;j<K;++j) if(ks[j]%p==0) bad[j]|=1u<<i;
        }
        U128 end=P/4, start=std::min<U128>(end,512); // n=2i+1 < P/2
        for(unsigned i=0;i<start;++i) {
            unsigned n=2*i+1;
            if(std::none_of(primes,primes+count,[&](int p){return n%p==0;})) prefix.push_back({n,cot_weight(n)});
        }
        for(U128 i=start;i<end;) {
            U128 length=std::min(i,end-i), mask=1;
            while(mask<length-1) mask=(mask<<1)|1;
            bins.push_back({i,length,mask}); i+=length;
        }
    }
    double cot_weight(U128 n) const { return (pi/double(P))/std::tan(pi*double(n)/double(P)); }
    static double angle(U64 phase) { return double(phase)*0x1p-64*(2*pi); }
    Character draw(Random& rng) const {
        Character c;
        unsigned parity=0;
        for(int i=1;i<count;++i) if(rng.unit()<alpha[i]) {
            c.exponent[i]=1+rng.index(primes[i]-2); c.conductor_mask|=1u<<i; parity+=c.exponent[i];
        }
        if(!(parity&1)) return c;
        std::array<U64,J> phase{};
        for(int i=1;i<count;++i) if(c.exponent[i]) {
            const auto& row=on_primes[i][c.exponent[i]];
            for(int j=0;j<count;++j) phase[j]+=row[j];
        }
        c.weight=1;
        for(int i=0;i<count;++i) {
            if(c.exponent[i]) { c.standard_ratio/=a[i]; continue; }
            double p=primes[i], x=std::cos(angle(phase[i]));
            c.weight*=2*(1-x)/((1+1/(p*p)-2*x/p)*kernel_mean[i]);
            if(i) c.standard_ratio*=t_half[i]/t[i];
        }
        for(int j=0;j<K;++j) {
            if(c.conductor_mask & bad[j]) continue;
            U64 z=0; int k=ks[j];
            for(int i=0;i<count;++i) while(k%primes[i]==0) { z+=phase[i]; k/=primes[i]; }
            if(k!=1) { // only needed by optional small-w runs
                for(int i=1;i<count;++i) if(c.exponent[i]) z+=on_residues[i][c.exponent[i]][k%primes[i]];
            }
            c.twist[j]=std::cos(angle(z));
        }
        return c;
    }
    Complex value(const Character& c, U128 n, bool known_unit=false) const {
        U64 phase=0;
        for(int i=1;i<count;++i) {
            if(known_unit && !c.exponent[i]) continue;
            int r=n%primes[i];
            if(!r) return 0.;
            phase+=on_residues[i][c.exponent[i]][r];
        }
        double z=angle(phase); return {std::cos(z),std::sin(z)};
    }
    double l_squared(const Character& c, Random& rng, int reps) const {
        Complex start=0;
        for(auto [n,weight]:prefix) start+=weight*value(c,n,true);
        Complex estimates[2]={start,start};
        for(auto& estimate:estimates) for(const auto& b:bins) {
            Complex sum=0;
            for(int r=0;r<reps;++r) {
                U128 n=2*(b.first+rng.below(b.length,b.mask))+1;
                Complex ch=value(c,n);
                if(ch!=Complex(0)) sum+=ch*cot_weight(n);
            }
            estimate+=sum*(double(b.length)/reps);
        }
        return std::real(estimates[0]*std::conj(estimates[1]));
    }
    // Per row: unit mass, twist moment and conductor-coprimality mass for each k.
    using Row=std::array<double,1+2*K>;
    void add(std::array<Row,2>& rows, const Character& c, double weight) const {
        for(int s=0;s<2;++s) {
            double v=weight*(s?c.standard_ratio:1); rows[s][0]+=v;
            for(int j=0;j<K;++j) if(!(c.conductor_mask & bad[j])) {
                rows[s][1+2*j]+=v*c.twist[j]; rows[s][2+2*j]+=v;
            }
        }
    }
};
int main(int argc,char** argv) {
    if(argc!=7) { std::cerr<<"w batches proposals_per_batch corrections_per_batch draws_per_bin seed\n"; return 2; }
    int w=std::stoi(argv[1]), batches=std::stoi(argv[2]), n=std::stoi(argv[3]), corrections=std::stoi(argv[4]), reps=std::stoi(argv[5]);
    if(std::min({n,batches,corrections,reps})<1) return 2;
    Period period(w); Random rng{std::stoull(argv[6])};
    std::cout<<std::setprecision(15);
    for(int b=0;b<batches;++b) {
        std::vector<Character> chars(n); std::vector<double> cumul(n); double total=0;
        std::array<Period::Row,2> rows{};
        for(int i=0;i<n;++i) {
            chars[i]=period.draw(rng); total+=chars[i].weight; cumul[i]=total;
            if(chars[i].weight) period.add(rows,chars[i],chars[i].weight);
        }
        if(total) for(int j=0;j<corrections;++j) { // stratified resampling, conditional mean is the exact sum
            double u=(j+rng.unit())*(total/corrections);
            auto idx=std::upper_bound(cumul.begin(),cumul.end(),u)-cumul.begin();
            if(idx==n) idx=n-1;
            const auto& c=chars[idx]; double residual=period.l_squared(c,rng,reps)-1;
            period.add(rows,c,total/corrections*residual);
        }
        for(int s=0;s<2;++s) for(double v:rows[s]) std::cout<<v*period.norm/n/(s?period.delta:1)<<' ';
        std::cout<<std::endl;
    }
}
