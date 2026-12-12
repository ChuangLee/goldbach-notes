#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <vector>

using std::vector;
constexpr int limit = 10000000;

struct Tables {
    vector<int> least, primes;
    vector<int8_t> mu, liouville;
    vector<double> mangoldt;
    Tables() : least(limit + 1), mu(limit + 1), liouville(limit + 1), mangoldt(limit + 1) {
        mu[1] = liouville[1] = 1;
        for (int n = 2; n <= limit; ++n) {
            if (!least[n]) {
                least[n] = n;
                primes.push_back(n);
            }
            int q = least[n], rest = n / q;
            liouville[n] = -liouville[rest];
            mu[n] = rest % q ? -mu[rest] : 0;
            for (int p : primes) {
                if (p > q || p > limit / n) break;
                least[p*n] = p;
            }
        }
        for (int p : primes)
            for (int64_t k = p; k <= limit; k *= p) mangoldt[k] = std::log(p);
    }
};

// The three disjoint parts of the boundary of the reduced-form domain.
// At a fundamental discriminant all forms counted here are primitive.
vector<uint16_t> ambiguous_counts() {
    int bound = 4*limit;
    vector<uint16_t> counts(bound + 1);
    for (int a = 1; 3*a*a <= bound; ++a) {
        for (int m = 4*a*a; m <= bound; m += 4*a) ++counts[m]; // b=0
        for (int m = 3*a*a; m <= bound; m += 4*a) ++counts[m]; // b=a
        for (int b = 1; b < a; ++b) {
            int m = 4*a*a - b*b; // c=a, 0<b<a
            if (m <= bound) ++counts[m];
        }
    }
    return counts;
}

vector<int> divisor_coefficients(const vector<int>& primes) {
    vector<int> b(limit + 1, 1);
    for (int64_t p : primes) {
        for (int64_t k = p; k <= limit; k += p) b[k] *= -2;
        if (p*p > limit) continue;
        for (int64_t k = p*p; k <= limit; k += p*p) b[k] /= -2;
        for (int64_t k = p*p*p; k <= limit; k += p*p*p) b[k] = 0;
    }
    return b;
}

vector<int> divisor_traces(const vector<int>& b, int last_d, int size) {
    vector<int> values(size + 1);
    for (int d = 1; d <= last_d; ++d) {
        if (d % 3 == 0 || !b[d]) continue;
        for (int v = d; v <= size; v += d) values[v] += b[d];
    }
    for (int v = 9; v <= size; v += 9) values[v] = 0;
    return values;
}

void check_terms(const Tables& t, const vector<int>& traces) {
    auto ambiguous = ambiguous_counts();
    vector<bool> squarefree(limit + 1, true);
    for (int p : t.primes) {
        if (p > limit / p) break;
        for (int u = p*p; u <= limit; u += p*p) squarefree[u] = false;
    }
    vector<int> derivative(limit + 1);
    int fundamental = 0, max_ambiguous = 0;
    for (int v = 1; v <= limit; ++v) {
        if (v > 1) {
            int p = t.least[v], rest = v / p;
            derivative[v] = rest + p * derivative[rest];
        }
        int twos = __builtin_ctz(static_cast<unsigned>(v)), odd = v >> twos;
        int sign = (derivative[odd] + twos) % 2 ? -1 : 1;
        assert(sign == t.liouville[v]);
        assert((std::gcd(v, derivative[v]) == 1 ? sign : 0) == t.mu[v]);

        int cycles = 0, vertices = 0, max_cycle = 0;
        for (int rest = v; rest > 1;) {
            int p = t.least[rest], length = 1;
            do { rest /= p; ++length; } while (rest % p == 0);
            ++cycles;
            vertices += length;
            max_cycle = std::max(max_cycle, length);
        }
        int perm_sign = (vertices - cycles) % 2 ? -1 : 1;
        assert(perm_sign == t.liouville[v]);
        assert((max_cycle <= 2 ? perm_sign : 0) == t.mu[v]);

        int k = v % 3 ? v : v / 3; // needed only on the two active branches
        int centered = (1 - 2*int(v % 3 == 0)) * t.mu[v];
        assert(traces[v] == centered);
        assert(traces[v] == (v % 9 ? t.mu[k] : 0));
        int genus_sign = 0;
        if (v % 9 && k % 4 && squarefree[k]) {
            int u = k % 2 ? k : k / 2;
            int m = u % 4 == 3 ? u : 4*u;
            int count = ambiguous[m];
            assert(count > 0 && (count & (count - 1)) == 0);
            genus_sign = (count % 3 == 1 ? 1 : -1);
            if (u % 4 == 3) genus_sign *= -1;
            if (k % 2 == 0) genus_sign *= -1;
            ++fundamental;
            max_ambiguous = std::max(max_ambiguous, count);
        }
        assert(genus_sign == centered);
    }
    std::cout << "integer checks per construction=" << limit
              << " nonzero genus terms=" << fundamental
              << " maximum ambiguous class count on them=" << max_ambiguous << '\n';
}

// On u=3 (mod 8), sign changes of a triple supply a factor eight.
// Over F_2 the square of a unary series doubles its exponents.
void theta_prime_branch(const Tables& t) {
    vector<bool> parity(limit + 1);
    for (int x = 1; 2*x*x < limit; x += 2)
        for (int y = 1; 2*x*x+y*y <= limit; y += 2) {
            int u = 2*x*x+y*y;
            parity[u] = !parity[u];
        }
    int checked = 0, passed = 0, false_without_mask = 0;
    for (int u = 11; u <= limit; u += 8) {
        if (t.mu[u]) {
            assert(parity[u] == (t.least[u] == u));
            ++checked;
            passed += parity[u];
        } else {
            false_without_mask += parity[u];
        }
    }
    std::cout << "theta^3 mod 16: squarefree branch=" << checked
              << " prime hits=" << passed
              << " nonsquarefree hits=" << false_without_mask << '\n';
}

struct Prefix {
    long double sum = 0, peak = 0;
    int first = 0;
    void add(long double x, int n) {
        sum += x;
        if (std::abs(sum) > peak) { peak = std::abs(sum); first = n; }
    }
};

int two_fifths(int n) {
    int d = static_cast<int>(std::pow(n, 0.4));
    auto fifth = [](int64_t x) { return x*x*x*x*x; };
    int64_t square = static_cast<int64_t>(n)*n;
    while (fifth(d+1) <= square) ++d;
    while (fifth(d) > square) --d;
    return d;
}

int main() {
    Tables tables;
    auto b = divisor_coefficients(tables.primes);
    auto traces = divisor_traces(b, limit, limit);
    check_terms(tables, traces);
    theta_prime_branch(tables);
    std::ofstream out("prefixes.csv");
    out << "N,D,Delta_end,E3,y_first,LE3_over_N,short_end,short_peak,long_end,long_peak,local_end_over_N,L_large_prime_slice_over_N\n";
    out << std::setprecision(15);
    for (int nmax : {100, 1000, 10000, 10004, 100000, 100004, 1000000,
                     1000004, 3233230, 9999998, limit}) {
        int d = two_fifths(nmax);
        auto low = divisor_traces(b, d, nmax-1);
        Prefix total, small, large;
        long double local = 0, prime_slice = 0;
        for (int n = 1; n < nmax; ++n) {
            int v = nmax-n;
            long double weight = -0.5L*tables.mangoldt[n];
            total.add(weight*traces[v], n);
            small.add(weight*low[v], n);
            large.add(weight*(traces[v]-low[v]), n);
            if (v % 9) local += weight;
            if (v > nmax/2 && v != 3 && tables.least[v] == v)
                prime_slice += tables.mangoldt[n];
        }
        assert(std::abs(total.sum-small.sum-large.sum) < 1e-7L);
        out << nmax << ',' << d << ',' << total.sum << ',' << total.peak << ','
            << total.first << ',' << std::log(nmax)*total.peak/nmax << ','
            << small.sum << ',' << small.peak << ',' << large.sum << ','
            << large.peak << ',' << local/nmax << ',' << std::log(nmax)*prime_slice/nmax << '\n';
    }
}
