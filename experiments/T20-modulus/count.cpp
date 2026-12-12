#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Count = std::uint64_t;

// Each prime power dividing n contributes one to Omega(n).
std::vector<unsigned char> omega_sieve(int limit) {
    std::vector<unsigned char> omega(limit + 1);
    for (int p = 2; p <= limit; ++p) {
        if (omega[p] != 0) continue;
        for (std::int64_t power = p; power <= limit; power *= p) {
            for (std::int64_t n = power; n <= limit; n += power) ++omega[n];
        }
    }
    return omega;
}

int omega_trial(int n) {
    int total = 0;
    for (int d = 2; d <= n / d; ++d) {
        while (n % d == 0) {
            ++total;
            n /= d;
        }
    }
    return total + (n > 1);
}

struct Peak {
    int k = 0;
    int first = 0;
    void consider(int layer, int a) {
        if (layer >= 2 && layer > k) {
            k = layer;
            first = a;
        }
    }
};

struct Census {
    int n, ell;
    std::vector<Count> distinct, triples;
    Peak family, odd_family, free_prime, odd_prime, any;
};

Census count(int n, const std::vector<unsigned char>& omega) {
    int ell = 2;
    while (omega[ell] != 1 || n % ell == 0) ++ell;
    int levels = 1;
    for (int t = n; t > 1; t /= 2) ++levels;
    Census c{n, ell, std::vector<Count>(levels), std::vector<Count>(levels),
             {}, {}, {}, {}, {}};
    for (int p = 2; p < n; ++p) {
        if (omega[p] != 1) continue;
        int u = n - p;
        int k = omega[u] - 1;
        if (k < 1) continue;
        c.free_prime.consider(k, p);
        if (p != 2) c.odd_prime.consider(k, p);
        if (u % ell != 0) continue;
        ++c.distinct[k];
        do {
            ++c.triples[k];
            u /= ell;
        } while (u % ell == 0);
        c.family.consider(k, p);
        if (p != 2) c.odd_family.consider(k, p);
    }

    // Independent enumeration by (e,m), permitting all e >= 1.
    std::vector<Count> by_power(levels), first_power(levels);
    for (std::int64_t q = ell, e = 1; q <= n - 2; q *= ell, ++e) {
        for (int m = 1; q * m <= n - 2; ++m) {
            if (omega[n - q * m] != 1) continue;
            int k = static_cast<int>(e) + omega[m] - 1;
            if (k < 1) continue;
            ++by_power[k];
            if (e == 1) ++first_power[k];
        }
    }
    if (c.distinct != first_power || c.triples != by_power)
        throw std::logic_error("prime and quotient enumerations disagree");

    std::vector<std::vector<int>> gcd_table(levels, std::vector<int>(levels));
    for (int i = 0; i < levels; ++i)
        for (int j = 0; j < levels; ++j) gcd_table[i][j] = std::gcd(i, j);
    for (int a = 2; a <= n / 2; ++a) {
        int i = omega[a] - 1, j = omega[n - a] - 1;
        c.any.consider(gcd_table[i][j], a);  // gcd(0,0)=0 omits prime pairs
    }
    return c;
}

int main(int argc, char** argv) {
    std::vector<int> targets{1000000, 3145728, 3145730, 9699690, 15728640, 100000000};
    if (argc > 1) {
        targets.clear();
        for (int i = 1; i < argc; ++i) {
            int n = std::stoi(argv[i]);
            if (n < 6 || n > 100000000 || n % 2 != 0)
                throw std::invalid_argument("expected an even integer from 6 to 100000000");
            targets.push_back(n);
        }
    }
    auto omega = omega_sieve(*std::max_element(targets.begin(), targets.end()));
    for (int n = 1; n < static_cast<int>(omega.size()) && n <= 10000; ++n)
        if (omega[n] != omega_trial(n)) throw std::logic_error("trial division disagrees");
    std::vector<Census> rows;
    for (int n : targets) rows.push_back(count(n, omega));
    std::cout << "| N | ℓ | log₃ N | 指定 ℓ，奇素端 | 指定 ℓ，全素端 | 任意奇素端 | 任意素端 | 全部非双素 |\n"
                 "|---:|---:|---:|---:|---:|---:|---:|---:|\n";
    int last = 0;
    for (const auto& c : rows) {
        last = std::max(last, c.family.k);
        std::cout << "| " << c.n << " | " << c.ell << " | " << std::fixed
                  << std::setprecision(3) << std::log(c.n) / std::log(3.0) << " | "
                  << c.odd_family.k << " | " << c.family.k << " | " << c.odd_prime.k
                  << " | " << c.free_prime.k << " | " << c.any.k << " |\n";
    }
    std::cout << "\n| k |";
    for (const auto& c : rows) std::cout << ' ' << c.n << " |";
    std::cout << "\n|---:|";
    for (std::size_t i = 0; i < rows.size(); ++i) std::cout << "---:|";
    std::cout << '\n';
    for (int k = 1; k <= std::max(1, last); ++k) {
        std::cout << "| " << k << " |";
        for (const auto& c : rows) {
            if (k >= static_cast<int>(c.distinct.size()) || !c.distinct[k]) std::cout << " 0 |";
            else std::cout << ' ' << c.distinct[k] << " / " << c.triples[k] << " |";
        }
        std::cout << '\n';
    }
    std::cout << "\n| N | 指定 ℓ 最末层的 p | 指定 ℓ 最末奇素端 p | 全部非双素最末层的一对 (a,b) |\n"
                 "|---:|---:|---:|---:|\n";
    for (const auto& c : rows) {
        std::cout << "| " << c.n << " | " << c.family.first << " | " << c.odd_family.first << " | ";
        if (c.any.k) std::cout << '(' << c.any.first << ',' << c.n - c.any.first << ')';
        else std::cout << "—";
        std::cout << " |\n";
    }
}
