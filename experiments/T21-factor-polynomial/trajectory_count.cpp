// Input: maximum N on argv, then rows of N, integer-control flag, and eight cutoffs.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Counts = std::array<std::array<std::uint32_t, 16>, 8>;

class Factors {
    // Every odd composite <= 10^8 has a prime divisor <= 10^4.
    std::vector<std::uint16_t> first;
public:
    explicit Factors(int limit) : first(limit / 2 + 1) {
        for (int p = 3; p * p <= limit; p += 2) {
            if (first[p / 2]) continue;
            for (int n = p * p; n <= limit; n += 2 * p)
                if (!first[n / 2]) first[n / 2] = p;
        }
    }
    bool prime(int n) const {
        return n == 2 || (n >= 3 && n % 2 && !first[n / 2]);
    }
    void add(int n, const std::array<int, 8>& z, Counts& all, Counts* even) const {
        std::array<int, 16> factors{};
        int distinct = 0, multiplicity = 0;
        while (n > 1) {
            int p = n % 2 ? first[n / 2] : 2;
            if (p == 0) p = n;
            factors[distinct++] = p;
            do {
                n /= p;
                ++multiplicity;
            } while (n % p == 0);
        }
        int k = 0;
        for (unsigned j = 0; j < z.size(); ++j) {
            while (k < distinct && factors[k] <= z[j]) ++k;
            ++all[j][k];
            if (even && multiplicity % 2 == 0) ++(*even)[j][k];
        }
    }
};

void emit(int n, const char* world, const Counts& rows) {
    for (unsigned i = 0; i < rows.size(); ++i) {
        std::cout << n << ' ' << world << ' ' << i;
        for (auto c : rows[i]) std::cout << ' ' << c;
        std::cout << '\n';
    }
}

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    int limit = std::stoi(argv[1]);
    if (limit < 4 || limit > 100000000) return 1;
    Factors factors(limit);
    int n, control;
    while (std::cin >> n >> control) {
        std::array<int, 8> z{};
        for (auto& cutoff : z) if (!(std::cin >> cutoff)) return 1;
        if (n < 4 || n > limit || !std::is_sorted(z.begin(), z.end())) return 1;
        Counts reflected{}, even{}, integers{};
        for (int p = 2; p <= n - 2; ++p)
            if (factors.prime(p)) factors.add(n - p, z, reflected, &even);
        emit(n, "true", reflected);
        emit(n, "even_Omega", even);
        if (control) {
            for (int m = 1; m <= n; ++m) factors.add(m, z, integers, nullptr);
            emit(n, "integers", integers);
        }
    }
}
