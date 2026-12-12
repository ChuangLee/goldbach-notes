// Exact support of A_m + A_m. Compile with a C++17 compiler.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Byte = std::uint8_t;

std::vector<Byte> factor_counts(int limit) {
    std::vector<Byte> omega(limit + 1);
    std::vector<int> primes;
    for (int n = 2; n <= limit; ++n) {
        if (omega[n] == 0) {
            primes.push_back(n);
            omega[n] = 1;
        }
        for (int p : primes) {
            const auto multiple = static_cast<std::int64_t>(p) * n;
            if (multiple > limit) break;
            omega[multiple] = omega[n] + 1;
            if (n % p == 0) break;
        }
    }
    return omega;
}

struct Counts {
    int total[2]{};
    int largest[2]{};
    std::uint64_t sum[2]{};
    void add(int n) {
        const int parity = n % 2;
        ++total[parity];
        largest[parity] = n;
        sum[parity] += n;
    }
};

void scan(const std::vector<Byte>& omega, int m) {
    const int limit = static_cast<int>(omega.size()) - 1;
    std::vector<Byte> member(limit + 1);
    std::vector<int> members, even_members;
    for (int a = 2; a <= limit; ++a) {
        if (omega[a] % m != 1) continue;
        member[a] = 1;
        members.push_back(a);
        if (a % 2 == 0) even_members.push_back(a);
    }
    Counts exceptions;
    for (int n = 2; n <= limit; ++n) {
        // For odd n use its unique even summand, on either side of n/2.
        const bool odd = n % 2;
        const auto& candidates = odd ? even_members : members;
        const int last = odd ? n - 2 : n / 2;
        bool represented = false;
        for (int a : candidates) {
            if (a > last) break;
            if (member[n - a]) {
                represented = true;
                break;
            }
        }
        if (!represented) {
            exceptions.add(n);
            if (m == 3) std::cerr << "m=3 missing " << n << '\n';
        }
        if (n == 200000 || n == limit) {
            std::cout << m << ' ' << n;
            for (int parity : {0, 1})
                std::cout << ' ' << exceptions.total[parity] << ' '
                          << exceptions.largest[parity] << ' ' << exceptions.sum[parity];
            std::cout << std::endl;
        }
    }
}

// Find all primes missing any diagonal colour. R1 then tests every multiple
// of a full prime, including multiples far above the sieve limit.
void prime_diagonals(std::vector<Byte>& omega) {
    const int limit = static_cast<int>(omega.size()) - 1;
    // Keep primality in the high bit before reducing counts modulo three.
    for (auto& value : omega)
        value = static_cast<Byte>((value == 1 ? 0x80 : 0) | (value % 3));
    int tested = 0, incomplete = 0;
    for (int p = 5; p <= limit; p += 2) {
        if (!(omega[p] & 0x80)) continue;
        ++tested;
        int mask = 0;
        for (int a = 1; a <= p / 2 && mask != 7; ++a) {
            const int r = omega[a] & 3;
            if (r == (omega[p - a] & 3)) mask |= 1 << r;
        }
        if (mask != 7) {
            std::cout << "incomplete " << p << " mask " << mask << '\n';
            ++incomplete;
        }
    }
    std::cout << "limit " << limit << " primes_gt_3 " << tested
              << " incomplete " << incomplete << '\n';
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "usage: ladder LIMIT MODULUS [MODULUS ...] | LIMIT --prime-diagonals\n";
        return 2;
    }
    const int limit = std::stoi(argv[1]);
    if (limit < 2 || limit > 1000000000) throw std::invalid_argument("LIMIT");
    auto omega = factor_counts(limit);
    if (argc == 3 && std::string(argv[2]) == "--prime-diagonals") {
        prime_diagonals(omega);
        return 0;
    }
    std::cout << "m limit even_count even_max even_sum odd_count odd_max odd_sum\n";
    for (int i = 2; i < argc; ++i) {
        const int m = std::stoi(argv[i]);
        if (m < 2) throw std::invalid_argument("modulus");
        scan(omega, m);
    }
}
