// The preregistered windows, statistics and predictions are in predictions.gp.
// Run each mode through tools/run-limited.sh. The two large arrays live in separate runs.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int tau_limit = 7 * 400000;
constexpr int ellipse_limit = 9 * 1600000;
constexpr int radix_bits = 192;
constexpr int words_per_digit = 3;
const long double area = std::acos(-1.0L) / std::sqrt(5.0L);

void check(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

std::vector<mpz_class> small_tau(int limit) {
    std::vector<int> sigma(limit + 1);
    for (int d = 1; d <= limit; ++d)
        for (int n = d; n <= limit; n += d) sigma[n] += d;
    std::vector<mpz_class> tau(limit + 1);
    tau[1] = 1;
    for (int n = 2; n <= limit; ++n) {
        mpz_class convolution = 0;
        for (int j = 1; j < n; ++j) convolution += sigma[j] * tau[n-j];
        tau[n] = -24 * convolution / (n-1);
    }
    return tau;
}

// Jacobi's identity gives Delta(q) = q J(q)^8,
// J(q) = sum_j (-1)^j (2j+1) q^(j(j+1)/2). Use Kronecker substitution
// modulo B^limit, B = 2^192. Deligne bounds |tau(n)| <= 2 n^6 < B/4 here.
std::vector<double> tau_partial_sums() {
    const mp_bitcnt_t modulus_bits = static_cast<mp_bitcnt_t>(radix_bits) * tau_limit;
    std::vector<std::uint64_t> digits(static_cast<std::size_t>(words_per_digit) * tau_limit);
    int triangular_index = 0, triangular_power = 0, borrow = 0;
    for (int exponent = 0; exponent < tau_limit; ++exponent) {
        int coefficient = -borrow;
        if (exponent == triangular_power) {
            const int magnitude = 2 * triangular_index + 1;
            coefficient += triangular_index % 2 ? -magnitude : magnitude;
            triangular_power += ++triangular_index;
        }
        std::uint64_t* digit = digits.data() + words_per_digit * exponent;
        borrow = coefficient < 0;
        digit[0] = static_cast<std::uint64_t>(coefficient);
        digit[1] = digit[2] = borrow ? UINT64_MAX : 0;
    }
    {
        mpz_class packed;
        mpz_import(packed.get_mpz_t(), digits.size(), -1, sizeof(digits[0]), 0, 0, digits.data());
        for (int step = 0; step < 3; ++step) {
            mpz_mul(packed.get_mpz_t(), packed.get_mpz_t(), packed.get_mpz_t());
            mpz_fdiv_r_2exp(packed.get_mpz_t(), packed.get_mpz_t(), modulus_bits);
        }
        std::fill(digits.begin(), digits.end(), 0);
        std::size_t count = 0;
        mpz_export(digits.data(), &count, -1, sizeof(digits[0]), 0, 0, packed.get_mpz_t());
    }
    const auto reference = small_tau(64);
    const std::array<int, 5> odd_checks{251, 30001, 100003, 399983, 799999};
    std::map<int, mpz_class> snapshots;
    for (int n : odd_checks) { snapshots[n] = 0; snapshots[2*n] = 0; }
    auto next = snapshots.begin();
    const mpz_class radix = mpz_class(1) << radix_bits;
    mpz_class coefficient, sum;
    std::vector<double> sums(tau_limit + 1);
    borrow = 0;
    for (int n = 1; n <= tau_limit; ++n) {
        const auto* digit = digits.data() + words_per_digit * (n-1);
        mpz_import(coefficient.get_mpz_t(), words_per_digit, -1, sizeof(digits[0]), 0, 0, digit);
        coefficient += borrow;
        borrow = static_cast<int>(digit[2] >> 63);
        if (borrow) coefficient -= radix;
        if (n < static_cast<int>(reference.size()))
            check(coefficient == reference[n], "small tau recurrence failed");
        if (next != snapshots.end() && n == next->first) {
            next->second = coefficient;
            ++next;
        }
        sum += coefficient;
        sums[n] = sum.get_d();  // the exact integer prefix is rounded only here
    }
    for (int n : odd_checks)
        check(snapshots.at(2*n) == -24 * snapshots.at(n), "large tau Hecke check failed");
    return sums;
}

std::uint32_t count_by_rows(int radius_squared) {
    std::uint32_t total = 0;
    for (int y = 0; 5*y*y <= radius_squared; ++y) {
        const int room = radius_squared - 5*y*y;
        int width = static_cast<int>(std::sqrt(room));
        while ((width+1)*(width+1) <= room) ++width;
        while (width*width > room) --width;
        total += (y ? 2 : 1) * (2*width + 1);
    }
    return total;
}

std::vector<std::uint32_t> ellipse_counts() {
    std::vector<std::uint32_t> counts(ellipse_limit + 1);
    for (int y = 0; 5*y*y <= ellipse_limit; ++y) {
        const int offset = 5*y*y;
        for (int x = 0; x*x + offset <= ellipse_limit; ++x)
            counts[x*x + offset] += (x ? 2 : 1) * (y ? 2 : 1);
    }
    for (int n = 1; n <= ellipse_limit; ++n) counts[n] += counts[n-1];
    for (int n : {0, 1, 5, 37, 100003, 399983, 6400001, ellipse_limit})
        check(counts[n] == count_by_rows(n), "ellipse row count failed");
    return counts;
}

// Split at every jump of E(x) or E(kx). On each open interval apply
// two-point Gauss-Legendre; the argument remains continuous inside the cell.
template<class Integrand>
long double integrate(int lo, int hi, int k, Integrand value) {
    const long double half_width = 0.5L / k;
    const long double offset = half_width / std::sqrt(3.0L);
    long double integral = 0;
    for (int n = lo; n < hi; ++n) {
        for (int j = 0; j < k; ++j) {
            const long double mid = n + (2*j + 1) * half_width;
            const int index = k*n + j;
            integral += value(mid-offset, n, index) + value(mid+offset, n, index);
        }
    }
    return half_width * integral;
}

long double tau_integral(const std::vector<double>& sums, int lo, int hi, int k) {
    auto integrand = [&](long double x, int n, int index) {
        const long double inverse = 1 / x;
        const long double cube = inverse * inverse * inverse;
        const long double sixth = cube * cube;
        return static_cast<long double>(sums[n]) * sums[index] * sixth * sixth;
    };
    return std::pow(static_cast<long double>(k), -5.75L) * integrate(lo, hi, k, integrand);
}

long double ellipse_integral(const std::vector<std::uint32_t>& counts, int lo, int hi, int k) {
    auto integrand = [&](long double x, int n, int index) {
        return (counts[n] - area*x) * (counts[index] - area*k*x) / x;
    };
    return std::pow(static_cast<long double>(k), -0.25L) * integrate(lo, hi, k, integrand);
}

template<class Sample, class Integral>
void report(const Sample& sample, int lo, int hi, const std::vector<int>& scales, Integral integral) {
    const long double denominator = integral(sample, lo, hi, 1);
    check(denominator > 0, "zero second moment");
    std::printf("[%d,%d] M2=%.10Lf\n", lo, hi, denominator/(2*(std::sqrt(hi)-std::sqrt(lo))));
    for (int k : scales) {
        const long double covariance = integral(sample, lo, hi, k);
        std::printf("  k=%d f=%+.10Lf\n", k, covariance/denominator);
    }
}
}  // namespace

int main(int argc, char** argv) {
    try {
        const std::string mode = argc == 2 ? argv[1] : "";
        if (mode == "tau") {
            const auto sums = tau_partial_sums();
            for (int lo : {25000, 100000})
                report(sums, lo, 4*lo, {2,3,5,7}, tau_integral);
        } else if (mode == "ellipse") {
            const auto counts = ellipse_counts();
            for (int lo : {100000, 400000})
                report(counts, lo, 4*lo, {2,3,5,6,9}, ellipse_integral);
        } else {
            throw std::runtime_error("usage: measure tau | measure ellipse");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
