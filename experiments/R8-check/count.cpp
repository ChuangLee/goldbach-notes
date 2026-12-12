#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <vector>

struct Query {
    int n, z;
    bool integers;
};

using Histogram = std::array<int, std::numeric_limits<unsigned int>::digits>;

void emit(const Query& query, const char* sample, const Histogram& histogram) {
    int size = histogram.size();
    while (size > 0 && histogram[size - 1] == 0) --size;
    std::cout << query.n << ' ' << query.z << ' ' << sample;
    for (int j = 0; j < size; ++j) std::cout << ' ' << histogram[j];
    std::cout << '\n';
}

int main() {
    std::vector<Query> queries;
    Query query{};
    int limit = 0;
    while (std::cin >> query.n >> query.z >> query.integers) {
        queries.push_back(query);
        limit = std::max(limit, query.n);
    }
    std::sort(queries.begin(), queries.end(),
              [](const Query& a, const Query& b) { return a.z < b.z; });

    std::vector<int> primes;
    std::vector<std::uint8_t> parity(limit + 1);
    {
        // Any prime divisor suffices in Omega(n) = 1 + Omega(n/p).
        std::vector<std::uint16_t> divisor(limit + 1);
        for (int p = 2; p <= limit / p; ++p) {
            if (divisor[p]) continue;
            for (int n = p * p; n <= limit; n += p) divisor[n] = p;
        }
        for (int n = 2; n <= limit; ++n) {
            if (divisor[n]) {
                parity[n] = 1 ^ parity[n / divisor[n]];
            } else {
                primes.push_back(n);
                parity[n] = 1;
            }
        }
    }

    std::vector<std::uint8_t> omega(limit + 1);
    auto active = primes.begin();
    for (const Query& q : queries) {
        while (active != primes.end() && *active <= q.z) {
            const int p = *active++;
            for (int n = p; n <= limit; n += p) ++omega[n];
        }
        Histogram reflected{}, even{};
        for (auto it = primes.begin(); it != primes.end() && *it <= q.n - 2; ++it) {
            const int n = q.n - *it;
            ++reflected[omega[n]];
            if (parity[n] == 0) ++even[omega[n]];
        }
        emit(q, "true", reflected);
        emit(q, "even_Omega", even);
        if (q.integers) {
            Histogram integers{};
            for (int n = 1; n <= q.n; ++n) ++integers[omega[n]];
            emit(q, "integers", integers);
        }
    }
}
