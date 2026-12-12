// Process cutoffs in order, updating the number of distinct prime divisors once.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

struct Query { int n, z, index; };

int main() {
    std::vector<Query> queries;
    Query query{};
    int limit = 0;
    while (std::cin >> query.n >> query.z >> query.index) {
        if (query.z < 2 || query.z > query.n || query.n > 100000000) return 1;
        queries.push_back(query);
        limit = std::max(limit, query.n);
    }
    std::sort(queries.begin(), queries.end(),
              [](Query a, Query b) { return a.z < b.z; });
    std::vector<bool> composite(limit + 1);
    std::vector<int> primes;
    for (int p = 2; p <= limit; ++p) {
        if (composite[p]) continue;
        primes.push_back(p);
        if (p <= limit / p)
            for (int i = p*p; i <= limit; i += p) composite[i] = true;
    }
    std::vector<std::uint8_t> omega(limit + 1);
    std::size_t next = 0;
    for (const Query& q : queries) {
        while (next < primes.size() && primes[next] <= q.z) {
            int p = primes[next++];
            for (int i = p; i <= limit; i += p) ++omega[i];
        }
        // 2*3*5*7*11*13*17*19*23 > 10^8, so indices 0..8 suffice.
        std::array<int, 9> ints{}, reflected{};
        for (int m = 1; m <= q.n; ++m) ++ints[omega[m]];
        for (int p : primes) {
            if (p > q.n - 2) break;
            ++reflected[omega[q.n-p]];
        }
        std::cout << q.n << " true " << q.index;
        for (int c : reflected) std::cout << ' ' << c;
        std::cout << '\n' << q.n << " integers " << q.index;
        for (int c : ints) std::cout << ' ' << c;
        std::cout << '\n';
    }
}
