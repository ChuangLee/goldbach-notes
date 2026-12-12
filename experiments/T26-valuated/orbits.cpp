// Affine orbits of subsets, including the empty set, up to complementation.
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>

int main(int argc, char **argv) {
    if (argc != 2) return 1;
    const int n = std::atoi(argv[1]);
    if (n < 2 || n > 27) return 1;
    const uint32_t limit = 1u << n;
    const uint32_t full = limit - 1;
    std::vector<bool> seen(limit);
    std::cout << "k\tmask\tsize\n";
    for (uint32_t mask = 0; mask < limit; ++mask) {
        if (seen[mask]) continue;
        const int k = std::popcount(mask);
        if (k > n / 2) continue;
        int size = 0;
        for (int unit = 1; unit < n; ++unit) {
            if (std::gcd(n, unit) != 1) continue;
            uint32_t image = 0;
            for (uint32_t rest = mask; rest; rest &= rest - 1) {
                image |= 1u << (std::countr_zero(rest) * unit % n);
            }
            for (int shift = 0; shift < n; ++shift) {
                if (!seen[image]) {
                    seen[image] = true;
                    ++size;
                }
                image = ((image << 1) & full) | (image >> (n - 1));
            }
        }
        std::cout << k << '\t' << mask << '\t' << size << '\n';
    }
}
