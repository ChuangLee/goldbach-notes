// C0 scaled by 2^|S|. Only the all-zero path needs exponential search.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <vector>

int main() {
    std::ios::sync_with_stdio(false);
    unsigned n;
    while (std::cin >> n) {
        if (n==0 || n>23) return 2;
        const unsigned all=(1u<<n)-1;
        unsigned edge[23]{};
        for (unsigned v=0;v<n;++v)
            if (!(std::cin >> edge[v]) || edge[v]>all || ((edge[v]>>v)&1)) return 3;
        for (unsigned v=0;v<n;++v)
            for (unsigned w=0;w<v;++w)
                if (((edge[v]>>w)&1)!=((edge[w]>>v)&1)) return 4;
        // 23 * 2^23 < 2^32.
        std::vector<std::uint32_t> dp(all+1,0);
        std::vector<unsigned char> choice(all+1,0);
        for (unsigned s=1;s<=all;++s) {
            const unsigned first=__builtin_ctz(s);
            choice[s]=first;
            if (!dp[s&(s-1)] && !(edge[first]&s)) continue; // independent
            const unsigned mass=1u<<__builtin_popcount(s);
            unsigned best=std::numeric_limits<unsigned>::max();
            for (unsigned t=s;t;t&=t-1) {
                const unsigned v=__builtin_ctz(t), a=__builtin_popcount(s&edge[v]);
                const unsigned loss=dp[s^(1u<<v)]+(a?mass+(2u<<a)-4-2*a:0);
                if (loss<best) {
                    best=loss;
                    choice[s]=v;
                }
            }
            dp[s]=mass+best;
        }
        std::cout << dp[all];
        for (unsigned s=all;s;s^=1u<<choice[s]) std::cout << ' ' << (unsigned)choice[s];
        std::cout << '\n';
    }
    return std::cin.eof()?0:1;
}
