#include <stdint.h>
#include <stdlib.h>

/* Bit k records representation as a norm in Z[i], Z[sqrt(-2)], Z[zeta_3]. */
int t8_sieve(int limit, int8_t *lambda, int8_t *mu, int32_t *deriv,
             uint8_t *norm) {
    int *least = calloc((size_t)limit + 1, sizeof(*least));
    if (!least) return 1;
    for (int p = 2; p <= limit / p; ++p) {
        if (least[p]) continue;
        for (int v = p * p; v <= limit; v += p)
            if (!least[v]) least[v] = p;
    }
    lambda[1] = mu[1] = 1;
    norm[1] = 7;
    for (int n = 2; n <= limit; ++n) {
        int p = least[n] ? least[n] : n;
        int u = n / p;
        int repeated = u % p == 0;
        lambda[n] = -lambda[u];
        mu[n] = repeated ? 0 : -mu[u];
        deriv[n] = p * deriv[u] + u;
        int inert = (p % 4 == 3)
                  | ((p % 8 == 5 || p % 8 == 7) << 1)
                  | ((p % 3 == 2) << 2);
        norm[n] = (norm[u] & ~inert) | (repeated ? (norm[u / p] & inert) : 0);
    }
    free(least);
    return 0;
}
