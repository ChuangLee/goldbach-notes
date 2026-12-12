#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

// 2013265921 = 15 * 2^27 + 1. Transform coefficients fit in this field.
#define MOD 2013265921u
static inline uint32_t mul(uint32_t a, uint32_t b) {
    return (uint64_t)a * b % MOD;
}
static inline uint32_t add(uint32_t a, uint32_t b) {
    uint32_t s = a + b;
    return s >= MOD ? s - MOD : s;
}
static inline uint32_t sub(uint32_t a, uint32_t b) {
    return a >= b ? a - b : a + MOD - b;
}
static uint32_t power(uint32_t a, uint32_t n) {
    uint32_t v = 1;
    while (n) {
        if (n & 1) v = mul(v, a);
        a = mul(a, a);
        n >>= 1;
    }
    return v;
}
static void transform(uint32_t *a, const uint32_t *roots, int len, int inverse) {
    // Forward DIF and reverse-stage DIT share the bit-reversed frequency order.
    // Two positive-sign transforms give len times a reversed cyclic sequence.
    for (int h = inverse ? 1 : len / 2; 0 < h && h < len;
         h = inverse ? 2 * h : h / 2) {
        int chunk = h < 4096 ? h : 4096;
        #pragma omp parallel for schedule(static)
        for (int start = 0; start < len / 2; start += chunk) {
            int j = start % h, pos = 2 * (start - j) + j;
            for (int t = 0; t < chunk; ++t) {
                uint32_t lo = a[pos+t], hi = a[pos+h+t], w = roots[h+j+t];
                if (inverse) {
                    hi = mul(hi, w);
                    a[pos+t] = add(lo, hi);
                    a[pos+h+t] = sub(lo, hi);
                } else {
                    a[pos+t] = add(lo, hi);
                    a[pos+h+t] = mul(sub(lo, hi), w);
                }
            }
        }
    }
}
static int verify(const uint32_t *r, int limit) {
    // Independent trial division, then enumerate unordered pairs with weights 1 or 2.
    int *primes = calloc(limit + 1, sizeof(int));
    uint32_t *ref = calloc(limit / 2 + 1, sizeof(uint32_t));
    if (!primes || !ref) exit(3);
    int size = 0;
    for (int v = 2; v <= limit; v++) {
        int d = 2;
        while (d*d <= v && v%d) ++d;
        if (d*d > v) primes[size++] = v;
    }
    for (int i = 0; i < size; i++)
        for (int j = i; j < size; j++) {
            int s = primes[i] + primes[j];
            if (s > limit) break;
            if (!(s & 1)) ref[s/2] += i == j ? 1 : 2;
        }
    int errors = 0;
    for (int i = 1; i <= limit/2; i++) errors += r[i] != ref[i];
    printf("verify_limit=%d verified_evens=%d mismatches=%d\n", limit, limit/2, errors);
    free(primes); free(ref);
    return errors;
}
int main(int argc, char **argv) {
    int X = argc > 1 ? atoi(argv[1]) : 100000000;
    if (X < 6 || (X & 1) || X > 100000000) return 2;
    int m = X/2, len = 1;
    while (len < 2*m-1) len *= 2;
    uint32_t *a = calloc(len, sizeof(*a)), *roots = malloc((size_t)len*sizeof(*roots));
    if (!a || !roots) return 3;
    for (int i = 1; i < m; ++i) a[i] = 1; // i represents 2i+1
    for (int p = 3; p*p <= X; p += 2)
        if (a[p/2])
            for (int i = p*p/2; i < m; i += p) a[i] = 0;
    int prime_count = 1;
    for (int i = 0; i < m; ++i) prime_count += a[i];
    uint32_t w = power(31, (MOD-1)/len);
    if (power(w, len/2) != MOD-1 || power(w, len) != 1) return 4;
    roots[len/2] = 1;
    for (int i = len/2+1; i < len; ++i) roots[i] = mul(roots[i-1], w);
    for (int h = len/4; h; h /= 2)
        for (int j = 0; j < h; ++j) roots[h+j] = roots[2*(h+j)];
    transform(a, roots, len, 0);
    #pragma omp parallel for
    for (int i = 0; i < len; ++i) a[i] = mul(a[i], a[i]);
    transform(a, roots, len, 1);
    free(roots);
    uint32_t *r = calloc(m+1, sizeof(*r));
    if (!r) return 3;
    uint32_t norm = power(len, MOD-2);
    int nonpositive = 0;
    for (int n = 1; n <= m; ++n) {
        int freq = (len - (n-1)) % len;
        r[n] = mul(a[freq], norm) + (n == 2);
        if (n >= 2 && !r[n]) ++nonpositive;
        if (r[n] > (uint32_t)prime_count) return 5;
    }
    free(a);
    printf("X=%d len=%d pi=%d zero_counts_N_ge_4=%d threads=%d\n",
           X, len, prime_count, nonpositive, omp_get_max_threads());
    if (verify(r, X < 100000 ? X : 100000)) return 6;
    FILE *f = fopen("counts.u32", "wb");
    if (!f || fwrite(r, sizeof(*r), m+1, f) != (size_t)m+1 || fclose(f)) return 7;
    free(r);
    return 0;
}
