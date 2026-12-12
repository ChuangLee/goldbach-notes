/* For one even N, enumerate all divisors of N-p and N-p^k up to Q.
   A range-minimum/maximum table on the unrestricted prefix sums also gives
   the maximum of each centered column over every integer prefix. */
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

enum { BLOCK = 32, MAX_FACTORS = 32 };

typedef struct { int prime[MAX_FACTORS], exp[MAX_FACTORS], count, mu; } Factors;
typedef struct { int value, prime; } Power;
typedef struct { int prime_sum; double lambda_sum; } Prefix;
typedef struct { int pmin, pmax; double wmin, wmax; } Bounds;
typedef struct {
    int phi, squarefree, prime_count, active_primes, prime_sum, last_index;
    int64_t max_prime_numerator;
    double lambda_mass, lambda_sum, max_lambda;
} Column;

static uint16_t *odd_spf;
static Power *powers;
static int power_count;
static Prefix *prefix;
static int prefix_size, prefix_cap;
static Bounds **block_table;
static int block_levels;

static void *allocate(size_t count, size_t width) {
    void *result = calloc(count, width);
    if (!result) { fputs("allocation failed\n", stderr); exit(1); }
    return result;
}

static int is_prime(int n) {
    return n == 2 || (n > 1 && (n & 1) && odd_spf[n / 2] == 0);
}

static int compare_powers(const void *pa, const void *pb) {
    const Power *a = pa, *b = pb;
    return (a->value > b->value) - (a->value < b->value);
}

static void build_sieve(int n) {
    odd_spf = allocate((size_t)n / 2 + 1, sizeof(*odd_spf));
    for (int p = 3; p <= n / p; p += 2) {
        if (odd_spf[p / 2]) continue;
        for (int64_t j = (int64_t)p * p; j <= n; j += 2 * p)
            if (!odd_spf[j / 2]) odd_spf[j / 2] = (uint16_t)p;
    }
    int capacity = ((int)sqrt(n) + 1) * 32;
    powers = allocate((size_t)capacity, sizeof(*powers));
    for (int p = 2; p <= (n - 1) / p; ++p) {
        if (!is_prime(p)) continue;
        for (int64_t v = (int64_t)p * p; v < n; v *= p)
            powers[power_count++] = (Power){(int)v, p};
    }
    qsort(powers, power_count, sizeof(*powers), compare_powers);
}

static Factors factor(int n) {
    Factors f = {.mu = 1};
    while (n > 1) {
        int p = (n & 1) ? odd_spf[n / 2] : 2;
        if (!p) p = n;
        int e = 0;
        do { n /= p; ++e; } while (n % p == 0);
        f.prime[f.count] = p;
        f.exp[f.count++] = e;
        f.mu = (e == 1) ? -f.mu : 0;
    }
    return f;
}

static int divisors(const Factors *f, int qmax, int *d) {
    int count = 1;
    d[0] = 1;
    for (int i = 0; i < f->count; ++i) {
        int initial = count, mult = 1, p = f->prime[i];
        for (int k = 0; k < f->exp[i] && mult <= qmax / p; ++k) {
            mult *= p;
            int lim = qmax / mult;
            for (int j = 0; j < initial; ++j)
                if (d[j] <= lim) d[count++] = d[j] * mult;
        }
    }
    return count;
}

/* Return the base prime when Lambda(t) is nonzero. */
static int event_base(int t, int *power_index) {
    if (*power_index < power_count && powers[*power_index].value == t)
        return powers[(*power_index)++].prime;
    return is_prime(t) ? t : 0;
}

static void append_prefix(Prefix v) {
    if (prefix_size == prefix_cap) {
        prefix_cap = prefix_cap ? prefix_cap * 2 : 4096;
        Prefix *larger = realloc(prefix, (size_t)prefix_cap * sizeof(*prefix));
        if (!larger) { fputs("prefix allocation failed\n", stderr); exit(1); }
        prefix = larger;
    }
    prefix[prefix_size++] = v;
}

static Bounds point(Prefix x) {
    return (Bounds){x.prime_sum, x.prime_sum, x.lambda_sum, x.lambda_sum};
}

static Bounds combine(Bounds a, Bounds b) {
    if (b.pmin < a.pmin) a.pmin = b.pmin;
    if (b.pmax > a.pmax) a.pmax = b.pmax;
    if (b.wmin < a.wmin) a.wmin = b.wmin;
    if (b.wmax > a.wmax) a.wmax = b.wmax;
    return a;
}

static Bounds scan_range(int start, int end) {
    Bounds b = point(prefix[start]);
    for (int j = start + 1; j <= end; ++j) b = combine(b, point(prefix[j]));
    return b;
}

static void build_prefix_table(int n) {
    Prefix v = {0, 0.0};
    append_prefix(v);
    int power_index = 0;
    for (int t = 2; t < n; ++t) {
        int base = event_base(t, &power_index);
        if (!base) continue;
        int mu = factor(n - t).mu;
        if (!mu) continue;
        if (base == t) v.prime_sum += mu;
        v.lambda_sum += mu * log(base);
        append_prefix(v);
    }
    int blocks = (prefix_size + BLOCK - 1) / BLOCK;
    for (int length = 1; length <= blocks; length *= 2) ++block_levels;
    block_table = allocate(block_levels, sizeof(*block_table));
    for (int level = 0, length = 1; level < block_levels; ++level, length *= 2) {
        int entries = blocks - length + 1;
        block_table[level] = allocate(entries, sizeof(**block_table));
        for (int j = 0; j < entries; ++j) {
            if (level) {
                block_table[level][j] = combine(block_table[level-1][j],
                                               block_table[level-1][j + length/2]);
            } else {
                int end = (j + 1) * BLOCK - 1;
                if (end >= prefix_size) end = prefix_size - 1;
                block_table[0][j] = scan_range(j * BLOCK, end);
            }
        }
    }
}

static Bounds range_bounds(int start, int end) {
    int first_full = (start + BLOCK - 1) / BLOCK;
    int after_full = (end + 1) / BLOCK;
    int count = after_full - first_full;
    if (count < 1) return scan_range(start, end);
    int level = 0;
    while ((1 << (level + 1)) <= count) ++level;
    Bounds b = combine(block_table[level][first_full],
                       block_table[level][after_full - (1 << level)]);
    if (start < first_full * BLOCK) b = combine(b, scan_range(start, first_full * BLOCK-1));
    if (after_full * BLOCK <= end) b = combine(b, scan_range(after_full * BLOCK, end));
    return b;
}

static void update_max(Column *c, int end) {
    Bounds b = range_bounds(c->last_index, end);
    int64_t v = (int64_t)c->prime_sum * c->phi;
    int64_t d1 = llabs(v - b.pmin), d2 = llabs(v - b.pmax);
    if (d1 > c->max_prime_numerator) c->max_prime_numerator = d1;
    if (d2 > c->max_prime_numerator) c->max_prime_numerator = d2;
    double max_diff = fmax(fabs(c->lambda_sum - b.wmin / c->phi),
                           fabs(c->lambda_sum - b.wmax / c->phi));
    if (max_diff > c->max_lambda) c->max_lambda = max_diff;
}

static int gcd_int(int a, int b) {
    while (b) { int r = a % b; a = b; b = r; }
    return a;
}

int main(int argc, char **argv) {
    if (argc != 3) { fputs("usage: measure EVEN_N MAX_Q\n", stderr); return 2; }
    int n = atoi(argv[1]), qmax = atoi(argv[2]);
    if (n < 4 || (n & 1) || n > 100000000 || qmax < 1 || qmax >= n) {
        fputs("requires 4 <= even N <= 100000000 and 1 <= Q < N\n", stderr);
        return 2;
    }
    build_sieve(n);
    build_prefix_table(n);
    Column *col = allocate(qmax + 1, sizeof(*col));
    int *d = allocate(qmax + 1, sizeof(*d));
    for (int q = 1; q <= qmax; ++q) {
        Factors f = factor(q);
        col[q].phi = q;
        for (int i = 0; i < f.count; ++i) col[q].phi -= col[q].phi / f.prime[i];
        col[q].squarefree = f.mu != 0;
    }
    int power_index = 0, index = 0;
    for (int t = 2; t < n; ++t) {
        int base = event_base(t, &power_index);
        if (!base) continue;
        int prime = (base == t);
        Factors f = factor(n - t);
        int nd = divisors(&f, qmax, d);
        double logp = log(base);
        if (f.mu) ++index;
        for (int j = 0; j < nd; ++j) {
            Column *c = &col[d[j]];
            c->prime_count += prime;
            c->lambda_mass += logp;
            if (!f.mu) continue;
            update_max(c, index - 1);
            c->last_index = index;
            c->active_primes += prime;
            c->prime_sum += prime * f.mu;
            c->lambda_sum += f.mu * logp;
        }
    }
    if (index + 1 != prefix_size) return 1;
    puts("N,q,phi,gcd_N,squarefree,prime_count,active_primes,prime_sum,max_prime_centered_times_phi,lambda_mass,lambda_mix,max_lambda_centered");
    for (int q = 1; q <= qmax; ++q) {
        Column *c = &col[q];
        update_max(c, index);
        printf("%d,%d,%d,%d,%d,%d,%d,%d,%" PRId64 ",%.15g,%.15g,%.15g\n",
               n,q,c->phi,gcd_int(n,q),c->squarefree,c->prime_count,c->active_primes,
               c->prime_sum,c->max_prime_numerator,c->lambda_mass,c->lambda_sum,c->max_lambda);
    }
    free(col); free(d); free(prefix); free(powers); free(odd_spf);
    for (int k = 0; k < block_levels; ++k) free(block_table[k]);
    free(block_table);
    return 0;
}
