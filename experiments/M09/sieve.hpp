#pragma once
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <thread>
#include <vector>

using namespace std;

struct Sieve {
    vector<int> mf, primes;
    vector<uint8_t> om;
    explicit Sieve(int hi) : mf(hi+1), om(hi+1) {
        for (int m=2; m<=hi; ++m) {
            if (!mf[m]) { mf[m]=m; primes.push_back(m); }
            om[m]=1+om[m/mf[m]];
            for (int p: primes) {
                if (p>mf[m] || p>hi/m) break;
                mf[m*p]=p;
            }
        }
    }
    bool prime(int m) const { return mf[m]==m && m>=2; }
    int lam(int m) const { return 1-2*(om[m]&1); }
};

template<class F> void parallel(int jobs, int workers, F f) {
    vector<thread> pool;
    atomic<int> next{0};
    for (int j=0; j<workers; ++j) pool.emplace_back([&,j] {
        for (;;) {
            int i=next++;
            if (i>=jobs) return;
            f(i,j);
        }
    });
    for (auto &worker:pool) worker.join();
}
