#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using V = vector<int>;
int main() {
  // Search triplets independently of all return-word and register data.
  int B = 1750000, count = 0, trip = 0;
  V a(B + 1), p;
  iota(a.begin(), a.end(), 0);
  for (int i = 2; i * i <= B; i++)
    if (a[i] == i)
      for (int j = i * i; j <= B; j += i)
        if (a[j] == j) a[j] = i;
  for (int i = 3; i * i <= 3 * B; i += 2)
    if (a[i] == i) p.push_back(i);
  V seen(B + 1), prev(B + 1), dead(B + 1);
  int tid = 0, kid = 0, near = 0;
  for (int w : p)
    for (int v : p)
      if (v < w && 3 * v > 2 * w)
        for (int u : p)
          if (u < v && 3 * u > 2 * w)
            for (int h = 1; h * v * w < B; h += 2)
              for (int n = h * v * w + 3; n < min(3 * h * u * v / 2, B);
                   n += 2) {
                int U[] = {u, v, w},
                    R[] = {n - h * v * w, n - h * w * u, n - h * u * v};
                bool ok = true;
                for (int r : R)
                  if (a[r] != r || n % r == 0) {
                    ok = false;
                    break;
                  }
                if (!ok) continue;
                for (int r : R) {
                  bool live = false;
                  int m = max(3, ((2 * n) / (3 * r) + 1) | 1);
                  for (int y = n - m * r; y > 2; y -= 2 * r)
                    if (a[y] == y) {
                      live = true;
                      break;
                    }
                  if (!live) {
                    ok = false;
                    break;
                  }
                }
                if (!ok) continue;
                count++;
                // A quick disjointness filter. Never walk through a different
                // boundary port. A path is printed from its destination back to
                // the initial prime.
                auto findpath = [&](int i) -> V {
                  int t = ++tid;
                  int s = U[i], goal = R[i];
                  seen[s] = t;
                  V q{s};
                  for (unsigned j = 0; j < q.size(); j++) {
                    int rem = n - q[j];
                    if (a[rem] == rem) continue;
                    while (rem > 1) {
                      int x = a[rem];
                      while (rem % x == 0) rem /= x;
                      if (x == goal) {
                        V path{x};
                        for (int y = q[j];; y = prev[y]) {
                          path.push_back(y);
                          if (y == s) break;
                        }
                        return path;
                      }
                      if (seen[x] == t || dead[x] == kid) continue;
                      q.push_back(x);
                      seen[x] = t;
                      prev[x] = q[j];
                    }
                  }
                  return {};
                };
                ++kid;
                for (int i = 0; i < 3; i++) {
                  dead[U[i]] = kid;
                  dead[R[i]] = kid;
                }
                for (int i = 0; i < 3; i++)
                  if (findpath(i).empty()) {
                    ok = false;
                    break;
                  }
                if (!ok) continue;
                near++;
                // Try each priority order, reserving each selected path before
                // the next BFS.
                array<int, 3> order = {0, 1, 2};
                do {
                  ++kid;
                  for (int i = 0; i < 3; i++) {
                    dead[U[i]] = kid;
                    dead[R[i]] = kid;
                  }
                  vector<V> paths(3);
                  ok = true;
                  for (int i : order) {
                    V path = findpath(i);
                    if (path.empty()) {
                      ok = false;
                      break;
                    }
                    for (int x : path) dead[x] = kid;
                    paths[i] = path;
                  }
                  if (ok) {
                    cout << "HIT " << n << " " << u << " " << v << " " << w
                         << " " << h << " after " << count << " near " << near
                         << endl;
                    for (V &path : paths) {
                      for (int x : path) cout << x << " ";
                      cout << endl;
                    }
                    if (++trip >= 3) return 0;
                    break;
                  }
                } while (next_permutation(order.begin(), order.end()));
              }
  cout << "end " << count << " " << near << endl;
}
