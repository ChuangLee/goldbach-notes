# [A] A01: reflection tables for B's relation machine.
# One line per even N in [4, X]:  [N, K, flat]  where flat is the K*K row-major matrix
# H[i][j] = #{a in [1, N-1] : Om(a)=i, Om(N-a)=j},  Om = number of prime factors with multiplicity, Om(1)=0.
# Readouts: H[1][1] = ordered prime pairs; sum (-1)^(i+j) H = Liouville pair sum; rows/cols mod m = grading ladder.
import sys, json
X = int(sys.argv[1]) if len(sys.argv) > 1 else 4096
om = [0] * (X + 1)
for p in range(2, X + 1):
    if om[p] == 0:                      # p prime
        q = p
        while q <= X:
            for m in range(q, X + 1, q): om[m] += 1
            q *= p
K = max(om) + 1
with open(sys.argv[2] if len(sys.argv) > 2 else "experiments/A01-feed/H.jsonl", "w") as f:
    for N in range(4, X + 1, 2):
        H = [0] * (K * K)
        for a in range(1, N):
            H[om[a] * K + om[N - a]] += 1
        f.write(json.dumps([N, K, H], separators=(",", ":")) + "\n")
print("K", K, "rows", (X - 2) // 2)
