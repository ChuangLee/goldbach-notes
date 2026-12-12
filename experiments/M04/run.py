"""Apply the external fifth-power bridge, then vary its support and tail operator."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
BITS = [0]+list(map(int, (HERE.parent/'M02/bits.txt').read_text().strip()))


def observe(high):
    least = [0]*(high+1)
    omega = [0]*(high+1)
    primes = []
    for i in range(2, high+1):
        if not least[i]:
            primes.append(i)
            for j in range(i, high+1, i):
                if least[j] == 0:
                    least[j] = i
        omega[i] = omega[i//least[i]]+1
    stats = []
    for exponent in (5, 6, None):
        rows = dict(power=exponent, targets=0, samples=0, positive=0, naive_errors=0,
                    first=None, max_excess=0, bit_errors=0, negative=0, signed=0)
        cutoff = [f**exponent for f in least] if exponent else None
        for n in range(4, high+1, 2):
            mass = sign = tail3 = bit = pairs = two = moment = 0
            for p in primes:
                if 3*p >= 2*n:
                    break
                if 3*p <= n:
                    continue
                m = n-p
                if m <= 1 or (cutoff and cutoff[m] <= n):
                    continue
                k = omega[m]
                mass += 1
                pairs += k == 1
                two += k == 2
                sign += (-1)**k
                tail3 += k == 3
                bit += BITS[m]
                # S(1/2) times 2^16, exact for this window.
                moment += (-1)**k << (16-k)
            naive = (mass-sign)//2-tail3
            new = (mass-sign)//2-bit
            if naive != pairs and rows['first'] is None:
                rows['first'] = [n, pairs, naive]
            rows['naive_errors'] += naive != pairs
            rows['max_excess'] = max(rows['max_excess'], naive-pairs)
            rows['bit_errors'] += new != pairs
            rows['targets'] += 1
            rows['samples'] += mass
            rows['positive'] += pairs > 0
            rows['negative'] += moment < -(mass << 13)
            rows['signed'] += moment < (two << 14)-(bit << 13)
        stats.append(rows)
    return stats


if __name__ == '__main__':
    data = observe(len(BITS)-1)
    print(data)
    (HERE/'transfer.json').write_text(json.dumps(data, indent=2)+'\n')
