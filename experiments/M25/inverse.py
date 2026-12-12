"""One-site receiver. Locate a recurrent frame from 63 consecutive single-bit reads."""
from pathlib import Path
import json
import sys
from jump import at, load, power
from tap import locate
from moves import HERE, combine, eliminate, inputs, reduce_word, save, tick


def receiver(root):
    clock = json.loads((root/'clock.json').read_text())
    kernel, sync = load(root)
    hist = list(map(lambda s: int(s, 16), clock['path']))
    p = int(clock['rule'], 16)
    start, period = clock['start'], int(clock['period'])
    tail = p >> start
    n = tail.bit_length()-1
    site = inputs()[0].bit_length()//2-1

    def frame(t):
        return at(t, p, hist, kernel, [inputs(), sync])

    def capture(w, count):
        bits = 0
        for i in range(count):
            bits |= ((w[0] >> site) & 1) << i
            w, _ = tick(w, kernel)
        return bits

    mask = (1 << n)-1
    reference = capture(frame(start)[1][0], 2*n-1)
    basis, null = eliminate([(reference >> i) & mask for i in range(n)])
    assert not null

    def decode(code):
        remainder, z = reduce_word(basis, code)
        if remainder:
            raise ValueError('window too long')
        phase = locate(z, tail, period)
        return None if phase is None else start+phase

    # A half-turn translates all recurrent coordinates by one constant.
    delta = power(period//2, tail) ^ 1
    assert delta and power(1+period//2, tail) ^ power(1, tail) == delta
    shift = combine(delta << start, hist)
    t = 10**12
    state, pair = frame(t)
    other, later = frame(t+period//2)
    assert other ^ state == shift
    samples = [capture(w, n) for w in pair]
    assert samples[0] ^ samples[1] == mask
    assert capture(later[0], n) == samples[1]
    times = [decode(w) for w in samples]
    assert times == [t, t+period//2]
    return decode, dict(site=site, rank=len(basis), half=str(period//2), shift=hex(shift),
                        reads=list(map(hex, samples)), as_source=list(map(str, times)),
                        mismatches=[(a ^ b).bit_count() for a, b in zip(pair[1], later[0])])


if __name__ == '__main__':
    if sys.argv[1] == 'build':
        dest = Path(sys.argv[2])
        _, data = receiver(dest)
        save(dest/'inverse.json', data)
        print(data)
    else:
        decode, _ = receiver(HERE)
        print(decode(int(sys.argv[1], 0)))
