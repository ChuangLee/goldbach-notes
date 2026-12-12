"""One instruction, two widths. Low coefficients are stored at the right of each hex word."""
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def save(path, data):
    path.write_text(json.dumps(data, separators=(',', ':'))+'\n')


def inputs():
    return [int(s, 16) for s in json.loads((HERE.parent/'M24/bits.json').read_text())]


def positions(x):
    while x:
        low = x & -x
        yield low.bit_length()-1
        x -= low


def rev(x, width):
    return int(format(x, f'0{width}b')[::-1], 2)


def product(a, b, width):
    v = 0
    for i in positions(a):
        v ^= b << i
    return v % (1 << width)


def split(x):
    m = x.bit_length()//2
    assert x.bit_length() == 2*m+1 and m % 2 == 0
    return m, x % (1 << m), x >> (m+1)


def fold(x, width):
    v = 0
    while x:
        v ^= x % (1 << width)
        x >>= width
    return v


def move(x, key):
    m, a, b = split(x)
    k = fold(key, m//2) << (m//2)
    return x ^ product(k, a, m) ^ (product(k, b, m) << (m+1))


def apply(world, key):
    return [move(x, key) for x in world]


def observe(x):
    m, a, b = split(x)
    return product(a, b, m), a & rev(b, m)


def reduce_word(base, x, source=0):
    rem = 0
    while x:
        i = x.bit_length()-1
        if i in base:
            y, s = base[i]
            x ^= y
            source ^= s
        else:
            rem |= 1 << i
            x ^= 1 << i
    return rem, source


def eliminate(cols):
    base, kernel = {}, []
    for i, v in enumerate(cols):
        x, source = reduce_word(base, v, 1 << i)
        if x:
            base[x.bit_length()-1] = x, source
        else:
            kernel.append(source)
    return base, kernel


def combine(mask, vectors):
    y = 0
    for i in positions(mask):
        y ^= vectors[i]
    return y


def discover(world):
    width = max(x.bit_length()//4 for x in world)
    cols = [0]*width
    offset = 0
    for x in world:
        m, a, b = split(x)
        d = m//2
        # The two moving regions never meet under reflection.
        for i in range(d):
            da, db = [(v << (d+i)) % (1 << m) for v in (a, b)]
            change = (da & rev(b, m)) | (a & rev(db, m))
            for j in range(i, width, d):
                cols[j] |= change << offset
        offset += m
    base, kernel = eliminate(cols)
    groups = []
    offset = 0
    for x in world:
        m, a, b = split(x)
        low = (1 << (m//2))-1
        active = (a & low) | rev(b & low, m)
        classes = {}
        for i in positions(active):
            syndrome, _ = reduce_word(base, 1 << (offset+i))
            classes[syndrome] = classes.get(syndrome, 0) | (1 << i)
        groups.append([hex(v) for v in classes.values()])
        offset += m
    return dict(width=width, rank=len(base), masks=groups, kernel=list(map(hex, kernel)))


def broadcast(world, width):
    # Fold the low and high parts separately to keep an upper part upper.
    m, a, b = split(world[0])
    n, c, e = split(world[1])
    d, p = m//2, n//2

    def fit(v):
        return fold(v % (1 << p), d) | (fold(v >> p, d) << d)

    return fold(product(a, fit(e), m) ^ product(b, fit(c), m), width)


def tick(world, kernel):
    voice = broadcast(world, len(kernel))
    return apply(world, combine(voice, kernel)), voice
