"""The independent reader needs only a packed support and its query program."""
from pathlib import Path
from struct import iter_unpack, pack, unpack_from
import sys


def encode(p):
    data = bytearray((len(p)//2+7)//8)
    for i, b in enumerate(p[1::2]):
        data[i//8] |= b << (i % 8)
    return bytes(data)


def decode(data, n):
    p = bytearray(n)
    p[1::2] = bytes((data[i//8] >> (i%8)) & 1 for i in range(n//2))
    return p


def flip(p, sites):
    result = p.copy()
    for x in sites:
        result[x] ^= 1
    return result


def counts(p, targets):
    # Unordered, diagonal included. No cyclic wrap at the ends of the support.
    n = len(p)
    bits = int.from_bytes(encode(p), 'little')
    reflected = int.from_bytes(encode(bytearray([0])+p[:0:-1]), 'little')
    out = []
    for t in targets:
        k = (n-t)//2
        rev = reflected >> k if k >= 0 else reflected << -k
        out.append(((bits & rev).bit_count()+1)//2)
    return out


def program(n, button, recipe):
    return (pack(f'<IB{len(button)}I', n, len(button), *button)
            + b''.join(pack('<Ibh', *row) for row in recipe))


def listen(data, code):
    n, size = unpack_from('<IB', code)
    button = unpack_from(f'<{size}I', code, 5)
    rows = list(iter_unpack('<Ibh', code[5+4*size:]))
    targets = [t for t, _, _ in rows]
    p = decode(data, n)
    before = counts(p, targets)
    after = counts(flip(p, button), targets)
    bits = [0]
    for a, b, (_, sign, prev) in zip(before, after, rows):
        prior = bits[abs(prev)] * (-1 if prev < 0 else 1)
        bit = sign*(b-a-prior)
        if bit not in (0, 1):
            raise ValueError('nonbinary response')
        bits.append(bit)
    return bits[1:]


def payload(bits):
    length = len(bits)//8
    frame = sum(b << i for i, b in enumerate(bits[:8*length])).to_bytes(length, 'little')
    n = int.from_bytes(frame[:2], 'little')
    if n > length-2:
        raise ValueError('message longer than available bits')
    return frame[2:2+n]


if __name__ == '__main__':
    bits = listen(Path(sys.argv[1]).read_bytes(), Path(sys.argv[2]).read_bytes())
    if len(sys.argv) > 3:
        Path(sys.argv[3]).write_bytes(payload(bits))
    else:
        print(payload(bits).hex())
