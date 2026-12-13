"""Encode a short byte string by editing the odd support at invisible sites."""
import json
from pathlib import Path
import sys

from loom import load, primes
from read import encode, flip


def frame(message, width):
    if (len(message)+2)*8 > width:
        raise ValueError('message longer than available bits')
    mask = int.from_bytes(len(message).to_bytes(2, 'little')+message, 'little')
    return [(mask >> i) & 1 for i in range(width)]


def write(p, words, keys, data):
    assert len(keys) == len(data)
    return flip(p, (x for j, b in zip(keys, data) if b for x in words[j]))


if __name__ == '__main__':
    d = Path(__file__).resolve().parent
    n, words = load(d/'words.bin')
    keys = json.loads((d/'writer.json').read_text())
    message = Path(sys.argv[1]).read_bytes()
    state = write(primes(n), words, keys, frame(message, len(keys)))
    Path(sys.argv[2]).write_bytes(encode(state))
