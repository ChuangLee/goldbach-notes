"""Forget port names, keep one bit per instant and execute the bits as a pair of tables."""
from pathlib import Path
import sys
import json
import numpy as np
from action import Plane, load, save
from blind import invent, listen
from read import hear


def pack(signals):
    raw, forward, backward = np.asarray(signals, dtype=np.int32)
    ticks = np.sign(backward-forward)*raw
    ticks -= ticks.min()
    order = np.argsort(ticks)
    assert len(np.unique(ticks)) == len(raw)
    word = sum(1 << int(k) for k in ticks)
    return hex(word), order


def inflate(word):
    value = int(word, 16)
    k = np.array([i for i in range(value.bit_length()) if value >> i & 1], np.int32)
    phase = np.where(k == 0, 2, k % 2)
    planes = []
    for time in [3*k+phase, 3*k-phase]:
        _, letters = np.unique(np.subtract.outer(time, time), return_inverse=True)
        planes.append(Plane(letters.reshape((len(k), len(k))).astype(np.int32)))
    return planes


def cycle(word):
    planes, triple, _ = invent(inflate(word))
    pulse = listen(planes, triple)
    again, _ = pack(pulse['signals'])
    assert again == word
    print(len(planes[0].d), int(word, 16).bit_length(), triple, pulse['seat'], flush=True)
    return planes, pulse


def mutants(words, dest):
    small, large = [int(s, 16) for s in words]
    assert large % (1 << small.bit_length()) == small
    rows = []
    for k, bit in [(0, 682), (1, 2730), (1, 30), (0, None), (1, None)]:
        x = int(words[k], 16)
        if bit is None:
            val = (x ^ (x << 7)) % (1 << x.bit_length())
            edit = ['xor-left', 7]
        else:
            val = x ^ (1 << bit)
            edit = ['flip', bit]
        _, pulse = cycle(hex(val))
        echo = hear(pulse)
        rows.append(dict(parent=k, edit=edit, changed=(val ^ x).bit_count(), word=hex(val),
                         triple=pulse['triple'], seat=echo['seat'], move=echo['move'],
                         last=echo['last'], pairs=len(echo['hits'])))
    save(dest/'mutants.json', rows)


def extract(src, dest):
    words = []
    for n in (563, 1899):
        tape = json.loads((src/f'pulse{n}.json').read_text())
        word, order = pack(tape['signals'])
        original = load(src, f'raw{n}-')
        for old, new in zip(original, cycle(word)[0]):
            d = old.d[np.ix_(order, order)]
            rename = np.full(len(old.face), -1, np.int32)
            rename[d] = new.d
            assert np.array_equal(rename[d], new.d)
            assert len(np.unique(d)) == len(np.unique(new.d))
        words.append(word)
    save(dest/'bits.json', words)
    mutants(words, dest)


if __name__ == '__main__':
    if len(sys.argv) == 3:
        extract(Path(sys.argv[1]), Path(sys.argv[2]))
    else:
        words = json.loads(Path(sys.argv[1]).read_text())
        for w in words:
            cycle(w)
        if len(sys.argv) == 4 and sys.argv[2] == 'mutate':
            mutants(words, Path(sys.argv[3]))
