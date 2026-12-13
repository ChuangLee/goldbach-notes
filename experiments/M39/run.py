"""Compile on one support, discover a reader without addresses, test on new sums."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from random import Random
import sys

from control import controls
from loom import OFFSETS, dump, load, weave
from listen import discover, extrapolate, record
from read import counts, decode, encode, flip, listen, program
from write import frame, write


def bank_test(n, p, pairs, folder):
    targets = [n]+[n-d for d in OFFSETS]
    base = counts(p, targets)
    assert base[0] == len(pairs)
    assert base == [sum(p[x] * p[t-x] for x in range(3, t//2+1, 2)) for t in targets]
    left, right = ([x for row in pairs for x in row[i]] for i in (0, 1))
    hole = flip(p, left+right)
    assert counts(flip(p, left), targets) == counts(flip(p, right), targets) == base
    assert counts(hole, targets) == [0]+base[1:] and sum(hole) == sum(p)
    (folder/'hole.bin').write_bytes(encode(hole))
    return dict(targets=targets, original=base, after=counts(hole, targets),
                size=sum(p), flipped=len(left)+len(right),
                left_sizes=dict(Counter(len(a) for a, b in pairs)))


def build(folder):
    n, p, pairs = weave()
    summary = bank_test(n, p, pairs, folder)
    words = [w for pair in pairs for w in pair]
    Random(993).shuffle(words)
    dump(folder/'words.bin', n, words)
    n, words = load(folder/'words.bin')
    channels, solo, joint, mates = record(n, p, words)
    found = discover(solo, joint, mates)
    button = words[found[0][0]]
    selected = [channels[k] for r, j, k, v in found]
    written = flip(p, [x for r, j, k, v in found for x in words[j]])
    assert counts(written, selected) == counts(p, selected)
    assert counts(flip(written, button), selected) == [
        a+v for a, (_, _, _, v) in zip(counts(p, selected), found)]

    keys, rows, wide = extrapolate(n, p, words, channels, found)
    code = program(n, button, rows)
    (folder/'reader.bin').write_bytes(code)
    observed = summary['targets']+[t for t, _, _ in rows]
    baseline = counts(p, observed)
    assert counts(flip(p, button), observed) == baseline
    assert all(j != mates[found[0][0]] for j in keys)
    # The alphabet and both programs are fixed before the first payload is read.
    message = (Path(__file__).resolve().parents[1]/'M38'/'cell.bin').read_bytes()
    bits = frame(message, len(keys))
    for label, data in [('ones', [1]*len(keys)), ('cell', bits)]:
        world = write(p, words, keys, data)
        assert sum(world) == sum(p)
        assert counts(world, observed) == baseline
        assert counts(flip(world, button), summary['targets']) == summary['original']
        packet = encode(world)
        assert decode(packet, n) == world and listen(packet, code) == data
        if label == 'cell':
            (folder/'state.bin').write_bytes(packet)
    (folder/'writer.json').write_text(json.dumps(keys, separators=(',', ':'))+'\n')
    wide.update(used_prior=sum(bool(t[2]) for t in rows), payload_bits=len(message)*8,
                payload_sha256=sha256(message).hexdigest(), set_bits=sum(bits))
    null = controls(folder, n, p, words, button, keys, rows)
    report = dict(n=n, protected=summary, reader_id=found[0][0], reader=button, controls=null,
                  discovery=[[j, channels[k], v] for r, j, k, v in found], transfer=wide)
    (folder/'result.json').write_text(json.dumps(report, indent=2)+'\n')
    print(n, len(pairs), 'pairs -> 0,', len(found), 'channels,', wide)


if __name__ == '__main__':
    build(Path(sys.argv[1]))
