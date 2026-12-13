"""Find a register on the first three pairs. Apply it to an independent fourth."""
import json
from pathlib import Path
import sys

from factor import case
from rotor import dump, learn, load, local, sense

CASES = [(2048, [41, 43, 47], 1, True),
         (93680, [97, 101, 103], 9),
         (352184, [569, 587, 599], 1)]
EXTRA = (841886, [73, 79, 107], 99)


def run(folder):
    records, samples, _ = map(list, zip(*(case(*args) for args in CASES)))
    dump(folder/'train.bin', samples)
    training = load(folder/'train.bin')
    small = learn(training[:1])
    common = learn(training)
    extra, unseen, _ = case(*EXTRA)
    records.append(extra)
    dump(folder/'unseen.bin', [unseen])
    for record, pair in zip(records, training+load(folder/'unseen.bin')):
        record.update(first_local=local(*pair), small=sense(small, pair),
                      common=sense(common, pair))
        print(record['n'], record['vertices'], record['period'], record['first_local'],
              record['small'], record['common'])
    blind, parity, richer = case(4096, [47, 61, 67], 1, True)
    dump(folder/'blind.bin', [parity, richer])
    parity, richer = load(folder/'blind.bin')
    assert local(*parity) is None
    alternative = learn([richer])
    blind.update(parity=sense(common, parity), other=sense(common, richer),
                 first_local=local(*richer), alternative=alternative,
                 lifted=sense(alternative, richer))
    result = dict(small=small, common=common, cases=records, blind=blind)
    (folder/'return.json').write_text(json.dumps(result, indent=2)+'\n')


if __name__ == '__main__':
    run(Path(sys.argv[1]))
