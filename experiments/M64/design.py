"""Search all physical masks in increasing order of largest shift. Verify the four-read bound."""
from itertools import combinations, product
from functools import reduce
from operator import and_
import json

from shifts import HERE, OLD, FIVE, SIX, realize, members


def four_bound():
    # Up to three tests have only seven distinct nonzero signatures.
    # Encode four signed digits. Each sum has absolute value <=8.
    units = [sum(18**i for i in members(mask)) for mask in range(16)]
    count = 0
    for cols in combinations(units[1:],8):
        diffs = {0}
        for u in cols:
            diffs.update({w+u for w in diffs}|{w-u for w in diffs})
        if not diffs.issuperset(units):
            raise AssertionError(cols)
        count += 1
    return count


def difference_bits(r):
    # A delta in {-1,0,1}^8 is a difference of two actual M60 words.
    ids = members(r&255)
    target = r>>8
    block = bytearray((3**8+7)//8)
    for j,x in enumerate(product((-1,0,1),repeat=8)):
        if sum(x[t] for t in ids)==target:
            block[j//8] |= 1<<(j%8)
    return int.from_bytes(block,'little')


def distinct(rows):
    signatures = {tuple(r>>i&1 for r in rows) for i in range(8)}
    return len(signatures)==8 and (0,)*len(rows) not in signatures


def tally(x,rows):
    return tuple((r&x).bit_count() for r in rows)


def visible(rows):
    groups = {}
    changed = 0
    for x in range(512):
        y = tally(x,rows)
        changed |= x^groups.setdefault(y,x)
    return dict(cells=len(groups),fixed=members(changed^511))


def find(k,shifts,diffs):
    tests = [m for m in sorted(shifts,key=shifts.get)
             if k==5 or (m&457).bit_count()==2]
    mimic = {r:sum(1<<x for x in range(256) if (r&x).bit_count()==2) for r in tests}
    checked = 0
    for j,last in enumerate(tests):
        for p in combinations(tests[:j],k-1):
            checked += 1
            rows = list(p)+[last]
            if reduce(and_,(diffs[r] for r in rows)) or not distinct(rows):
                continue
            if k==5:
                if visible(rows)['fixed']!=[8]:
                    continue
                if any(not reduce(and_,(diffs[r] for r in rows if r!=s)) for s in rows):
                    continue
                # Exclude direct linear and congruence encodings of the anchor.
                if not any(all(sum(x[i] for i in members(r&255))==r>>8 for r in rows)
                           for x in product(range(-1,3),repeat=8)):
                    continue
            if k==6:
                if sum(m>>8 for m in rows)<2:
                    continue
                if any(not reduce(and_,(mimic[r] for r in rows if r!=s)) for s in rows):
                    continue
            return dict(masks=rows,h=[shifts[r] for r in rows],tried=checked,**visible(rows))
    raise ValueError('no solution')


def design():
    nums = json.loads((OLD/'words.json').read_text())['order']
    masks = [r for r in range(512) if (r&255).bit_count()==4]
    shifts = dict(zip(masks,realize(nums,masks)))
    diffs = {r:difference_bits(r) for r in masks}
    a,b = (find(k,shifts,diffs) for k in (5,6))
    assert a['masks']==FIVE and b['masks']==SIX
    # The center case fixes the ninth entry once the other eight entries are given.
    # Enumerate all row sets of size five, ignoring realizability of the shifts.
    centered = [m for m in masks if (m&457).bit_count()==2]
    all_five = global_five = distinct_five = 0
    for p in combinations(centered,5):
        all_five += 1
        if not reduce(and_,(diffs[r] for r in p)):
            global_five += 1
            distinct_five += distinct(p)
    assert distinct_five==0
    return dict(four=four_bound(),five=a,six=b,
                centered=dict(pool=len(centered),five=all_five,decoding=global_five,clean=distinct_five),
                scope='Distinct nonzero nuisance signatures. The shift search uses four nuisance hits per read.',
                first_candidates=sorted([h,m] for m,h in shifts.items() if h<=b['h'][-1]))


if __name__=='__main__':
    print(json.dumps(design(),separators=(',',':')))
