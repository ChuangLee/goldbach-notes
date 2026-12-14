"""Generate candidate contacts from IL wording. Never add a proof edge."""
import re
from collections import defaultdict
from itertools import combinations, product

from atlas import il_parser

# Descriptors of operations, not a table of contacts between research rounds.
WORDS = {
    'mark': r'\bmark(?:s|ed|er|ers|ing)?\b|标记|提取因子',
    'sf': r'square[- ]?free|平方自由|m[öo]bius|\bmu\(|μ\(',
    'degree': r'\bomega\b|Ω|因子数|z-plane|\blayer[s]?\b|分层',
    'average': r'pool|mean|averag|marginal|边际|平均|总计|汇总',
    'joint': r'gram|joint|paired|simultaneous|共同|联合|同拍|二次矩',
    'thin': r'rough|稀薄|粗数|稀有|稀疏|sparse|rare|sift',
    'bound': r'uniform|upper|estimate|bound|上界|下界|误差|一致',
    'centre': r'center|centre|central|middle|中心|中央',
    'sign': r'parity|signed|符号|奇偶|反号',
    'translate': r'shift|reflect|dilat|平移|反射|膨胀',
    'loss': r'los[est]|forget|hide|blind|unseen|匿名|信息|丢|压缩',
    'cycle': r'cycle|loop|orbit|闭路|环路|圈',
    'change': r'interven|swap|exchange|perturb|干预|更换|改写|交换',
    'factor': r'factor|divis|cofactor|semiprime|因子|整除|半素数',
}
PATTERNS = {op: re.compile(p, re.I) for op, p in WORDS.items()}


def tags(text):
    return {op for op, pattern in PATTERNS.items() if pattern.search(text)}


def scan(files, tasks, bus, seed=None, limit=3):
    """Score claim text only. Suppress pairs already explicitly connected."""
    parser = il_parser()
    matches, index, contests = defaultdict(list), defaultdict(dict), []
    findings, references = set(), set()
    for path, raw in sorted(files.items()):
        name = path.rsplit('/', 1)[-1][:-3]
        for line in raw.splitlines():
            if not line or line[0] not in parser.G - {'#'}:
                continue
            row = parser.parse(line)
            key = 'il:' + row['id']
            for field in ('re','via','was'):
                for ref in row['kv'].get(field,'').split():
                    references.add(frozenset((key,'il:' + ref)))
            if row['kv'].get('verdict') == 'contest':
                contests.append([key, 'il:' + row['kv']['re']])
            if row['g'] in '>!~':
                findings.add(key)
            ops = tags(row['claim'])
            if not ops:
                continue
            matches[name].append((key, ops))
            for op in sorted(ops):
                index[op].setdefault(name, key)
    if seed and seed not in {p.rsplit('/',1)[-1][:-3] for p in files}:
        raise ValueError('没有带操作的 IL 文件 ' + seed)
    # Score a pair by the strongest single claim pair, not two bags of words.
    # Rare shared actions break ties. Each pair gets one cross-file suggestion.
    candidates = []
    counts = {op: len(group) for op, group in index.items()}
    for a, b in combinations(sorted(matches), 2):
        if seed and seed not in (a, b):
            continue
        best = None
        for x, left in matches[a]:
            for y, right in matches[b]:
                common = left & right
                if (x == y or not common or left == right
                        or frozenset((x,y)) in references):
                    continue
                rank = (-len(common), sorted(counts[t] for t in common), x, y)
                if best is None or rank < best[0]:
                    best = rank, dict(files=[a,b], claims=[x,y], shared=sorted(common),
                                      vary=[sorted(left-right), sorted(right-left)])
        if best:
            candidates.append(best)
    candidates.sort(key=lambda c: c[0])
    # Retain one concrete anchor per operation, preferring the requested seed.
    evidence = {op: [k, group[k]] for op, group in sorted(index.items())
                for k in [seed if seed in group else min(group)]}
    # Look for later evidence only. A suggestion never reopens a project.
    clock = {}
    for seq, _, kind, ref, _ in bus:
        if kind == 'res':
            clock.setdefault(ref.split('/')[-1], seq)
    suggestions = []
    for task in tasks:
        if task['state'] != 'parked':
            continue
        previous = {r['evidence'] for r in task['history']}
        last = task['history'][-1]['evidence']
        anchor = int(last[4:]) if last.startswith('bus:') else clock.get(last)
        # A named stop may predate the first individually numbered X handoff.
        if anchor is None and task.get('park_ref'):
            anchor = clock.get(task['park_ref'])
        if anchor is None:
            continue
        wanted = tags(task['reopen'])
        possible = [(len(wanted & ops), clock[name], key, name, sorted(wanted & ops))
                    for name, entries in matches.items() if clock.get(name, -1) > anchor
                    for key, ops in entries if key in findings and key not in previous and wanted & ops]
        if possible:
            _, seq, key, name, shared = max(possible)
            suggestions.append(dict(task=task['id'], stop=last, after=anchor, bus=seq,
                                    match=shared, check=task['reopen'], candidate=[name,key]))
    suggestions.sort(key=lambda x: (-len(x['match']),-x['bus'],x['task']))
    return dict(actions=evidence, contacts=[item for _, item in candidates[:limit]],
                contests=contests[-limit:], revisit=suggestions)


def trials(actions, cap=3):
    """Try every enabled operation order on three labelled exponents in 0..cap.
    The zero monomial (discarded) is None. (0,0,0) denotes the constant 1.
    """
    ops = {'mark': lambda v: (v[0]-1, *v[1:]) if v[0] else None,
           'sf': lambda v: v if max(v) <= 1 else None,
           'sign': lambda v: v if sum(v)%2 == 0 else None,
           'thin': lambda v: v if v[0] == 0 else None}
    # Pooling removes names. It is a readout, not a legal input for a named shift.
    moves = sorted(set(ops).intersection(actions))
    rows = sorted(product(range(cap+1), repeat=3), key=lambda v: (sum(v), v))
    def apply(v, word):
        for op in word:
            if v is None:
                break
            v = ops[op](v)
        return v
    failures = []
    for a,b in combinations(moves, 2):
        for v in rows:
            ab, ba = apply(v,(a,b)), apply(v,(b,a))
            if ab != ba:
                failures.append(dict(order=[a,b], row=v, forward=ab, reverse=ba))
                break
    if not {'degree','mark','sf'} <= set(actions):
        return dict(cap=cap, orders=failures)
    # Find information lost by a *family* of coarse readings. Synthesize the
    # cheapest refinement among coordinate truncations and residual predicates.
    def coarse(v):
        return (sum(v), sum(t > 0 for t in v), max(v)<=1, v[0]>0)
    def answer(v):
        value = apply(v, ('mark','sf'))
        return None if value is None else sum(value)
    extra = {'q>=2': lambda v: v[0]>=2, 'q>=3': lambda v: v[0]>=3,
             'outside-sf': lambda v: max(v[1:])<=1, 'max': max,
             'q-exponent': lambda v: v[0]}
    def witness(names):
        table = {}
        for v in rows:
            key = coarse(v) + tuple(extra[n](v) for n in names)
            old = table.setdefault(key, v)
            if answer(v) != answer(old):
                return dict(rows=[old,v], pooled=coarse(v), outputs=[answer(old),answer(v)])
    for size in range(len(extra)+1):
        lift = [list(s) for s in combinations(sorted(extra), size) if not witness(s)]
        if lift:
            break
    return dict(cap=cap, orders=failures, pooled_collision=witness(()),
                minimal_extensions=lift, trials=len(rows))
