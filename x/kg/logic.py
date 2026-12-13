"""Positive Horn hyperedges. Catalogued supports are research obligations."""
from collections import defaultdict
from itertools import product


def minimal(sets):
    out = []
    for s in sorted(set(map(frozenset, sets)), key=lambda x: (len(x), sorted(x))):
        if not any(t <= s for t in out):
            out.append(s)
    return out


def cross(families):
    out = [frozenset()]
    for family in families:
        out = minimal(a | b for a, b in product(out, family))
    return out


def closure(rules, atoms):
    labels = defaultdict(list, {x: [frozenset([x])] for x in atoms})
    changed = True
    while changed:
        changed = False
        for head, tail in rules:
            new = minimal(labels[head] + cross(labels[x] for x in tail))
            if new != labels[head]:
                labels[head] = new
                changed = True
    return labels


def program(model, rev):
    rules = list(model['rules']) + [('gb', [c]) for c in model['instance_routes']]
    children = defaultdict(list)
    for key, node in rev.items():
        for parent in node['parents']:
            if node['st'] != 'n':
                children[parent].append('rev:' + key)
    # An excluded conjunct blocks its parent. Never drop it to make an AND easier.
    for key, node in rev.items():
        head = 'rev:' + key
        if node['st'] in ('x', 'n', 'e'):
            continue
        if node['kind'] == 'L':
            atom = 'grh' if key == 'GRH' else node['st'] + ':' + key
            rules.append((head, [atom]))
        elif node['kind'] == 'A' and children[key]:
            rules.append((head, children[key]))
        elif node['kind'] in ('O', 'R'):
            rules.extend((head, [c]) for c in children[key])
    return rules


class Context:
    def __init__(self, model, rev, cuts, worlds=(), assume=(), drop=(), n=None):
        self.rules = program(model, rev)
        self.notes = model['notes']
        heads = {h for h, _ in self.rules} | {'rev:' + k for k in rev}
        atoms = {x for _, tail in self.rules for x in tail} - heads
        atoms.update(x for preset in model['presets'].values() for x in preset)
        atoms.update(x for pair in model['conflicts'] for x in pair if x not in heads)
        env = set()
        for name in worlds or ['project']:
            env.update(model['presets'][name])
        if 'project' in (worlds or ['project']):
            env.update(x for x in atoms if x.startswith('k:'))
        unknown = (set(assume) | set(drop)) - (atoms - {'mod3'})
        if unknown:
            raise ValueError('未知或受保护的前提 ' + str(sorted(unknown)))
        self.env = (env | set(assume)) - set(drop)
        self.forbidden = set()
        if n is not None:
            if n < 4 or n % 2:
                raise ValueError('N 必须是至少 4 的偶数')
            if n<6:
                self.forbidden.update(['true-shifts','rough-N','large-coprime','large-window','fixed-6/25'])
            if n >= 10 and n % 3 == 1:
                self.env.add('mod3')
            else:
                self.forbidden.add('mod3')
        self.n = n
        if self.env & self.forbidden:
            raise ValueError('前提与指定 N 冲突 '+str(sorted(self.env & self.forbidden)))
        self.labels = closure(self.rules, atoms)
        for x in heads:
            self.labels.setdefault(x, [])
        # Intersect structural derivations with the latest surviving open-leaf cuts.
        latest = max(t[0] for t in cuts)
        allowed = {frozenset(t[1]) for t in cuts if t[0] == latest}
        for key in ('rev:R0', 'G00'):
            self.labels[key] = [s for s in self.labels[key]
                                if frozenset(x[2:] for x in s if x.startswith('o:')) in allowed]
        self.nogoods = minimal(s for group in model['conflicts']
                               for s in cross(self.labels[x] for x in group))
        self.conflicts = [sorted(s) for s in self.nogoods if s <= self.env]

    def feasible(self, support):
        return not (support & self.forbidden or any(c <= self.env | support for c in self.nogoods))

    def missing(self, goal):
        if goal not in self.labels:
            raise ValueError('未登记逻辑规则 ' + goal)
        return minimal(s - self.env for s in self.labels[goal] if self.feasible(s))

    def active(self):
        return {key for key in self.labels if self.missing(key) == [frozenset()]}

    def why(self, goal):
        left = self.missing(goal)
        relevant = {x for s in self.labels[goal] for x in s}
        return dict(goal=goal, note=self.notes.get(goal), active=left == [frozenset()],
                    supplied=sorted(relevant & self.env),
                    definitions={x:self.notes[x] for x in sorted(relevant) if x in self.notes},
                    missing=[sorted(s) for s in left],
                    supports=[sorted(s) for s in self.labels[goal]],
                    via=[tail for head, tail in self.rules if head == goal],
                    blocked_scope=sorted(self.forbidden.intersection(
                        x for s in self.labels[goal] for x in s)),
                    conflicts=self.conflicts)

    def separate(self, a, b):
        # Positive monotonicity: if a minimal extension already enables b,
        # every larger extension containing it enables b too.
        aa, bb = self.missing(a), self.missing(b)
        return [sorted(x) for x in aa if not any(y <= x for y in bb)]

    def compare(self, a, b):
        return dict(left=a, right=b, only_left=self.separate(a, b),
                    only_right=self.separate(b, a), conflicts=self.conflicts)


class EGraph:
    """Finite congruence closure on registered ground terms inside one scope."""
    def __init__(self, equations):
        self.parent, self.terms = {}, {}
        for a, b in equations:
            self.merge(self.add(a), self.add(b))
        self.rebuild()

    def add(self, expr):
        key = (expr[0], tuple(self.add(x) for x in expr[1:])) if isinstance(expr, list) else (expr, ())
        self.parent.setdefault(key, key)
        self.terms[key] = expr
        return key

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def merge(self, x, y):
        x, y = self.find(x), self.find(y)
        self.parent[y] = x
        return x != y

    def rebuild(self):
        changed = True
        while changed:
            changed, memo = False, {}
            for term in self.terms:
                op, args = term
                key = op, tuple(self.find(x) for x in args)
                changed |= self.merge(term, memo.setdefault(key, term))

    def classes(self):
        groups = defaultdict(list)
        for key, term in self.terms.items():
            groups[self.find(key)].append(term)
        return [v for v in groups.values() if len(v) > 1]
