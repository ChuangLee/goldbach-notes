"""Replayable retrieval over IL. Only the claim is a query, never its citations."""
from collections import Counter, defaultdict
from math import log, sqrt
import re

from atlas import tokenize
from lens import tags


def tokens(text):
    return {s for s in tokenize(text).split() if len(s) > 1 and
            s not in {'the', 'on', 'in', 'of', 'by', 'an', 'for', 'at', 'and', 'is',
                      'to', 'with', 'or', 'rev', 'that', 'as', 'from', 'it'}}


class Memory:
    def __init__(self, graph, bus=()):
        self.claims = {}
        for seq, _, kind, ref, body in sorted(bus, key=lambda x:x[0]):
            if kind == 'claim':
                self.claims[ref] = (seq, str(body))
        self.rows = graph['nodes']
        self.words, self.ops = {}, {}
        self.adj = defaultdict(set)
        self.closed = set()
        freq = Counter()
        for key, r in self.rows.items():
            terms = tokens(r['claim'])
            freq.update(terms)
            self.words[key] = terms
            self.ops[key] = tags(r['claim'])
        self.idf = {k: log((len(self.rows)+1)/(v+.5)) for k, v in freq.items()}
        for a, rel, b in graph['edges']:
            if rel == 'settles':
                self.closed.add(b)
            if rel in ('defined_by', 'replies_to', 'settles', 'inspired_by') and b in self.rows:
                self.adj[a].add(b)
                self.adj[b].add(a)

    def rank(self, claim, method='anchored', peers=(), work=None):
        """Retrieve an old parent from a draft. Use no new metadata or outgoing links."""
        if method == 'context':
            return self.context(claim, peers)
        if method in ('anchored', 'live'):
            anchors = self.claims.get(work, (None, ''))[1]
            return self.anchored(claim, peers, anchors, method == 'live')
        words = tokens(claim)
        score = {}
        for key, doc in self.words.items():
            hit = words & doc
            if hit:
                score[key] = (len(hit) if method == 'overlap' else
                              sum(self.idf[t] for t in sorted(hit))/(5+len(doc))**.45)
        return sorted(score, key=lambda k: (-score[k], k))

    def context(self, claim, peers):
        # Claims sharing a draft point to a few older files. Pool hits by file
        # and pass evidence only through old IL edges, including negative results.
        seen = tokens(claim)
        pool = set().union(*(tokens(s) for s in peers)) - seen
        ops = tags(claim)
        own, background = {}, {}
        grouped = defaultdict(list)
        for key, r in self.rows.items():
            terms = self.words[key]
            def score(words):
                return sum(self.idf[t] for t in sorted(words & terms)) / sqrt(5+len(terms))
            own[key] = score(seen) + .28*len(ops & self.ops[key])
            background[key] = score(pool)
            grouped[r['file']].append(own[key] + .55*background[key])
        families = {k:sum(sorted(v,reverse=True)[:3])/3 for k,v in grouped.items()}
        scores = {}
        for key, r in self.rows.items():
            near = max((own[k]+.3*background[k] for k in self.adj[key]), default=0)
            active = (r['g'] in '+?' and key not in self.closed)
            scores[key] = (own[key]+.37*background[key]+.30*near+
                           .7*families[r['file']]) * (1.35 if active else 1)
        return sorted((k for k in scores if scores[k]), key=lambda k: (-scores[k], k))

    def anchored(self, claim, peers, anchors, explicit):
        # A claim often names a prior family before anyone has written the draft.
        # Keep the no-ID channel separate to measure discovery vs direct reuse.
        names = set(re.findall(r'\b[MRX]\d{2,3}(?=[a-z]?:|\b)', anchors))
        refs = set(re.findall(r'\b[0-9a-f]{6}\b', anchors)) if explicit else set()
        raw = self.rank(claim, 'idf')
        lanes = [raw, self.context(claim, peers)]
        if names:
            lanes.append([k for k in lanes[1] if self.rows[k]['file'][:-3] in names])
        weights = defaultdict(float)
        for lane in lanes:
            for i, key in enumerate(lane):
                weights[key] += 1/(i+3)
        for k in self.rows:
            if k[3:] in refs:
                weights[k] += .75
        return sorted(weights, key=lambda k: (-weights[k], k))
