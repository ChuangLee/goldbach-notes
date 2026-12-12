"""Erase a forbidden pair. Read the defect back as edges. Replace them in a new place."""
from dual import HERE, Path, compile_graph, graph, json, sys
from loop import TRIPLES, render
from read import drive

M17 = HERE.parent/'M17'


def load(path):
    return json.loads(path.read_text())


def splice(loom, trace):
    book = load(M17/'loop.json')
    book['cells'] = load(M17/'jump.json')['cells']
    edges = book['core']
    lost = sorted([trace['rare'], trace['partner'] ^ 1])
    opened = dict(loom, forbid=loom['forbid'].copy())
    opened['forbid'].remove(lost)
    field = drive(opened, lost)
    damage = [[i, j] for i, j in edges if field[i] == field[j] == '+']
    cut = [e for e in edges if e not in damage]
    h = graph(len(field), edges)
    port = loom['ports']

    def interior(x):
        candidates = (i for i, v in enumerate(port)
                      if v == x and all(port[j] == x ^ 1 for j in h[i]))
        return max(candidates, key=lambda i: (len(h[i]), -i))

    fresh = [interior(x) for x in lost]
    new = cut + [fresh]
    # Include the original ordering of signed symbols and every port in the comparison.
    assert json.dumps(compile_graph(cut), sort_keys=True) == json.dumps(opened, sort_keys=True)
    assert json.dumps(compile_graph(new), sort_keys=True) == json.dumps(loom, sort_keys=True)

    old, alt = render(book), render(dict(book, core=new))
    assert old['buttons'] == alt['buttons']
    delta = {}
    for word in TRIPLES:
        x, y = [m['states'][word]['field'] for m in (old, alt)]
        delta[word] = [[i, a, b] for i, (a, b) in enumerate(zip(x, y, strict=True)) if a != b]
    return dict(omit=lost, remove=damage, insert=fresh, buttons=old['buttons'], delta=delta)


def unseal(edit):
    # Run separately. Only this optional readout loads the M15 permutation.
    sys.path.insert(0, str(HERE.parent/'M15'))
    from grow import encode, make
    labels = encode(16384, make())[0]
    print(labels[edit['remove']+[edit['insert']]].sum(axis=1).tolist())
    print({i: int(labels[i]) for rows in edit['delta'].values() for i, _, _ in rows})


if __name__ == '__main__':
    if sys.argv[1] == 'unseal':
        unseal(load(HERE/'splice.json'))
    else:
        result = splice(load(HERE/'loom.json'), load(HERE/'trace.json'))
        print(result)
        Path(sys.argv[1]).write_text(json.dumps(result, separators=(',', ':'))+'\n')
