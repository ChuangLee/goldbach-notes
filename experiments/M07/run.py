"""Freeze the M07 circuit, stream M06 descendants, then unseal split times."""
from collections import Counter
import json
from fit import address
from words import HERE, M06, extended, tapes, prepare, registers, block, mix
from mine import fit
from stress import probe


def save(name, data):
    (HERE/(name+'.json')).write_text(json.dumps(data,separators=(',',':'))+'\n')


def stream(model, tape):
    # Four causal registers. Reuse the same 11 masks every 256 coefficients.
    width = model['width']
    size = len(tape)//16
    assert size%width == 0 and size < 65536
    data = prepare(tape)
    states = registers(data, model['ops'], size)
    bank = [int(z,16) for z in model['bank']]
    ids = [address(block(states,i,width),bank) for i in range(0,size,width)]
    return ids, states, mix(data[1],255)


def first_diff(a,b):
    return next((k for k,(x,y) in enumerate(zip(a,b)) if x!=y),None)


def first_frame(a,b,bank):
    # Only differences of the accumulated eleven answers are observable.
    # Skip empty packets. An XOR that cancels in all eleven is invisible.
    diff = [x^y for x,y in zip(a,b)]
    pending = 0
    for z in diff:
        pending |= z
    while pending:
        lsb = pending & -pending
        frame = lsb.bit_length()-1
        pulse = sum(int(bool(x & lsb)) << (256*j+frame%256) for j,x in enumerate(diff))
        if address(pulse,bank):
            return frame
        pending ^= lsb
    return None


def compare(tree, ids, states, plain, bank):
    # Use the leftmost representative in each child. No split time is read.
    estimates = {}
    def visit(path, node):
        if len(node)==4:
            return path
        a,b = visit(path+'0',node[1]), visit(path+'1',node[2])
        delta = plain[a]^plain[b]
        baseline = (delta & -delta).bit_length()-1 if delta else None
        estimates[path] = [first_diff(ids[a],ids[b]),first_frame(states[a],states[b],bank),baseline]
        return a
    for code,node in tree.items():
        visit(code,node)
    return estimates


def score(tree, estimates):
    labels = {}
    def unseal(path, node):
        if len(node)==3:
            labels[path] = node[0]
            unseal(path+'0',node[1])
            unseal(path+'1',node[2])
    for code,node in tree.items():
        unseal(code,node)
    scores = {}
    for col,(key,unit) in enumerate([('block',4096),('frame',16),('linear',16)]):
        errors = [[p,t,estimates[p][col]] for p,t in labels.items() if t//unit!=estimates[p][col]]
        scores[key] = dict(errors=len(errors),first=errors[:3])
    counts = Counter((labels[p],v[1]) for p,v in estimates.items())
    events = sorted([[t,i,c] for (t,i),c in counts.items()],key=lambda x:x[0])
    return dict(events=len(labels),locations=len(set(labels.values())),results=scores,clusters=events)


def test(model, alphabet):
    ids, states, plain = {},{},{}
    for code,tape in tapes(32767,extended()):
        ids[code],states[code],plain[code] = stream(model,tape)
    # Only the tags of the leaves and their nesting are used before scoring.
    tree = json.loads((M06/'splits.json').read_text())
    pred = compare(tree,ids,states,plain,[int(z,16) for z in model['bank']])
    save('forecast',pred)
    result = score(tree,pred)
    old = set(alphabet)
    def root(code):
        return code[:10] if code[:10] in old else code[:11]
    result['prefix_errors'] = sum(alphabet[root(k)]!=v[0] for k,v in ids.items())
    result['distinct'] = [len({tuple(v[:k]) for v in ids.values()}) for k in (1,2,4,8)]
    result['last_block_only'] = len({v[-1] for v in ids.values()})
    result['leaves'] = len(ids)
    save('stress',probe())
    return result


if __name__ == '__main__':
    machine, train, alphabet = fit()
    save('machine',machine)
    save('train',train)
    save('alphabet',alphabet)
    print('frozen',machine['ops'],train['control'],len(alphabet),flush=True)
    report = test(machine,alphabet)
    save('test',report)
    print({k:v for k,v in report.items() if k!='clusters'})
