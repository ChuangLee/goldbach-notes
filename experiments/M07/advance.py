"""Retain one unmultiplied register, then move beyond the M06 label horizon."""
from collections import defaultdict
from words import HERE, search, prepare, registers, block, mix, tokens, tapes
from fit import learn, address, eliminate
from run import first_frame, first_diff, save
import json


def tune(model):
    data = [prepare(v) for _,v in tapes(4095,tokens())]
    rows = [block(registers(d,model['ops'],256)+[mix(d[1],255)],0) for d in data]
    bank, trace = learn(rows, 11, 77, 12)
    assert trace[-1][-1] == 0
    return dict(width=256,ops=model['ops'],extra=255,bank=[hex(x) for x in bank],
                rank=len(eliminate(rows,0)),trace=trace)


def sibling_groups(longer, n):
    old = defaultdict(list)
    for w in longer:
        old[w & ((1<<((n-1)//2))-1)].append(w)
    def pairs(ws):
        if len(ws)<2:
            return
        mask = 0
        for x in ws:
            mask |= ws[0]^x
        pivot = mask & -mask
        a,b = [[x for x in ws if int(bool(x & pivot))==i] for i in range(2)]
        yield a[0], b[0], 2*pivot.bit_length()+1
        yield from pairs(a)
        yield from pairs(b)
    for ws in old.values():
        yield from pairs(ws)


def test(base, new):
    n = 65535
    # Begin with all 15,120 original programs. Freeze both banks before splitting.
    longer = search.library(n)
    pairs = list(sibling_groups(longer,32767))
    words = {x for a,b,_ in pairs for x in (a,b)}
    encoded = {}
    for w in words:
        tape = search.generate(n,longer[w][0])
        d = prepare(tape)
        encoded[w] = registers(d,base['ops'],4096) + [mix(d[1],255)]
    result = dict(new_limit=n,classes=len(longer),events=len(pairs))
    for name,model,k in [('original',base,4),('extra',new,5)]:
        bank = [int(z,16) for z in model['bank']]
        codes = {w:[address(block(s[:k],i),bank) for i in range(0,4096,256)]
                 for w,s in encoded.items()}
        bad_block = bad_frame = 0
        for x,y,label in pairs:
            bad_block += first_diff(codes[x],codes[y]) != label//4096
            bad_frame += first_frame(encoded[x][:k],encoded[y][:k],bank) != label//16
        result[name] = dict(block_errors=bad_block,frame_errors=bad_frame)
    result['plain_errors'] = sum(((z & -z).bit_length()-1)!=t//16 for a,b,t in pairs
                                 for z in [encoded[a][-1]^encoded[b][-1]])
    return result


if __name__ == '__main__':
    m = json.loads((HERE/'machine.json').read_text())
    nxt = tune(m)
    save('mutant',nxt)
    r = test(m,nxt)
    print(r)
    save('advance',r)
