"""Three concurrent X26 views on M60. Regenerate frame ids on every run."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from math import isqrt
import json
import sys

from cube import HERE,g
from threshold import audit
from verify_words import verify

sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import pulse,atlas,weave


def read(name):
    return json.loads((HERE/(name+'.json')).read_text())


def forward():
    cube = read('frozen')
    colors = [c for n,c in cube['rows']]
    edges = weave.pairs([n for n,c in cube['rows']],isqrt(cube['lo']),[3,11,33])
    assert len(edges)==72 and all(g(d)^g(e)==colors[i] for a,i,d,e in edges)
    # Cells with four rows need no assumption about pairing. Size two already suffices.
    cells = defaultdict(list)
    for a,i,d,e in edges:
        for t in (d,e):
            cells[a,t].append(i)
    tests = [(sum(1<<i for i in v),1) for v in cells.values() if len(v)==2]
    assert len(tests)==36 and weave.solve(tests,8)['free']==1
    assert not weave.short_cycle(edges,515,145)
    eq,rs = weave.equations(edges,8,196)
    answer = weave.solve(tests+eq,8)
    walk = weave.short_cycle(edges,196,145)
    assert answer['free']==0 and len(walk)==6
    assert answer['ones']==[i for i,c in enumerate(colors) if not c]
    return ('tool:X26-weave', f'515 的冻结表通过 {len(edges)} 条边，余数图可二分。196 仅容反色，最短奇闭路 {walk}',
            '比较能锁住奇环余数和 N 剩余类的两点素数表')


def reverse():
    cost = audit()[-1]
    return ('rev:MXtrade',f'两次联合读取共 {cost["cells"]} 个单元，最小公倍数门槛 {cost["first"]}',
            '逼近首个不平衡单元，读同行的联合因子')


def opponent():
    v = verify(read('frozen'),read('words'))
    q = verify(read('frozen'),read('locked'),True)
    return ('fact:X26-weave.flip',f'{v["words"]} 个字，四角同余 {q["residues"]} 模 21630',
            '固定同一 N，对照两个副本的方向')


def worker(role):
    with closing(atlas.connect()) as db:
        v = pulse.frame(db,'orientation',role,8192)
    ref,say,move = dict(forward=forward,reverse=reverse,opponent=opponent)[role]()
    assert ref in v['cards']
    return dict(base=v['id'],role=role,limit=v['header']['limit'],focus=v['header']['focus'],
                reads=[ref],grade='数值',say=say,next=move)


def main():
    with ThreadPoolExecutor(max_workers=3) as pool:
        replies = list(pool.map(worker,pulse.ROLES))
    with closing(atlas.connect()) as db:
        summary = pulse.fuse(db,replies)
    for entry in summary['proposals'].values():
        del entry['base']  # live ids include other agents' current claims
    return summary


if __name__=='__main__':
    print(pulse.encode(main()))
