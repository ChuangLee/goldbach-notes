"""Recompute three independent readings, then fuse with the live lag-chain frames."""
from contextlib import closing
from itertools import product
from pathlib import Path
import argparse
import json
from theory import HERE, score, weigh
import atlas
import pulse

FOCUS = 'lag-chain'


def forward():
    # Rebuild the score from W alone, ignoring both the recorded totals and Q.
    wins = 0
    for row in json.loads((HERE/'scan.json').read_text()):
        total = 0
        for v in (16,17):
            for b,n in enumerate(row['hist'][v]):
                _,u,x,y,z = map(int,format(b,'05b'))
                total += n*(12*z-u-(4+8*z)*x-y)
        wins += total>0
    assert wins==27
    return ('tool:M61-score','数值',
            '固定左侧 1000* 时独立用右位重算，32 枚中 27 枚转正。正值要求中间一对。',
            '将决定权重的位置移出全部被计数的中心，逐份交出边际。')


def reverse():
    # Ask for collisions by direct Boolean differences, without using the graph.
    f = {}
    for w in product(range(2),repeat=5):
        _,a,b,c,d = w
        for v in product(range(2),repeat=5):
            f[v,w] = int(v[:4]==(1,0,0,0))*(12*d-a-(4+8*d)*b-c)
    flip = lambda v,i:v[:i]+(1-v[i],)+v[i+1:]
    bad = [i for i in range(5) if any(f[v,w]-f[flip(v,i),w]!=
            f[v,flip(w,i)]-f[flip(v,i),flip(w,i)] for v,w in f)]
    assert bad==[1,2,3]
    assert weigh.solve(score(5))['dimension']==6
    return ('fact:M61-cube.price','推过',
            '乘积在位置 1、2、3 的混合差分非零。五位无碰撞的权重只有六个自由度。',
            '将分类提前到读取中心之前，核对同一批位置能否兼容两个边际。')


def opponent():
    # Enumerate feasible D00 without using the margins solver.
    d = json.loads((HERE/'margins.json').read_text())
    a,b = d['row']
    c,_ = d['col']
    m = sum(d['m'],[])
    cells = [[z,a-z,c-z,b-c+z] for z in range(-m[0],m[0]+1)]
    ok = [s for s in cells if all(abs(t)<=u for t,u in zip(s,m))]
    assert max(s[0] for s in ok)==-2 and min(sum(max(-t,0) for t in s) for s in ok)==2
    return ('world:MF','数值',
            '中心标记可重填时，33554654 的两张报告各自允许零对，合起来至少两对。MF 仍缺共同的整数标签。',
            '试找相同两份报告下能达到最小值的算术实例，对照中心重排。')


def run(out):
    answers = []
    with closing(atlas.connect()) as db:
        for role,fn in [('forward',forward),('reverse',reverse),('opponent',opponent)]:
            v = pulse.frame(db,FOCUS,role,limit=16384)
            key,grade,say,move = fn()
            assert key in v['cards'] and 'il:ec70a4' in v['cards']
            a = dict(base=v['id'],role=role,limit=v['header']['limit'],focus=FOCUS,
                     reads=['il:ec70a4',key],grade=grade,say=say,next=move)
            answers.append(a)
            if out:
                out.mkdir(parents=True,exist_ok=True)
                for suffix,doc in [('view',v),('reply',a)]:
                    (out/(role+'.'+suffix+'.json')).write_text(pulse.encode(doc)+'\n')
        report = pulse.fuse(db,answers)
    if out:
        (out/'fusion.json').write_text(pulse.encode(report)+'\n')
    # Exclude mutable frame identifiers only from the cross-round replay file.
    for a in report['proposals'].values():
        del a['base']
    return report


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path)
    print(pulse.encode(run(parser.parse_args().out)))
