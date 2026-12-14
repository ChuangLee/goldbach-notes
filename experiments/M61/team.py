"""Three independent computations, then X26 fusion on the live ancestor."""
from contextlib import closing
from itertools import product
from pathlib import Path
import argparse
import sys
import chain
import trees

sys.path.insert(0,str(chain.HERE.parents[1]/'x/kg'))
import atlas
import pulse

FOCUS = 'rev:M58joint'


def forward():
    s = trees.survey(5)
    assert s['with_exact_one']==240
    w = trees.witnesses()['tree']
    assert len(w['preimage'])==18
    return ('fact:M58-joint.cell','数值',
            '撤掉占数后，五点 1140 对不共边树中 240 对可锁定恰好一对且每个模四标量可伪装。',
            '保留五点顺序，用正位移交叉乘积取代无向边。')


def reverse():
    rows = chain.optimal(40)
    assert sum(r[1] for r in rows)==11441
    return ('fact:M58-joint.compress','推过',
            '两次正位移的计数已给出精确最少配对数 max(0,B−2A)。不能靠两计数的非线性组合超过它。',
            '增加第三和第四个位移，寻找零配对读数凸包内部或边界上的整数缺口。')


def opponent():
    old = ((0,3),(0,5),(1,5),(2,3),(2,4),(3,6)),((0,1),(0,4),(0,6),(1,2),(1,3),(2,5))
    assert sum(all(trees.cut(w,t)%4==2 for t in old) for w in product(range(1,4),repeat=7))==60
    # Return explicit words for each deletion. Falsify a single common witness.
    x = chain.holes()
    assert x['zero_and_double']==[chain.POINT] and len(x['omit'])==4
    return ('fact:M58-joint.remove','推过',
            '原双树撤合计有 60 个伪装。四位移 2112 逐项漏报均可伪装，零读数与双倍读数也都可无配对。MF 未提供联合字母。',
            '在同一份十点词上保留全部四项，禁止用不同词的平均恢复缺格。')


def run(out):
    answers = []
    with closing(atlas.connect()) as db:
        for role,fn in [('forward',forward),('reverse',reverse),('opponent',opponent)]:
            v = pulse.frame(db,FOCUS,role)
            key,grade,say,move = fn()
            assert key in v['cards']
            a = dict(base=v['id'],role=role,limit=v['header']['limit'],focus=FOCUS,
                     reads=[FOCUS,key],grade=grade,say=say,next=move)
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
