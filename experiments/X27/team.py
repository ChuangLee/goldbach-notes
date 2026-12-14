"""Independent X26 frames for a frozen extrapolation, a target test and a collision."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from trial import HERE,STRIPS,array,edges,first,read
from cube import cases
from response import analyze
import atlas
import pulse


def forward():
    a=first()
    assert a['truth']==[1]*8
    return ('tool:X26-weave', f"固定表在 {len(a['conflicts'])}/8 行内部矛盾，首批八行反射全合。",
            '保留原始表与零延拓，拆开行内一致性与命中率。')


def reverse():
    r=analyze(cases()[0])
    return ('rev:MXtrade', f"三因子八行的单格秩 {r['readings']['rank']}，实际翻转使联合格动 {r['actual_joint']}，C 计数动 {r['actual_F']}。",
            '每个候选盲方向先配目标泛函和定义域，再查能否算术实现。')


def opponent():
    v=read(HERE/'trial.json')['stress']
    _,_,data=array()
    assert len({x%515 for x in v['N']})==1
    z=[x-y for x,y in zip(*v['truth'])]
    assert all(abs(t)==1 for t in z)
    moved={}
    for s,i,d,e in edges(data,v['bound']):
        for t in d,e:
            moved[s,t]=moved.get((s,t),0)+z[i]
    assert set(moved.values())=={0}
    return ('fact:X26-weave.flip', f"保持 {len(moved)} 个单端格、同一截断及模 515 整体余数，平移 {v['offset']} 翻转八行。",
            '挑战固定模数的结论只对明确保留的格有效，复查额外单约数是否泄漏。')


def work(role):
    with closing(atlas.connect()) as db:
        v=pulse.frame(db,'orientation',role)
    key,say,nxt=dict(forward=forward,reverse=reverse,opponent=opponent)[role]()
    h=v['header']
    return dict(base=v['id'],role=role,limit=h['limit'],focus=h['focus'],
                reads=['il:49ce15',key],grade='数值',say=say,next=nxt)


if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=3) as pool:
        answers=list(pool.map(work,pulse.ROLES))
    with closing(atlas.connect()) as db:
        result=pulse.fuse(db,answers)
    # Fuse verifies the live frame ids. Do not pin unrelated agenda changes.
    for a in result['proposals'].values():
        del a['base']
    print(pulse.encode(result))
