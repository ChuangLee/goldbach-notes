"""X26 replay. Each function receives its role frame. Only the coordinator sees all outputs."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path
import tempfile
import sys
import json
import check
import extend
import run
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import atlas
import pulse


def forward():
    with tempfile.TemporaryDirectory() as tmp:
        a=run.forward(Path(tmp))
    assert a==check.read('forward')
    return ['X24','fact:X24-return.skip'],f"{a['covered']} 个合格窗，单行以上 {a['either']}，双跳 {a['both']}。",'比较指定因子与全支撑，检查其它因子能否抢先。'


def reverse():
    L=check.upper()
    ctr=[r for r in L if r[0]==2]
    assert len(ctr)==1
    a,e,c,k,q,p=ctr[0]
    return ['X24','fact:X24-grid.det'],f'{len(L)} 种同侧原始反转模板，右侧唯一为 {c}/{e} 的 {k} 倍，因子 {q}、{p}。','去掉两个绝对倍数相等的约束。'


def opponent():
    check.verify_period()
    check.square()
    ext=check.read('extension')
    extend.verify(ext)
    return ['X24','world:MF','fact:X24-sign.tail'],f"四角 11、10、01、00 同一首达读数且换边费为零。{ext['centers']} 个中心可同时锁住小素数表。",'提高分母上限并记录整段未覆盖位置。'


def worker(role):
    with closing(atlas.connect()) as db:view=pulse.frame(db,'delay-grid',role)
    keys,say,next_step=dict(forward=forward,reverse=reverse,opponent=opponent)[role]()
    h=view['header']
    assert set(keys)<=view['cards'].keys()
    return dict(base=view['id'],view=view,role=role,limit=h['limit'],focus=h['focus'],
                reads=keys,grade='数值',say=say,next=next_step)


def team():
    with closing(atlas.connect()) as db:
        with ThreadPoolExecutor(max_workers=3) as pool:
            report=pulse.fuse(db,list(pool.map(worker,pulse.ROLES)))
    # IDs depend on the live agenda. Compare stable observations, preserving the original IDs.
    return report


if __name__=='__main__':
    dest=HERE/'team.json'
    r=team()
    if '--write' in sys.argv:dest.write_text(pulse.encode(r)+'\n')
    else:
        stored=json.loads(dest.read_text())
        for doc in (r,stored):
            for entry in doc['proposals'].values():entry.pop('base')
        assert r==stored
    print(pulse.encode(r))
