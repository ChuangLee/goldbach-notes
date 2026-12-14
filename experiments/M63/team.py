"""Independent X26 role frames. Recompute the searches and checkers against the committed outputs."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path
import json
import sys
import window
import verify

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import atlas
import pulse


def forward():
    rows=window.scan()
    assert json.loads(json.dumps(rows))==verify.read('scan')
    return ['M59','il:ab706e','tool:M59-share'],f"常数 −1 用 {rows['-1']['bits']} 位。保留到 987 再逐素数分配，最后付到 {rows['high']['stats']['last']}。",'比较是否还能保持旧表的更多列。'


def reverse():
    n=verify.verify_floor()
    r=verify.read('floor')['samples']
    return ['M59','fact:M59-mask.wheel','fact:M59-share.proper'],f"{n} 段。固定 987 后 z=2162 最小步长 {r['old987']['bits']} 位，z=47 时 {r['47']['bits']} 位。",'让 T 增长时检查一批可同时改派的列。'


def opponent():
    verify.verify_reserve()
    verify.verify_words()
    w=verify.read('words')
    return ['M59','world:MF','fact:M59-mask.world'],f"十个最小因子不变，{len(w['strict']['columns'])} 个高位列实现 {w['masks']['count']} 个支持集合。",'锁住列和行的计数，再检验同址重叠。'


def worker(role):
    with closing(atlas.connect()) as db:view=pulse.frame(db,'window-price',role,16384)
    reads,say,next_step=dict(forward=forward,reverse=reverse,opponent=opponent)[role]()
    assert set(reads)<=view['cards'].keys()
    h=view['header']
    return dict(base=view['id'],view=view,role=role,limit=h['limit'],focus=h['focus'],
                reads=reads,grade='数值',say=say,next=next_step)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('use Python without -O')
    with ThreadPoolExecutor(3) as pool,closing(atlas.connect()) as db:
        doc=pulse.fuse(db,list(pool.map(worker,pulse.ROLES)))
    dest=HERE/'team.json'
    if '--write' in sys.argv:dest.write_text(pulse.encode(doc)+'\n')
    else:
        stored=json.loads(dest.read_text())
        for data in (doc,stored):
            for r in data['proposals'].values():r.pop('base')
        assert stored==doc
    print(pulse.encode(doc))
