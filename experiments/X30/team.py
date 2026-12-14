"""Three projections from the pre-existing X29 question, each with its own test."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from trial import HERE,json,vm
import atlas
import pulse


def read(name):
    return json.loads((HERE/(name+'.json')).read_text())


def work(role):
    reads=['il:f335c3',dict(forward='proc:X29-real',reverse='il:fd01eb',
                            opponent='fiber:X29-avoid')[role]]
    with closing(atlas.connect()) as db:
        view=pulse.frame_for_reads(db,'screen-control',role,reads)
    if role=='forward':
        r=read('repair')['opengrid']['stats']['real']
        say=f"双开放下限 {r['floor']}，超过单层与矩形 {r['wins']}/{r['sums']}，超过合并 {r['above_pooled']}。"
        nxt='在合并读数相同的组内比较第二个投影。'
    elif role=='reverse':
        r=read('join')['holdout']
        say=f"两份各自允许零的周期报告，合读后 {r['wins']}/{r['trials']} 次强迫正值，涉及 {r['separated']} 个偶数。"
        nxt='找能单独估计的行集、列集和安全容量。'
    else:
        r=read('product')['summary']['156']
        say=f"模 312 与 468 的乘积表超容量，在 {r['unknown_but_zero']} 例中仍能同时避开。"
        nxt='把乘积判据未决的情形交给全部切分，保留零解。'
    h=view['header']
    return dict(base=view['id'],role=role,limit=h['limit'],focus=h['focus'],
                reads=reads,grade='数值',say=say,next=nxt)


if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=3) as pool:
        answers=list(pool.map(work,pulse.ROLES))
    with closing(atlas.connect()) as db:
        out=pulse.fuse(db,answers)
    for entry in out['proposals'].values():
        del entry['base']
    print(pulse.encode(out))
