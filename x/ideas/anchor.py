"""从 M38 原表与两张基图分别取得信号和严格下游矩阵。"""
from pathlib import Path
import sys
import json
import hashlib
import argparse

HERE=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("repo",nargs="?",type=Path,default=HERE.parents[1])
parser.add_argument("--write",action="store_true",help="重建 signals.json")
args=parser.parse_args()
ROOT=args.repo.resolve()
M38=ROOT/"experiments"/"M38"
if not (M38/"twin.py").is_file():
    parser.error("请提供 goldbach-notes 工作树路径，或仅运行 loops.py 重放便携数据")
sys.dont_write_bytecode=True
sys.path.insert(0,str(M38))
from twin import Twin, index

def instance(name, report):
    raw=(M38/(name+".bin")).read_bytes()
    world=Twin(report["n"],report["seed"],rematch=(name=="cross"))
    slots=report['coordinates']
    labels=[world.sites[j] for j in slots]
    if labels!=report['labels'] or raw[0]!=len(slots):
        raise ValueError("M38 字母表已改变")
    pairs=[(index(world.sites[j]),index(world.partners[j])+1) for j in slots]
    owner={x:i for i,pair in enumerate(pairs) for x in pair}
    mat=[[0]*len(slots) for _ in slots]
    for i,(a,b) in enumerate(pairs):
        if world.home[a-1] != world.home[b-1]:
            raise ValueError("两处的基准颜色不同")
        if world.home[a-1]!=2:
            continue
        for v in (a,b):
            t=world.arrows[v]
            while t:
                if t in owner:
                    mat[i][owner[t]]+=1
                t=world.arrows[t]
    return dict(name=name,n=report['n'],labels=labels,
                sha256=hashlib.sha256(raw).hexdigest(),bits_le=raw[1:].hex(),order_matrix=mat)

meta=json.loads((M38/"symbols.json").read_text(encoding="utf-8"))
records=[instance(name,row) for name,row in zip(("cell","join","cross"),meta)]
data=json.dumps(dict(origin="experiments/M38", cases=records), indent=2)+"\n"
dest=HERE/"signals.json"
if args.write:
    dest.write_text(data,encoding="utf-8")
elif dest.read_text(encoding="utf-8")!=data:
    raise ValueError("signals.json 与 M38 原表或原图不符")
else:
    print("M38 原表及严格下游矩阵均一致")
