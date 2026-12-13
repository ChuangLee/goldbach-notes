"""双世界条件树。只读检索、证据链接核查和有符号投影的指定例子。"""
import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def verify_projection(n):
    require(n >= 10 and n % 6 == 4, "只检验模三分支")
    verts = range(2,n-1)
    div = {b: [i for i in range(2,b+1) if b%i==0] for b in verts}
    def arrow(r):
        x = n-r
        if r == 3:
            y = div[x][0]
            return y, (-1 if y<x else 1)
        if x%3 == 0:
            return 3,1
        if x%3 == 1:
            return x,1
        return next((i for i in div[x] if i%3==1),x),1
    arrows = {i:arrow(i) for i in verts}
    # 用四倍投影的整数行，逐行验证 H^2=4H。
    def row(i):
        sign, h = 1, {}
        for j in range(10):
            if j in (4,6,7,9):
                h[i] = h.get(i,0)+sign
            i, step = arrows[i]
            sign *= step
        return {i:a for i,a in h.items() if a}
    h = {i:row(i) for i in verts}
    for i,r in h.items():
        square = {}
        for j,a in r.items():
            for k,b in h[j].items():
                square[k]=square.get(k,0)+a*b
        require({j:a for j,a in square.items() if a}=={j:4*a for j,a in r.items()},f"{n} 非投影")
    pairs = [p for p in verts if p<=n-p and len(div[p])==len(div[n-p])==1]
    require(sum(h[i].get(i,0) for i in verts)==4*len(pairs),f"{n} 迹不符")
    reachable = {3}
    for _ in range(3):
        reachable |= {i for i in verts if reachable.intersection(div[n-i])}
    blocked = {i for p in pairs if 3 not in (p,n-p) for i in (p,n-p)}
    require(set(verts)-reachable==blocked,f"{n} 三步断点不符")
    return len(pairs)


def show(tree):
    print(tree["id"], tree["title"], tree["path"])
    for key,name in (("shared","共用"),("positive","有解侧"),("negative","无解侧"),
                     ("failure","边界"),("next","再走一步")):
        print(f"  {name}　{tree[key]}")
    print("  关联　",*tree["cards"],"  来源　",*tree["sources"])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("filter",nargs="?",help="编号、卡片、关键词或 check")
    query=parser.parse_args().filter
    branches=json.loads((HERE/"forks.json").read_text(encoding="utf-8"))
    if query!="check":
        for t in branches:
            if not query or query.casefold() in json.dumps(t,ensure_ascii=False).casefold():
                show(t)
        return
    cards={r["id"]:r for r in map(json.loads,(HERE/"index.jsonl").read_text(encoding="utf-8").splitlines())}
    seen=set()
    for b in branches:
        require(b["id"] not in seen and (HERE/b["path"]).is_file(), b["id"])
        seen.add(b["id"])
        for key in ("shared","positive","negative","failure","next","sources","parents","cards"):
            require(b[key],f"{b['id']} 缺 {key}")
        require(all(i in cards for i in b["parents"]),b["id"])
        for i in b["cards"]:
            card=cards[i]
            require(set(b["sources"])<=set(card["sources"]) and b["path"] in card["notes"],i)
    print("条件树、双向边界、文献指针一致",len(seen))
    print("指定例子的无序对数与有符号投影迹",[(n,verify_projection(n)) for n in (10,16,28,52,64,148)])


if __name__=="__main__":
    main()
