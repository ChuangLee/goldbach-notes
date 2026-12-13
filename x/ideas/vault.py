"""本地灵感树。只读 Markdown，用标准库检索、核对或重建 JSONL。"""
import argparse
from fractions import Fraction as Q
from pathlib import Path
from math import prod
import json
import re

ROOT = Path(__file__).resolve().parent
INDEX = ROOT / "index.jsonl"
FIELDS = ("方向", "状态", "检索词", "核心", "失效边界", "下一步", "证据", "关联")
VALID = {"已有工具", "纸面结论", "充分条件", "局部排除", "待构造", "启发", "有限重放"}


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def parse(path):
    body = path.read_text(encoding="utf-8")
    hit = re.match(r"^# ([FGRN]\d{2})　(.+)$", body, re.M)
    require(hit and hit[1] == path.stem, f"{path.name} 标题与编号不符")
    rows = re.findall(r"^- \*\*([^*]+)\*\*　(.+)$", body, re.M)
    require(tuple(k for k, _ in rows) == FIELDS, f"{path.name} 字段有缺漏或重排")
    data = dict(rows)
    require(data['状态'] in VALID, f"{path.name} 状态未定义")
    require(data["方向"] == {"F":"正向", "N":"反例", "G":"反向", "R":"反向"}[hit[1][0]], f"{path.name} 方向错误")
    sources = []
    for item in data["证据"].split(" · "):
        source = re.fullmatch(r"\[([A-Z]\d+)\]\(\.\./SOURCES\.md#([a-z]\d+)\)", item)
        require(source and source[1].lower() == source[2], f"来源格式错误 {item}")
        sources.append(source[1])
    edges = []
    for item in data["关联"].split(" · "):
        edge = re.fullmatch(r"(\S+) \[([FGRN]\d{2})\]\(\2\.md\)", item)
        require(edge, f"关联格式错误 {item}")
        edges.append(dict(relation=edge[1], to=edge[2]))
    return dict(id=hit[1], title=hit[2], direction=data["方向"], status=data["状态"],
                grade={"待构造":"灵感", "启发":"灵感", "有限重放":"数值"}.get(data["状态"],"推过"),
                terms=data["检索词"].split(), claim=data["核心"], boundary=data["失效边界"],
                next=data["下一步"], sources=sources, edges=edges, incoming=[],
                path=path.relative_to(ROOT).as_posix(),
                notes=sorted(set(re.findall(r"\]\(\.\./(notes/[\w-]+\.md)\)", body))))


def collect():
    cards = [parse(p) for p in sorted((ROOT / "cards").glob("*.md"))]
    by_id = {c["id"]: c for c in cards}
    require(len(by_id) == len(cards) > 0, "卡片缺失或编号重复")
    for card in cards:
        for edge in card['edges']:
            require(edge["to"] in by_id, f"缺少 {edge['to']}")
            by_id[edge['to']]['incoming'].append({"relation": edge["relation"], "from": card["id"]})
    return cards


def check_links(cards):
    pages = {p.resolve(): p.read_text(encoding="utf-8") for p in ROOT.rglob("*.md")}
    linked = set()
    count = 0
    for page, body in pages.items():
        anchors = re.findall(r'<a id="([^"]+)">', body)
        require(len(anchors) == len(set(anchors)), f"{page.name} 锚点重复")
        require(body.count("$") % 2 == 0 and body.count("$$") % 2 == 0, f"{page.name} 数学分隔符")
        for url in re.findall(r"\]\(([^)]+)\)", body):
            if url.startswith("https://"):
                continue
            dest, _, fragment = url.partition("#")
            target = (page.parent / dest).resolve() if dest else page
            require(ROOT in target.parents and (target.is_file() or target == INDEX),
                    f"无效链接 {page.name} → {url}")
            if fragment:
                require(f'<a id="{fragment}">' in pages[target], f"无效锚点 {url}")
            if page == ROOT / "README.md":
                linked.add(target)
            count += 1
    for card in cards:
        require(ROOT / card['path'] in linked, f"入口漏掉 {card['id']}")
    return count


def examples():
    # 精确有理数例子，不扫描整数分拆。无穷支撑上的结论见笔记中的证明。
    def ratios(mass):
        require(sum(mass.values()) > 0 and min(mass.values()) >= 0, "权重不合法")
        raw = [sum(w * prod(k - i for i in range(j)) for k, w in mass.items()) for j in range(4)]
        return tuple(Q(b, a) for a, b in zip(raw, raw[1:]))
    require(ratios({0: 11, 1: 210, 3: 30, 4: 5}) == (Q(5,4), Q(3,4), Q(5,4)), "G02 极值分布")
    for d, expected in ((2, Q(3,128)), (3, Q(11,256))):
        actual = 1 - Q(5,4) + Q(5,4)*Q(3,4)*(2*d-1-Q(5,4))/(d*(d+1))
        require(actual == expected, "三阶界")
    require(ratios({1: 88, 2: 12, 3: 4, 4: 5}) == (Q(144,109), Q(3,4), Q(4,3)), "G04 阈值")
    require(ratios({1: 109, 3: 18, 5: 1}) == (Q(21,16), Q(16,21), Q(21,16)), "纯奇层")
    # 三种计数的精确阈值与两个显式算术例子。
    second = Q(5,6)*(1-Q(7,6)/3)
    require(second==Q(55,108), "两尺度下界")
    require(1-(1-second/2)*Q(4,3)==Q(1,162), "G10 一般预算")
    require(1-(1-second/2)*Q(7,6)==Q(169,1296), "G10 统一预算")
    require(1-(1-Q(5,6)**2/4)*Q(7,6)==Q(31,864), "G11 异侧版本")
    # 只取第一与第三项，验证单尺度界、两套极值和异侧低阶系数。
    t = Q(2,3)
    for tau in (Q(1,2), Q(1), Q(5,6), Q(12,19)):
        peak = 2+5*tau/6
        for k in (2,3,4):
            require(k*t**(k-2)+k*tau*(1-t**(k-1))/(k-1)<=peak, "G13 低阶")
        require(5*t**3+5*tau/4<=peak, "G13 高阶")
    require(1-Q(67,97)*Q(4,3)==Q(23,291), "G12 两项")
    for a,b,ratio,excess in ((52,15,Q(5,6),Q(30,67)),(5,1,Q(12,19),Q(1,3))):
        require(6*b*t/(a+3*b*t*t)==ratio and Q(2*b,a+b)==excess, "N01 取等分布")
    delta=Q(1,3)
    require((6-17*delta-delta**2)/(17-5*delta)==Q(1,69), "G13 同预算")
    t,tau=Q(6,7),Q(5,24)
    peak=max(((k*k//4)*t**(k-2)+k*tau*(1-t**(k-1)))/(k-1) for k in range(2,9))
    require(peak==Q(371747,336140) and (Q(81,4)*t**7+9*tau)/8<peak, "G12 异侧")
    require(1-(1-tau/Q(9,8))*Q(7,6)==Q(4,81), "G12 异侧两项")
    require(9*84035*t**4==tau*(2*863136+6*84035*t**5), "N01 异侧取等")
    require(3+13*5==5+21*3==68 and 13*21==4*68+1, "F19 二圈")
    for u,v,X,Y in ((7,11,47,29),(7,37,125,81)):
        total=3*u+5*v
        require((2*u+3*v,u+2*v)==(X,Y) and X+Y==total, "Farey 矩阵")
        require((5*X-3*total,2*total-3*X)==(u,v), "Farey 逆矩阵")
        dual=3*u*pow(u*v,-1,total)%total
        require((X*dual+1)%total==0, "标签交换对偶")
    for k in range(2,7):
        require((k//2)*(k-k//2)*Q(6,7)**(k-2)<=k-1, "异侧低阶检查")
    # 行列与和的边际。u 值由六个整数的显式分解给出。
    u = {5:0, 7:0, 9:1, 31:0, 33:1, 35:1}
    plus = [(5,33), (7,35), (9,31)]
    minus = [(5,35), (7,31), (9,33)]
    def observe(pairs):
        return tuple(sorted(fun(a,b) for a,b in pairs) for fun in
                     (lambda a,b:a, lambda a,b:b, lambda a,b:a+b))
    require(observe(plus) == observe(minus), "六格边际")
    require([u[a]+u[b] for a,b in plus+minus] == [1,1,1,1,0,2], "六格次数")
    require([prod((-1)**(u[a]*u[b]) for a,b in part) for part in (plus,minus)] == [1,-1], "六格符号")
    # 反对称三阶矩阵空间的平方，直接核对 9 × 9 个矩阵项。
    def skew(i,j,r,s):
        return int((r,s)==(i,j))-int((r,s)==(j,i))
    for a in range(3):
        for b in range(3):
            for c in range(3):
                for d in range(3):
                    lhs = sum(skew(i,j,a,c)*skew(i,j,b,d) for i,j in ((0,1),(0,2),(1,2)))
                    require(lhs == int(a==b and c==d) - int(a==d and b==c), "平方恒等式")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=("build","check","find"))
    parser.add_argument("query", nargs="?")
    args = parser.parse_args()
    cards = collect()
    if args.task == "find":
        if not args.query:
            parser.error("find 需要检索词")
        for card in cards:
            haystack = " ".join([card[k] for k in ("id","title","direction","status","grade")] + card["terms"])
            if args.query.casefold() in haystack.casefold():
                print(f"{card['path']}  {card['title']}  [{card['status']}]\n  {card['next']}")
        return
    count = check_links(cards)
    examples()
    data = "".join(json.dumps(c, ensure_ascii=False, separators=(",",":")) + "\n" for c in cards)
    if args.task == "build":
        INDEX.write_text(data, encoding="utf-8")
    require(INDEX.exists() and INDEX.read_text(encoding="utf-8")==data, "索引需运行 build 更新")
    print(f"{len(cards)} 张卡片，{sum(len(c['edges']) for c in cards)} 条有向关联，"
          f"{count} 个内部链接。索引与有限例子核对通过。")


if __name__ == "__main__":
    main()
