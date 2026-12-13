"""[A] 发现总账：每条发现一行，带直觉判断。RUN: python3 x/kg/findings.py -> x/kg/findings.jsonl, x/il/findings.il
行: id, kind(lit|read|world|method|upstream|rumour), cls(root|ledger|new|near|closed|dead|infra), bet(0-9: 改动前沿的把握), node(树节点), tool, src, read(一句读数或判断)"""
import json, pathlib
D = pathlib.Path(__file__).resolve().parent; ROOT = D.parents[1]
F = [  # id, kind, cls, bet, node, tool, src, read
("FM-II17","lit","new",7,"II17","type-I-II-criterion","arXiv:2407.14368","I(1/2)+II(nu>=.1663) => C^->0 ; nu* in [.1616,.1663]"),
("FM-I-alone","lit","dead",0,"FM21","type-I-II-criterion","arXiv:2407.14368","I(gamma<1) 加短 II 留出无素数的非负序列"),
("LL-1.9","lit","near",4,"A19","","arXiv:2606.05224","(1+1.9) 无条件 ; 1.894 Wu"),
("LL-1.4","lit","near",3,"A14","","arXiv:2606.05224","WEH(.999) => (1+1.4)"),
("LL-switch","lit","dead",0,"A14","","arXiv:2606.05224 sec 8","切换原理只给上界"),
("BG-siegel","lit","closed",0,"ZD","","arXiv:2607.27282","稀疏 HL => 无例外零点 ; GRH 已定理"),
("MM-siegel","lit","closed",0,"ZD","","arXiv:2112.11412","弱 Goldbach 渐近 => 无 Siegel 零点"),
("PA-7/12","lit","near",2,"EXC","","arXiv:2610.15559","E(X) << X^(7/12+eps)"),
("LL-Epm","lit","near",3,"EPM","","arXiv:2610.26756","quasi-RH Theta<11/12 => E+-(N) << N^(1/2) log^100 ; RH 已定理故成立"),
("GRV-avg","lit","near",3,"GRV","","Granville 2007","RH <=> 平均误差 x^(3/2+o(1)) ; mod q 版"),
("FFQ-largeq","lit","near",3,"FFQ","","arXiv:0912.1702; arXiv:1808.04001","q 大则函数域 Goldbach ; 水平过 1/2 来自几何"),
("DEN-half","lit","near",5,"DEN","","arXiv:2405.18576","相对密度 > 1/2 => A+A 含几乎全部偶数 ; 1/2 最优"),
("DEN-matomaki","lit","near",2,"DEN","","Matomaki","密度 alpha => A+A 下密度 >= e^-gamma alpha / loglog(1/alpha)"),
("TRF-example","lit","dead",0,"TRF","TRF","arXiv:2405.18576","密度 1-eps 的素数子集，和集漏正比例偶数"),
("RND-as","lit","near",1,"RND","","Cramer; Hawkins","随机模型里根 a.s. 成立"),
("TER-short","lit","near",2,"TER","","arXiv:1610.02017","三素数几乎相等 theta > 11/20"),
("KLO-levels","lit","near",4,"KLO","","BFI; Pascadi via arXiv:2606.05224","4/7 进下界筛 ; 3/5 只进上界筛"),
("GEH-6","lit","near",2,"GEH","","arXiv:2306.17769","GEH => 6 的大倍数 n : n 或 n-2 是两素数之和"),
("audit-holes","read","infra",0,"","","x/kg/holes.json","充分条件 15 , 两世界读数齐 1 ; G 无 N 对照 12 ; 开且无谓词 57"),
("lift-gap","read","new",6,"GADM","glift","x/il/audit-R14.il","x/ideas 双侧统计量与 x/rev 单侧权之间缺提升"),
("II-no-shadow","read","dead",0,"II17","price-LP","x/rev/gen/R14/ii_12.json","II 算子范数行 @2^12 = -.2123 ; 有限影子 >= 2^30"),
("tau-is-FM21","read","ledger",0,"FM21","price-LP","x/rev/gen/R12","tau* < 1 == FM21 的有限影子"),
("TRF-ledger","world","ledger",0,"TRFw","TRF","x/rev/gen/R15/trf_16.json","TRF == 粗层清零不补偿 ; d=1 行 10.7..40.6 倍容差"),
("glift-G14","read","new",6,"GLIFT","glift","x/rev/gen/R15/trf_16.json","G14 +.057 -> -.25..-.52 变号"),
("glift-identity","read","new",7,"GADM","glift","x/rev/gen/R15/trf_16.json","质量恒等式 1 -> .72...92 ; G 卡数据档 := 恒等式内的标号"),
("glift-row3-blind","read","ledger",0,"GLIFT","glift","x/rev/gen/R15/trf_16.json","G10 行 3 看不见 TRF : .096 -> .08...11"),
("axes-one-cap","read","new",6,"AX3","price-LP","x/il/intuit-R14.il","a 轴、第三项轴、例外密度轴 == cap 曲面的三个截面"),
("half-is-sign","read","new",5,"DENh","price-LP","x/il/intuit-R14.il","密度 1/2 == M-D 变号"),
("UP-graph","upstream","infra",0,"UPG","","x/kg/gp/tracks.json","1406 缺口 59 轨道 634 边 ; 汇点 arc-budget, exceptions, li-liu-spectral"),
("UP-T2-b1","upstream","new",6,"UPT2","type-I-II-criterion","x/kg/gp/gaps.jsonl","b1 带 n^.0625..n^.25 含 .1663 ; 六格里只 (1,1) 必要"),
("UP-1.7693","upstream","near",3,"A177","","x/kg/gp/gaps.jsonl","目标 (1+1.7693) 计数 >= .0005"),
("UP-balanced-chen","upstream","near",3,"UPBC","","x/kg/gp/gaps.jsonl","6k+4 几乎全是两个差 <= sqrt n 的 Chen 素数之和"),
("UP-modcert-insufficient","upstream","ledger",5,"UPG","price-LP","x/il/upstream.il","168 个模数证书 == I 型行逐模数版，任意档不够"),
("OA-chowla2","lit","new",6,"CH2","terminal-divisor-bins","OpenAI 2026-10 family 007; arXiv:2610.17090","两点 Chowla ; 搬到反射对则逐点杀 Liouville 世界"),
("OA-signed-restriction","method","new",6,"SRL","signed-restriction","OpenAI family 112","筛权 == 带符号宽 b 合取组合 ; 奇偶障碍的开关引理写法"),
("OA-tensor-price","method","new",5,"ATG","tensor-price","OpenAI 2026-12-11","cap*, tau*, 算子范数 == T_N 的三种价"),
("OA-ERH-dedekind","lit","new",4,"ERHD","price-LP","OpenAI 2026-12-11","Chebotarev 行成已知数据 ; 非阿贝尔行是新一类"),
("OA-abc-explicit","lit","closed",1,"ABCo","","OpenAI 2026-12-11","abc 显式上界 82 页 ; 本项目 ABC 已定理"),
("OA-schanuel","lit","closed",0,"","tensor-price","OpenAI 2026-12-11","Schanuel 经周期与单值 ; 与根无直接边"),
("OA-omega-9/4","method","near",3,"EDL","lower-bound-by-reduction","Scientific American 2026-12-01","下界经归约逼出指数 ; tau*, cap* 同型"),
("OA-zero-detector","method","closed",0,"","saturated-witness-zero-detector","OpenAI family 003","零点探测 Re s > 7/8 ; RH 已定理"),
("OA-instruments-other","method","near",1,"","","arXiv:2610.17090","Separated-weight interpolation, Triangular polynomial cells, Latent alphabet gadget, Shared-leg entropy inequality, hole relation"),
("mining-cards","method","infra",0,"","","arXiv:2610.17090","每结果至多三件工具 + 四档判定 => x/kg/instruments.jsonl"),
("ai-style","method","infra",0,"","ground-up-citation","arXiv:2611.16527","AI 引用 40% 在基础层 ; Jaccard .68 对 .37"),
("TCS-ETH","rumour","near",1,"TCSr","","聚合站","定宽 #SAT 次指数计数 ; 无原文"),
("TCS-VPVNP","rumour","near",1,"TCSr","","聚合站","VP != VNP ; 无原文"),
("restrict-lambda","read","ledger",0,"SRL","signed-restriction","x/rev/gen/R16/restrict_18.json","lambda 限制后 = 底噪 ; I 型可见 .0002"),
("restrict-parity-leak","read","new",5,"SRL","signed-restriction","x/rev/gen/R16/restrict_18.json","粗层上 1_P - 1_E2 仍有 .094 被 d in N^.25..N^.5 看见"),
("reflection-blind","read","new",7,"REFL","signed-restriction","x/rev/gen/R16/restrict_18.json","反射把除数行可见度 .129 -> .0003 ; 根的障碍在反射"),
]
TR = {  # 上游 59 轨道: cls, bet, why
"new": (5, "theta-reflection odd-character-interference frontier-type2-dyadic-matrix type2-dyadic-corner signed-factor-windows farey-inverse-sieve dyadic-reflection liouville-dilation rough-fifth-parity li-liu-spectral frontier-spatial-sinc-conjectures"),
"root": (2, "arc-budget minor-truncation bilinear-minor-dispersion vaughan-bilinear selberg-large-sieve-and-power-saving large-sieve-dispersion unconditional-circle-milestones wide-arc-signed-remainder frontier-medium-arc-scales ratios-conditional"),
"near": (2, "exceptions exception-density-bridge exceptional-set-four-sevenths linnik-all-range weak-chen-bounds finite-and-ternary-bridges"),
"closed": (0, "rh-strip-geometry rh-zero-blocks rh-euler-loss rh-residue-blocks rh-moving-weights rh-pair-errors rh-grh-windows rh-central-support frontier-grh-and-zero-chains character-arc-windows deuring-heilbronn-and-25b-cert"),
"ledger": (1, "modulus-certificates major-arc-model-assembly arc-perturbation rational-model bv-endpoint-split explicit-sieve-analytic-inputs explicit-skirt-inputs explicit-major-and-ten-billion series residues progressions"),
"infra": (0, "representations powers fourier integrals finite-rfc-second finite-rfc-third finite-rfc-fourth effective-threshold-bridge"),
"dead": (0, "frontier-moment-antispike deep-moment-refutation"),
}
UPB = {"frontier-type2-dyadic-matrix": 6, "type2-dyadic-corner": 6, "rough-fifth-parity": 6, "liouville-dilation": 6, "theta-reflection": 5, "dyadic-reflection": 5, "farey-inverse-sieve": 4, "signed-factor-windows": 4, "li-liu-spectral": 3, "odd-character-interference": 4, "frontier-spatial-sinc-conjectures": 3}
WHY = {"new": "两侧或双线性对象，不在 I 型数据的张成里", "root": "逐点小弧节省，与根等价", "near": "平均轴或加项轴上的近邻", "closed": "RH、GRH 已定理", "ledger": "大弧与 I 型档数据，任意精度留世界", "infra": "定义与搬运", "dead": "上游已反驳或退役"}
tracks = {t["id"]: t for t in json.load(open(D / "gp/tracks.json"))["tracks"]}; seen = set(); rows = []
for i, k, c, b, n, t, s, r in F: rows.append(dict(id=i, kind=k, cls=c, bet=b, node=n, tool=t, src=s, read=r))
for c, (b, ids) in TR.items():
    for i in ids.split():
        assert i in tracks and i not in seen, i; seen.add(i)
        rows.append(dict(id="gp:" + i, kind="upstream", cls=c, bet=UPB.get(i, b), node="", tool="", src="x/kg/gp/tracks.json", read=WHY[c] + " ; 缺口 %d" % tracks[i]["n"]))
assert seen == set(tracks), set(tracks) - seen
with open(D / "findings.jsonl", "w", encoding="utf-8") as f:
    for r in rows: f.write(json.dumps(r, ensure_ascii=False, separators=(",", ":")) + "\n")
L = ["# [A] 发现总账的行语言渲染。正本 x/kg/findings.jsonl，生成 x/kg/findings.py"]
for r in rows:
    L.append("> %s :: %s | why:%s | dep:%s" % (r["id"], r["cls"], r["read"].replace(" | ", " ; "), r["src"]) + (" | tool:" + r["tool"] if r["tool"] else ""))
    if r["bet"] >= 6: L.append("?%d %s => 前沿移动" % (r["bet"], r["id"]))
(ROOT / "x/il/findings.il").write_text("\n".join(L) + "\n", encoding="utf-8")
import collections; print(len(rows), dict(collections.Counter(r["cls"] for r in rows)), "bets>=6:", sum(1 for r in rows if r["bet"] >= 6))
