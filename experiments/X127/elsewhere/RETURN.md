# 同一条路又赢了，变化发生在哪里？

[灵感] 英语有 good–better–best。若只让比较级换根，最高级又接回 good，会得到 `*goodest`。这样的回头路在综合式形容词比较中很少见。巴斯克语恰有 on–hobe–on-en，另有 hobe-ren。[Bobaljik 书稿 §4.1.1，例 144](https://semantics.uchicago.edu/kennedy/classes/w11/comparatives/docs/bobaljik.pdf#page=128) 试把最高级另解为属格。可是异常已出现在中间一站。[Martin 博士论文表 1、例 124、139](https://dash.harvard.edu/server/api/core/bitstreams/35e7e2dd-c1a1-4e25-aa64-8598e2af7df4/content#page=111) 报告，英语中说罗宾汉是个 good thief 可以夸人品或偷技，换成 better thief 只剩偷技。巴斯克语四个词形都保留两义。两种异常的并置来自 Martin。多数语言只问过一至三人。

[灵感] 再看约 900 K 的钠。[加压时液→晶→液](https://link.springer.com/article/10.1007/s10909-022-02715-x)，第二次熔化时[液体比晶体还密，见 §1.5、图 5](https://www.pnas.org/doi/pdf/10.1073/pnas.2510213122)。我先猜，**回来的那一方，内部恰恰换得最厉害。** 香槟给出反例。

[数值] [Cohen 与 Harcourt 图 1](https://econ.laps.yorku.ca/files/2015/10/JEP_Cohen_Harcourt.pdf#page=5) 重述 Samuelson 的两种假想工艺。令 $x=1+r$，投入按距完工几期计息。A 全在两期前投入，成本 $7x^2$。B 分两次，成本 $6x+2x^3$。取 $x=1,\sqrt3,3$，两行是 $(7,21,63)$ 和 $(8,12\sqrt3,72)$。省钱的依次是 A、B、A。回来的 A 纹丝不动。B 的两笔成本份额却从 $(3/4,1/4)$ 换成 $(1/4,3/4)$。

## 把同一笔钱接成电路

[推过] 把每笔折算成本当电阻，工艺内串联，两路并联。电流更大的一路仍是 A、B、A。拿两端 $x=1,3$ 的路内热功率份额 $p^-,p^+$，用 $H=\sum_e\sqrt{p^-_ep^+_e}$ 量相似。原图 $H_A=1, H_B=\sqrt3/2$。

现在把 A 中 $R=7x^2$ 换成 $(R\parallel Rz)+(R\parallel R/z)$。比较 $z=1$ 和 $z=x^2/3$。元件数、接线相同，**每个 x 的端阻、两路电流、各路总热都完全相同**。因两段电阻是 $pR,qR$，其中 $p=z/(1+z),q=1-p$，四份热量占比为 $(p^2,pq,q^2,pq)$。两种参数下 $H_A$ 从 1 变成 $3/4$，跨过 $H_B$。再密的端口测量也答不出哪一路内部变得更多。

[推过] 有一种读法抵抗任何这样的替换。按[每棵生成树各边电导之积](https://rdlyons.pages.iu.edu/prbtree/book_online.pdf)给树赋权，按两端路径走 A 或 B 分组。树的路线概率等于分流份额，见该书练习 4.23，两支路仅共端点。原环里树走 A 必恰好删去 B 的一边，删哪条按那条的电阻分。于是同一句“走 A”，热量看自己，断点看对手。

每条电阻都是正单项式时，每棵树在中点的权为两端几何均值。把 [Nielsen 指数族重叠公式](https://www.lix.polytechnique.fr/~nielsen/FN-SIMBAD2013.pdf#page=7) 对两组各用一次。写 $O=I_A/I_B$，$H^T$ 比较各组内的整棵树，则

$$
\frac{H^T_A}{H^T_B}=\frac{O(\sqrt3)}{\sqrt{O(1)O(3)}}=\frac{\sqrt3}{2}.
$$

替换任一条单项式电阻，局部连通树总权为 $(1+z)^2/(zR^2)$，分离两端的二分森林总权为 $(1+z)^2/(zR)$。故两组总权同乘 $(1+z)^2/(zR)$。用 $z=x^2/3$ 每替一次，两组重叠都乘 $3/4$，可以同时任意小。**能从外面读出的是两种变动的相对大小，各自的相似度却读不出。** 把 B 两笔并作一个非单项式元件，两组各剩一棵树，比值立刻变 1。

[灵感] 回到词形。若两处异常都源于比较级本身，预期同方言内、同样接受 hobe 的人中，接受 on-en 的人比只用 hobe-ren 的人更常允许 hobea 评价贼的人品。限定两组都允许原级两义，用善良笨贼与残忍高手分开人品和偷技。若两组同样允许或次序相反，撤掉这条联动猜想。词形的三级没有给出指数权，预测只来自并存的两个异常。

[数值] `python3 -B experiments/X127/elsewhere/replay.py` 枚举五种网络的树，见[读数](observed.json)与[阅读记录](sources.jsonl)。
