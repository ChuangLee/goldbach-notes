# X102 · 放大观察范围时，谁制造了原问题里没有的规律

2026-12-16 [B] · [选题与独立评估](../../x/kg/research-X102.md) · [前例](../../x/kg/surveys/X102-observe.json) · [下一轮直接读](routes.json)

## 这一轮改变研究选择的结果

[推过] [DILATE](DILATE.md) 给出新的条件归约。固定偶数 N，把中段内至少四个素因子的合数按其素因子大小编码。逐个单位 u，取一批素数 p，看余数 $[up]_N$ 的编码相对小筛模型的偏差。只删 $p\mid[up]_N$ 的格。若大偏差乘数的加权总数满足 (D)，采用 GRH 和 [X93 归约](../X93/PAIRGAIN.md)，则每个充分大偶数在中段的有序双素表示数至少为奇异级数主项的 $.899201495316-o(1)$ 倍。**(D) 待证。** 现有全群均方只把相应量压到对数幂。

第一版不删格，独立两路同时找到反例。若 u 本身是素数，$up$ 就在中段，余数必是两素积。仅靠它们就足够把第一版的上界推翻。规定 $p\nmid[up]_N$ 后，目标里的 $u=N-b,\ pb<N$ 一格不丢。[一次实测](dilation.json)在 $N=262144$ 的缩小例里将超线者从 238 降到 16。该读数用一个坐标和缩小的小筛，回答删了什么。

[推过] [LIFTS](LIFTS.md) 把这种修正变成可以复用的运算。将模 N 的乘法与不越出区间的整数乘法写成两个算子级数。前后两种次序取商，谱完全相同，合数项的响应可以不同。乘上 3 再乘 5，或反过来，差别在模 16 的一行已经出现。它们在目标原件上全部相同。[独立反查](LIFTS.md)给出保留真行却有零谱的比较对象。若继续沿这一路，先问哪个工具能看出具体行的差异。

## 研究图

|要决定的事|得到的答案|打开|
|---|---|---|
|能否从两条同向的合数直线得到充分条件|[推过] GRH 下已算出一项非负碰撞总量的下界 $C_4/8$。若同一个数也是极限上界，就推出上述逐偶数结论。容许斜率间、因子层间偏差抵消|[TRACE](TRACE.md) · [独立复核](TRACE_REVIEW.md) · [比值前例](TRACE_PRIOR.md)|
|能否只管少量坏窗口|[推过] 把两段合数短词中相遇概率特别高的词对连边。若不共享起点的最大配对为 $o(X)$，阈值 $4\log X$ 即给逐偶数正下界。可以有 $X^{2-o(1)}$ 条边|[WORDS](WORDS.md) · [匹配数](ORDER_WEAK.md) · [阶数](MIRROR-WORDS.md)|
|一个短描述是否真的扔掉了地址|[推过] 同一批真合数地址上，改号可使所有短词重数不变而长词碰撞率相差多个幂。允许特选光滑权与高精度后，短词本身能还原几乎全部起点|[改号](ORDER.md) · [稀疏抽样](SPARSE_ORDER.md) · [地址恢复](DECODE_WORDS.md)|
|能否只留固定四阶|[推过] 可转成两张四阶间距表的有号内积条件，并先删掉整族低系数仿射关系。小尺度的原合数表没有显示所需的常数上界|[ONEORDER](ONEORDER.md) · [MIRROR](MIRROR.md) · [GRH 放大](MIRROR-LENG.md)|
|真实整数上，何时第一次可能有同读数不同双素|[证过] $d\le X^{2/3}$、读完整另一端且双向读，要求和的宽度 $>4[2,M]\sqrt{cX}+2[2,M]^2$。固定 M 的首项取等用 Schinzel H。临界尺度内不同的 0/1 表至少改动 576 格|[SPAN](SPAN.md) · [COUNT](COUNT.md) · [编码前例](SPAN_PRIOR.md)|
|容许厚窗时能否只抹掉一个指定的和|[推过] GRH 下可以。$|n+m-N|\le N^{1-\delta}$，$M\le N^\mu$，$\delta+\mu<1/10$，平衡区间及平方自由互素条件见原式。表权在零到二之间，其他和的双素行全不动。不能把这个操作限回单条和|[ADVERSARY §5](ADVERSARY.md) · [CAP2](CAP2.md) · [证书](ETA.md)|

各条充分条件可分开选用。正下界都涉及原始逐偶数问题，仍须攻下对应的算术假设。反例改变权、符号或选取子表，检验的是哪些观测足够。

## 复演与分路索引

~~~sh
python3 -B experiments/X102/verify.py
python3 -B experiments/X102/verify.py --full
python3 -B x/kg think run term:lift102
python3 -B x/kg think run term:dilate102
python3 -B x/kg prior X102-observe
~~~

Python 3.10+，完整复演另需 NumPy 与 SciPy。临时副本中复算 29 份数据，不改正本。程序检验有限恒等式、证书、地址选择和数值读数。解析论证见各稿。

* [同向合数路线](GUIDE.md) 连接 [PAIRS](PAIRS.md)、[SELBERG](SELBERG.md)、[KERNEL](KERNEL.md)、[SHORT](SHORT.md) 与 [RECTANGLE](RECTANGLE.md)，并保留 [RESONANCE](RESONANCE.md)、[PHASE](PHASE.md)、[HIGH_PHASE](HIGH_PHASE.md) 的反例。
* [原件恢复](DECODE.md)、[反向](LARGE.md)、[指定窗](WINDOW.md)、[细分](SCALE.md)、[查询代价](COST.md)、[临界素数图案](CLIQUE.md)、[可同时隐藏多少](PACK.md)。带密度帽的起点见 [CAPWINDOW](CAPWINDOW.md)，局部模型见 [COLOR](COLOR.md)、[ENDPOINT](ENDPOINT.md)。
* [半长点](HALF.md)、[右导数](SLOPE.md)、[非空](NONEMPTY.md)、[窄带](REAL.md)、[共同核](REVERSE.md)、[直接前例](PRIOR.md)。独立样本见 [LINES](LINES.md)、[RECIPROCAL](RECIPROCAL.md)、[CIRCLE](CIRCLE.md)、[TWOSCALE](TWOSCALE.md)、[RENEWAL](RENEWAL.md)。

**取舍。** 临界宽度和小数位冻结。优先查修正后的伸缩平均还会强迫哪些异常，或现成的估计能否辨别相同谱下的不同方向。参考 [R36](../R36/RESULTS.md) 的乘法和平移、[R38](../R38/RESULTS.md) 的辅助变量。
