# X55 独立矩形分路　查新与使用位置

2026-12-16　按实际阅读分层。远端文献由独立分路复读，主机入库时 access 取 secondary。凡只见检索片段的条目未用作确定结论。以下链接中的页码是 PDF 页码。

## 直接使用

1. [Kumchev–Tolev, An invitation to additive prime number theory](https://arxiv.org/pdf/math/0412220#page=13)　第 13 页 §2.2 定理 8 及应用 (4.28) 的检索定位。任取固定对数节省，覆盖平方根以下的模数及剩余类最大值。这里 $W=A^{o(1)}$，只需 $d\mid W$。这不给出每个模 $W$ 剩余类主项。
2. [Tao, 254A Notes 4: Some sieve theory](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/comment-page-1/)　读式 (32)–(36)、定理 30、备注 31、定理 32 起首。取定理 30 的非负整段、$R=Y^{1/5}$。分母用指数为一的 Markov，容许省去许多素数或仅禁一类。定理 32 的最终同维假设不作套用。初查 [Ford 主页](https://ford126.web.illinois.edu/) 第 7 个讲义链接 [2023 讲义](https://ford126.web.illinois.edu/sieve2023.pdf#page=19) 网页工具两次未取到正文。
3. [Goldston–Pintz–Yıldırım, Primes in tuples I](https://arxiv.org/pdf/math/0508185#page=6)　第 6–7 页 (2.9)–(2.12)，另读第 2 页 (1.3)。截断广义 von Mangoldt 权为旧物，移到单个整数 $n=N-p$ 并取 $R=\sqrt n$、次数 2 的定价取本工程 X50。文中元组检测器本身不含这里的反向放大。
4. 本地依赖为 experiments/X50/RESULTS.md 第 2–5 节，式 (3) 第一项、(6)、(7) 的普通侧。读 budget.py 与 budget.json，用 python3 -B experiments/X50/budget.py 与原 JSON 逐字节对过。仅取 capacity_4_positive/4 的普通单纯形正部上界，未用四倍筛结论。x/kg/research-even.md (G) 及其后的边界处理给固定层到原点。x/kg/research-even-box.md 的容量控制只作比较。已读 x/kg/research-X50.md 首节、X52 全树分类、X53 前五节，M50/RESULTS.md 乘积三角、x/rev/gen/R4/spec.py、x/rev/tree.jsonl 的 SPEC 与 II17。R4 控制随机矩阵量级的谱，M50 的两类乘积图只在合数上作比较。本稿加入单点缺失到临界行数、共同列和大素数碰撞率的同一量词。
5. [Fox–Sudakov, Dependent Random Choice](https://arxiv.org/pdf/0909.3271#page=2)　第 2 页引理 2.1 及附近应用。先按共同邻居抽样是经典方法。这里用二部图双计数、增长的元组、模数碰撞筛选和带权列，不直接调用该引理结论。[Wigderson 讲义](https://ywigderson.math.ethz.ch/math/static/DependentRandomChoice.pdf#page=1) 只见 Kővári–Sós–Turán 与依赖随机选取的片段。
6. [Conlon–Fox–Sudakov, Hereditary quasirandomness without regularity](https://www.its.caltech.edu/~dconlon/hereditary.pdf#page=2)　正文开头、准随机性的尺度和 Chung–Graham–Wilson 题名脉络。固定四角部分只用两次 Cauchy，增长行数的判据并不由稠密图定理给出。

## 与结论接近，已检查范围差

* [Elsholtz, Multiplicative decomposability of shifted sets](https://www.math.tugraz.at/~elsholtz/WWW/papers/papers25ab%2B1.pdf#page=1)　读定理 1.11、备注 1.12、定理 1.13、备注 4.6 开头，另见[期刊摘要](https://academic.oup.com/blms/article-abstract/40/1/97/282000)。排除固定平移上最终相等的无限分解。这里每个有限矩形只是平移素数的一个子集，$N$ 随尺度变。
* [Elsholtz, Upper bounds for prime k-tuples of size log N](https://www.math.tugraz.at/~elsholtz/WWW/papers/papers07ktuplelogN.pdf#page=1)　读 $n+a_i$ 的根数、旧上界、定理 1、2、备注 2 及定理 1 证明的两步。定理 1 要 $k\ge c_1\log N$，本文 $r\asymp\log N/\log\log N$，而且斜率各异。定理 2 是二次幂平移加 Dedekind 拓展 RH 的特殊族。
* [Convergence of a series of Erdős](https://par.nsf.gov/servlets/purl/10527569#page=2)　读第 2 页猜想 1.3、定理 1.4 及前后说明。等斜率位移集合在 $[0,\log^2x]$，$k\le(\log\log x)^5$，其设想的绝对误差 $x^{1-\epsilon}$ 大于本稿候选矩形阈值。该文引用的随机筛模型不同于本稿只过 $W$ 再逐地址独立的对照。
* [Sum-product patterns in the shifted primes](https://arxiv.org/abs/2610.03417)　读题名与摘要。固定 $k$、$\mathbb P-1$ 中的 $x,x+y,\dots,x+ky,xy$。与固定 $N$ 的超额矩形无直接包含关系。
* [Tao–Ziegler, Polynomial patterns in the primes](https://arxiv.org/abs/1603.07817)、[Quantitative asymptotics for polynomial patterns in the primes](https://arxiv.org/abs/2405.12190)、[Prime values of linear forms and a quadratic form](https://arxiv.org/abs/2611.16062)　检索摘要。共同自由平移、固定多项式或范数型的结论不直接提供本稿高维同时命中上界。
* [Two-point Chowla and multiplicative functions at shifted primes](https://arxiv.org/abs/2612.15815)、[Multiplicative functions on shifted primes under a bilinear hypothesis](https://aixiv.online/abs/2612.03103)、[特征二固定平移](https://hexagonmath.org/pdf/2612.01583v1#page=1)、[Kloosterman 双线性式](https://link.springer.com/article/10.1007/s00039-026-00746-0)　检索摘要及片段。平移固定、条件输入、函数域和迹函数的约束分开。未借用其结论。
* [On the inverse Goldbach problem](https://arxiv.org/abs/2610.15758)、[Ford–Maynard](https://arxiv.org/abs/2407.14368)、[素数和平方和的加性分解](https://arxiv.org/abs/2610.20554)　检索摘要。保留大筛、较大筛及加权筛作为下一次比较，未把加性分解假设给反射矩形。
* [Kowalski 的 Euler 乘积与奇异级数](https://people.math.ethz.ch/~kowalski/singular-series-distribution.pdf#page=1)、[Leung 的等差列矩](https://www.degruyterbrill.com/document/doi/10.1515/forum-2024-0292/pdf?licenseType=open-access#page=2)、[Kedlaya 教材](https://kskedlaya.org/ant/chap-k-tuples.html)　检索片段，分别保留局部根数与均值、条件矩与教材入口。这里单独计算给定异斜率元组的奇异级数上界。
* [四环与准随机定向](https://arxiv.cnoctave.top/pdf/2611.15027#page=2)、[有限图四环形式化说明](https://gh.poscat.moe/TauCetiProject/TauCetiRoadmap/blob/main/TauCetiRoadmap/QuasirandomGraphs/README.md)、[UCSD 随机选择讲义](https://mathweb.ucsd.edu/~jverstra/262A-Notes6.pdf#page=1)、[Nested DRC](https://epubs.siam.org/doi/abs/10.1137/22M1483554?download=true&journalCode=sjdmec)　只看检索片段。DCR 与 KST 的既有架构不作为创新主张。
* 最初查单点传播时只看题录或检索摘要。[例外集综述](https://arxiv.org/abs/2607.27282)、[7/12 稿](https://arxiv.org/abs/2610.15559)、[指数和四次矩](https://arxiv.org/abs/2610.26756)、[加性能量](https://hexagonmath.org/pdf/2611.01316v2#page=1)、[密度等号](https://hexagonmath.org/pdf/2612.00171v1#page=1)、[Goldbach 素数分布](https://arxiv.cnoctave.top/pdf/2606.29559#page=1)、[两类 Jacobsthal](https://hexagonmath.org/pdf/2611.01457v1#page=2)、[模 53 覆盖](https://mathdiscoveries.org/results/goldbach-residue-coverings)、[双类缺口](https://github.com/solveathome/twin-primes/blob/main/paper/two-class-jacobsthal.md)、[研究平台](https://www.goldbach.tech/)。例外总数与任意模类覆盖均非这里的反证终点。旧[直接证明题录](https://arxiv.org/abs/2611.09007)据本地 X52 已撤，未引用结论。末轮检索的同名和异域误命中连同 URL 留在 index-more.json。
* 本地 prior 用 multiplicative energy、shifted primes、SPEC、Schatten、dependent random choice、multiplicative decomposition、common neighborhoods、2-adic。think idea 用乘法四环、低阶进位、单点全局矩形三句。早期模形式线已查 proofs/T14-modular-weights.md §§1–5，式 (4) 的奇数卷积和式 (5) 的模二检测都不足以直接断言双端非零，故切换。

## 下一轮

要核查的较强对象是在 $\asymp L/\ell$ 个异斜率线性式上，所有行同一个模 $W$ 余类且 $J\le r/\sqrt\ell$ 时，发生 $\exp(.08r)$ 次共同命中的元组比例。须保持逐 $N$，允许稀疏行类或稀疏尺度。全体元组的上界、固定 $k$ 误差、等斜率平移和全体素数的无限分解按四个任务分开。
