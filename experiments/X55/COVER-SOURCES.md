# X55 公分母与大素因子　外部对照

2026-12-16 [B] 独立分路。本稿和 cover-search.json 配套。后者按本次检索拆出命中的题名及 URL，混有数据库镜像与明显异题的题录，默认只看工具检索片段。正文实际读过的范围如下。主机转录时 access 为 secondary。

## 证明所用

* [Philippe Michel, Analytic Number Theory and Families of Automorphic L-functions](https://www.epfl.ch/labs/tan/wp-content/uploads/2018/10/Parkcitylectures.pdf#page=49)　核标题、版本 2006-05-24、Lecture 3 第 49 页定理 3.2 式 (3.5) 与本原特征说明。LARGE §3 只对素模非主特征用此式，所有相位系数只取二范数。[Kedlaya 的旧课件](https://kskedlaya.org/18.785/largesieve2.pdf) 和 [另一地址](https://kskedlaya.org/ant/chap-largesieve.html) 本轮未能读取。
* [Bettin–Chandee, Trilinear forms with Kloosterman fractions](https://arxiv.org/pdf/1502.00769#page=2)　核 PDF 第 2 页定理 1 式 (1.2)、$A$ 的区间约定及第 3 页备注 1。LARGE §5 的参数是 $\vartheta=N/2$ 和 $A\le PQ N^\epsilon/N$，三段系数通过 Mellin 先分开。未使用备注 1。另查[期刊记录](https://www.sciencedirect.com/science/article/pii/S0001870815304965)题录和 bcerr 中的 erratum、gap、large theta 组合。未对该定理内部证明作独立审计。
* [Tao, 254A Notes 8](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/)　读命题 18 的 (13)、(14) 与结论，命题 24 及证明开头、对 Siegel–Walfisz 的归因。COVER §6–7 取任意区间 $\Lambda$ 指数和，再去高幂及分部求和。这里的常数允许无效。[Notes 4](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/comment-page-1/) 定理 30 的读法见 SOURCES.md 第 2 条，COVER §§3、7 分别取至多两根或三根。
* [Berkeley 261 讲义](https://math.berkeley.edu/~reb/courses/261/50.pdf#page=2)　第 2 页引理 363 及练习 364，Cauchy 化 Hilbert。另核 [MathWorld](https://mathworld.wolfram.com/CauchyMatrix.html) 的正负号约定及 Hilbert 特例。[Utah 页面](https://www.math.utah.edu/~alberts/notes/cauchy-determinant-formula/c_det_formula/) Main Result 网页文本的分子下标与标准式不符，未取它作计算。COVER §8 的两个偏移都独立代入标准式。
* 其余解析输入为素数定理、Mertens 素数对数和与乘积、Stirling、Parseval、Poisson、Mellin 与初等调和求和。未使用假设性的素数元组公式或任何本项目 X50 容量数。

## 接近的上界与强版本

* [Pascadi, Sums of Kloosterman fractions and applications](https://arxiv.org/pdf/2611.34917#page=2)　读第 2–3 页定理 1.1、1.2 与推论 1.3、1.4、第 30 页定理 3.10 起首及其后分解、第 43 页推论 4.8 起首、第 48 页定理 5.2 式 (5.1)。定理 1.1 的平衡乘子只到长度的 $4/3$ 次方，定理 1.2 取无额外大乘子的三线性和，定理 3.10 和推论 4.8 中的 $|\vartheta|A/(PQ)$ 损失在本问题末段为常数级。定理 5.2 的 $|a|\le x/12$ 及末项也要核对。未从第 4 节更细的谱形式排除所有可重排使用的增益。
* [Bilinear forms with Kloosterman fractions and applications](https://arxiv.org/pdf/2601.00292#page=1)　第 1 页摘要及第 2 页引用 Bettin–Chandee 的引入段。[Trilinear Kloosterman fractions I](https://arxiv.org/pdf/2604.25177#page=1)　第 1 页摘要，重心在模数有固定因子。detstrong 中的其他行列式方程和卷积分布稿只核题录。尚待逐式比较大乘子、端点不平衡、系数可因式分解三条件同时出现的版本。
* [de la Bretèche–Pomerance–Tenenbaum, Products of ratios of consecutive integers](https://math.dartmouth.edu/~carlp/PDF/ABtemp.pdf#page=1)　核第 1 页定理 1.1、1.2、备注及转入第 2 页。它定义与本文极接近的两端最大素因子事件，那里取相邻 $n,n+1$，固定 $c<1/5$ 的双端 $>x^{1-c}$ 给上界。本文是随 $N$ 反射的 $n,N-n$，给不同范围的下界。以相邻整数的固定差代入本文 §5 时还可换用更强的小乘子估计，未作为本轮成果。
* [Wang–Zhu–Song, The (1 + 1.745928) Bound in Goldbach's Problem](https://arxiv.org/abs/2612.04863)　核摘要。该稿要求一端素数，另一端 $rq$，$r=1$ 或素数且 $r\le q^{0.745928}$。从总数读最大素因子仅约 $N^{1/1.745928-o(1)}$ 这一端，其余因子数条件较强。本稿允许两端余因子都为任意正奇数，并给正比例的原分拆。两种结论分别保留。[Zhang 的 (1+1.75) 页面](https://rz.edu.pl/html/goldbach-1plus1.75-theorem/) 核目录，未用其常数。
* [S. Kim, Two remarks on the largest prime factors of n and n+1](https://www.csun.edu/~sungjin/SJK_LPF1.pdf#page=1)　核第 1 页定理 1.1、1.2 及下页比例集合说明。[Wang 的三点次序](https://arxiv.org/abs/1706.02980)、[Yang I](https://arxiv.org/abs/2610.23280)、[Yang II](https://arxiv.org/abs/2611.25495)、[Yang 的二点相对大小及 T_c](https://arxiv.org/abs/2607.16032)、[Tao–Teräväinen 的模式](https://arxiv.org/abs/1904.05096) 核摘要。它们比较相对大小、近相等、模式及 $p-1$ 上的统计。[Tao 的后续说明](https://terrytao.wordpress.com/2025/12/01/quantitative-correlations-and-some-problems-on-prime-factors-of-consecutive-integers/comment-page-1/) 读 $\omega$ 的移位相关与大因子处理的段落。固定差、对数均值及模式次序都与本文量词分列。
* [Elliott, Acta Arithmetica 88](https://matwbn.icm.edu.pl/ksiazki/aa/aa88/aa8813.pdf#page=1)　读第 33–35 页定理 1 的设置及第 48 页式 (8) 附近。[早期章节](https://rexresearch1.com/ErdosMath/Analytic%20and%20Elementary%20Number%20Theory%20A%20Tribute%20to%20Mathematical%20Legend%20Paul%20Erdos.pdf#page=101) 核摘要及定理 OCR 片段。起初考虑用移位素数生成的乘法群和有理数分母，随后转向公分母的同一奇分拆二选一约束，未引用群结构结论。
* 本地对照用 X23-primes.predecessors 的摘要记录与版本指针，区分 $p-1$ 的 Poisson–Dirichlet 极限和任意偶数的反射。本轮未借用该定理。已用 think idea 取反射端最大素因子、CRT 重排的本地候选，并沿 prior 复查 X23-primes.predecessors、large prime factors。重排先给 $(1+\sqrt{17})/8$，后由 CRT 面积和乘法大筛依次取代。未把同一个旧条件的不同写法当独立验证。

## 检索边界

cover-search.json 的 newsearch、lcmsearch、coversearch、newdenom、nondiv 着眼移位素数公倍数、同一分拆至少一端整除、非约数和集、极小覆盖。检索常落入 Carmichael 函数、最小非约数、同余覆盖和固定单组最小公倍数。本稿逐分拆同一 $D$ 的量词与这些题录不同。roughden、coeffsum、nonfriable、twoshift、nonfriable2、lsstrong、simulp、mingp、min2 追大素因子、光滑数和二元加法。kloct、bcerr、detstrong、lsref、cauchy、pairPD 追公式、强版本与邻域。保留未覆盖的法文旧文、非公开预印本、异名最小公倍数问题、各国数据库，以及 2026 年新稿内部的可迁移引理。本轮没有获得全局首创性判定。
