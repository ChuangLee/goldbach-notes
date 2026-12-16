# X55 · 完整素因子表的树成本与上尾

[推过] 记 ln 为自然对数，log₂ 为二进制对数。X=2^n−1。对每个 1≤m≤X，依底数严格递增写成
$$
m=\prod_{i=1}^h p_i^{a_i},\qquad
w_i=1+\lfloor a_i\log_2p_i\rfloor,\qquad
W=\sum_i w_i,\qquad
H_n(m)=\frac1n\sum_i w_i\ln\frac n{w_i}.
$$
m=1 时用空表。按真实素数幂的位宽计价。H_n 的分母固定为输入档宽 n，故暂不按 W 做概率归一。

## 1. 两个结果

**位宽分布。** 对任意实数列 K→∞ 且 K=o(n/(ln n)²)，取 m 在 [1,X] 内均匀，或者在 (X/2,X] 内均匀。有
$$
\boxed{\quad
\ln\Pr\{H_n(m)\ge\ln K\}
=-K\left(\ln K+\tfrac12\ln\ln K-1-\tfrac12\ln(2\pi)+o(1)\right).
\quad} \tag{1}
$$
证明只用 Mertens 估计、独立抽样、实变估计和整数整除计数。先按位宽作尾估计，再接入有成本约束的计算。

**固定和上的完整表。** 给定任意 N，取所有满足 1≤x,N−x≤X 的整数地址。给两个完整分解表各自设置 H_n≤ln K，K 为整数且 K≥2。通过 [ENGINE.md §2](ENGINE.md) 的假设，可逐格精确给出两表的联合形状频数。形状为递增素数顺序中的 (w_i,a_i) 列表。另可取两端完整因子的任意统一可生成的算术或布尔约束，要求新约束端口总量 O(n ln(2K))。这样可在
$$
2^{O(n\ln(2K)/\sqrt{\ln n})}
$$
确定性时间和多项式空间中得到所有满足条件的入选地址数。频数逐格输出即可。若保留全部格子，合计与真实地址总量之差就是精确遗漏数。遗漏数绝对上界为两倍全档尾数，不需要双端独立性。K 满足 (1) 的条件时，只要 K→∞ 就可渐近使用其上界。

取 K=⌈(A+1)ln n/ln ln n⌉，其中 A>0 固定。得到对每个 N 都成立的完整表计数，漏项为 O(2^n/n^A)，时间指数 O(n ln ln n/√ln n)。入选表包括所有真素对，也许有合数地址遗漏。这里同时读到所有底数和重数。既有按 Y 分界的做法给精确的大素数表和一个未经拆分的余数。若改用固定正常数 K，入选域的时间指数回到 O(n/√ln n)，§4 另给任意小常数漏率的选择。

## 2. 两个 Mertens 估计和峰值积分

令
$$
\theta=\ln K+\tfrac12\ln\ln K-\tfrac12\ln(2\pi),
\qquad g(s)=s(1-\ln s),\qquad t\sim n/K .
$$
下文取 s_p=(log₂ p)/t，s∈J=[1/2,3/2]。在本范围 t≫(ln n)² 且 θ→∞。Mertens 的素数倒数和给出
$$
\sum_{1/2\le s_p\le v}\frac1p=\int_{1/2}^v\frac{ds}s+O(1/t)
\quad(1/2\le v\le 3/2).
$$
由分部求和、g(1)=1、g'(1)=0、g''(1)=−1，
$$
Z(t)=\sum_{s_p\in J}\frac{e^{\theta g(s_p)}}p
=\int_J e^{\theta g(s)}\frac{ds}s+O(e^\theta/t)
=(1+o(1))e^\theta\sqrt{\frac{2\pi}\theta}
=(1+o(1))K . \tag{2}
$$
最后的渐近可令 y=(s−1)√θ 后用高斯主导收敛，因 J 上 1−g(s)≫(s−1)²。带函数 s ln s 的同一式具有相同加法误差，两个函数的总变差均为 O(e^θ)。因此对概率权 e^{θg(s_p)}/(pZ(t))，
$$
\mathbb E(s_p\ln s_p)
=\frac{1}{Z(t)}\left(\int_J e^{\theta g(s)}\ln s\,ds+O(e^\theta/t)\right)
=o(\theta^{-5/4}). \tag{3}
$$
关键是 g'(s)=−ln s，积分等于 (e^{θg(1/2)}−e^{θg(3/2)})/θ。误差归一后为 O(√θ/t)，在 t≫(ln n)² 的范围确为所需的小量。(2) 还给 s_p 在概率下趋于 1 及 E s_p→1，因为 J 中任何远离 1 的闭子集有严格较小的 g 最大值。

## 3. 上界

取 t=n/K。设 h₀=⌊√(Kn)/ln n⌋。由素数整除计数及 Mertens，
$$
\Pr\{h\ge h_0\}\le
\frac{(\sum_{p\le X}1/p)^{h_0}}{h_0!}
\le \exp(-c\sqrt{Kn}) .
$$
这是全区均匀概率下的估计，限制在上半区至多乘 2。因 √(Kn)/(K ln K)→∞，可先丢掉此项。其余输入 W≤n+h₀。置
$$
Z_m=\sum_i g_+(w_i/t),\qquad g_+(u)=\max(g(u),0).
$$
若 H_n≥ln K，则
$$
Z_m\ge K\left(H_n+\frac Wn(1-\ln K)\right)
\ge K(1-h_0\ln K/n).
$$
注意 θ h₀ ln K/n=o(1)，故用指数参数 θ 时只损失 o(K) 的对数。

写 w(p,a)=1+⌊a log₂ p⌋，z(p,a)=g_+(w(p,a)/t)。展开指数乘积。每个素数只选一个实际重数，跨素数的整除概率不超过相应素数幂倒数之积。所以
$$
\mathbb E e^{\theta Z_m}
\le \prod_p\left(1+\sum_{a\ge1}\frac{e^{\theta z(p,a)}-1}{p^a}\right).
$$
该乘积对数至多 (1+o(1))K。分段说明如下。

* 若 a≥2 且 w(p,a)≤t/2，利用 g(1/2)<1 以及 Σ_{p,a≥2} p^(−a)<∞，得 o(K)。若 w>t/2，则 p^a≥2^(t/2−1)，将 p^(−a) 写成 p^(−a/4)p^(−3a/4)，后项可求和，故同样为 o(K)。
* 对 a=1、w≤t/2，用 e^{θz}−1≤θz e^{θg(1/2)}。由 Σ_{w(p,1)≤u} w(p,1)/p≪u，将 w/t 按二进制分段得 Σ_{w≤t/2}g(w/t)/p≪Σ_{j≥1}(j+1)2^−j≪1。故该段为 o(K)。w/t>3/2 时只计 w/t<e，素数倒数和 O(1)，指数至多 θg(3/2)，也是 o(K)。
* 在 J 段，w/t 与 s_p 差≤1/t，函数 g 的导数有界，指数因子至多多出 exp(O(θ/t))=1+o(1)。端点移动部分也只有 O(e^θ/t) 或更小。用 (2) 得至多 (1+o(1))K。

最后用 Markov，不含 h₀ 以上项的概率上界为 exp(−θK+K+o(K))。加回高 h 项仍成立。这个证明同时覆盖任意子区间所含的绝对次数上界。


## 4. 下界和一个固定漏率估计

令 δ=θ^(-5/4)，K'=K(1+δ)，t=n/K'。用 (2) 的权独立抽取素数 p，定义 s=(log₂ p)/t。令 ℓ 为前缀积 P=p₁...p_ℓ 首次超过 X/2^(3t/2) 的时刻。因 1/2≤s≤3/2，有 ℓ≤⌈2K'⌉，P≤X，且
$$
 K'-2\le\sum_{i\le\ell}s_i\le K'.
$$
以趋于一的概率有下列三个条件同时成立。

1. 前 ⌈2K'⌉ 项互异。单项最大概率至多 O(√θ·2^(−t/2))，由并合界即得。
2. ℓ=(1+o(1))K。因 s 有界，E s→1，中心化前缀和的最大值为 o(K)，由 Kolmogorov 最大不等式即得。
3. |Σ_{i≤ℓ}s_i ln s_i|≤Kδ/4。均值由 (3) 控制，同一最大不等式给中心化部分越过 Kδ/8 的概率 O(1/(Kδ²))=o(1)。

可固定确定性的趋零窗口使第二条成立。例如令 |ℓ/K−1|≤10(|E s−1|+δ+K^(−1/4))。以下只要求停时前互异，因而这些好前缀本身可逐条赋予停时概率，总和 1−o(1)。

对一个好前缀，取整数 r∈(X/(2P),X/P]。至少有 X/(4P) 个选择，每个 m=Pr 位于上半区。p_i 在 m 的对应素数幂位宽≥log₂ p_i，并且 ≤3t+1，因为 r≤2^(3t/2)。函数 w ln(n/w) 在 w<n/e 上递增，所以重叠于前缀的素因子在补上余数后也不会减少下式的贡献。其余叶贡献非负。故
$$
H_n(m)\ge
\frac1{K'}\left(\ln K'\sum_{i\le\ell}s_i-
     \sum_{i\le\ell}s_i\ln s_i\right)
\ge\ln K .
$$
这里 ln K'−ln K∼δ，且 ln K/K=o(δ)。

余下是每个 m 对应的前缀重数。记好前缀 π 的停时概率为 p(π)。因 Σ_i g(s_i)≤K'+Kδ/4 且 θδ=o(1)，
$$
\frac1P=p(\pi)\,Z(t)^\ell\exp\left(-\theta\sum_i g(s_i)\right)
\ge p(\pi)\,Z(t)^\ell\exp(-\theta K-o(K)).
$$
若 m 由长 ℓ 的某个前缀产生，它在 J 内的不同素因子至多 ℓ+3 个，因为 r≤2^(3t/2)，而每个候选素因子都至少 2^(t/2)。于是固定 ℓ 对应的有序前缀至多 (ℓ+3)! 种，余数 r 总是唯一。逐长度除去该重数，再除去至多 ⌈2K'⌉ 个长度的代价。由 Stirling 在全部好长度上一致有
$$
\ln\frac{Z(t)^\ell}{(\ell+3)!}
=\ell(1+\ln(Z(t)/\ell))+o(K)=K+o(K).
$$
将所有好前缀求和得到上半区中至少 X exp(−θK+K+o(K)) 个不同整数。这证明 (1)。

若只求固定的任意小漏率，可由第一矩
$$
\mathbb E H_n\le\frac1n\sum_{p^a\le X}\frac{w(p,a)\ln(n/w(p,a))}{p^a}=O(1)
$$
直接用 Markov。该界沿用 §3 的二进制分段，因为 Σ_{w(p,a)≤u} w(p,a)/p^a≪u。固定 K 足够大，便可使任意固定和的遗漏绝对数≤ε·2^n。

## 5. 从位宽到完整表网络

(1) 的量是乘积树的位宽成本。h 不同素数给 (h+1)!≤m，故 h≤h_max=O(n/ln n)。每个 p_i≥2，有 Σ a_i≤n，Σ w_i≤n+h≤2n。按正整数合成枚举全部 (w_i,a_i) 有序形状，数目至多
$$
1+\sum_{h=1}^{h_{\max}}\binom{2n}{h}\binom nh
\le 2^{O(n\ln\ln n/\ln n)} .
$$
对每个形状直接比较整数 n^W 与 K^n Π w_i^{w_i} 决定 H_n≤ln K。重复两侧各一份，有序形状总数仍满足同阶估计。空表对应 1，单独处理。

在固定形状中，为 p_i 和 p_i^{a_i} 同取 w_i 位。检查素性、相邻严格递增、幂等于指定结果、幂的首位为 1。只需 a_i≤w_i 的分支。[Ye 引理 5(a)](https://arxiv.org/pdf/2612.17764#page=13) 用二进制幂的前缀宽度总和 O(w_i) 给精确幂唯一延拓。它的代价独立于 a_i。这里 a_i 已在外循环固定。将各幂值按权重 w_i 做最优二叉乘积树。每个内部结点位宽取叶宽之和，其全部内部位宽和等于 Σ_i w_i depth_i。用长度 ceil(log₂(W/w_i)) 的前缀码即可得到
$$
\sum_i w_i\operatorname{depth}_i
\le W+\sum_iw_i\log_2(W/w_i)
=W+W\log_2(W/n)+nH_n/\ln 2 .
$$
使用 Huffman 树只会减少成本。一个叶时内部位宽为零。全体相邻比较、乘方和素性门的端口共 O(n)。最终根值约束为 m 的真地址，两个根值加和等于 N。[ENGINE.md §2](ENGINE.md) 处理全网。这一步不为每个 p_i 重复执行一遍 n 位的素性检查。每个 m 的分解由唯一分解定理给出且仅有一种，从而无需除重。按形状先后输出，工作空间仍为多项式。

反面也可精确说出。任何以各幂为叶、内部宽度为叶宽之和的逐次二叉乘积树，均有 Σ w_i depth_i ≥ Σ w_i log₂(W/w_i)，由 Kraft 不等式及熵下界。因 |W log₂(W/n)|=O(n)，在此模型内主量为 nH_n/ln 2，加性误差 O(n)。若只要求删掉 2^n/n^A 个输入，(1) 给出阈值 H_n=ln ln n−ln ln ln n+ln A+o(1)。这是对 H_n 的阈值，树的加性误差仍在。

## 6. 来源范围

位宽树下界已有 [Tulsyan 定理 6.2](https://hexagonmath.org/pdf/2611.00116v1#page=6)。按真实权重 a_i ln p_i/ln m 作 Shannon 熵和 Poisson–Dirichlet 类比也有公开讨论，见 [相关综述](https://grandchallenge.ai/MATH-PROGRAMME/PRIME_INFORMATION_GEOMETRY/) 与 [Granville](https://dms.umontreal.ca/~andrew/PDF/primedivisors.pdf#page=2)。本文的对象采用整数位宽和固定 n，处理增长阈值的有限整数尾及固定和两端的算术计数。原文读数与查重范围见 [readings.json](readings.json)。

## 7. 实际地址与对照

[数值] 运行 `python3 -B entropy.py > entropy.json`。n=12、16、19、21 时完整分解形状分别为 539、2544、7386、14520 种。逐形状核对最优二叉树与熵的上下界。n=12 还从递增素数和幂指数独立生成每个地址，恰一次。n=21 的 2097151 个整数中，K=2、3、4、5 分别漏 1326977、534103、120146、16969 个。若错误地按重复次数把同一素数展开为多片叶，n=21、K=2 的首次判定差异在 16，实际单叶宽 5，展开后四个叶各宽 2。

固定 N=2097150，2097149 个有序地址有 47798 个真素对，K=2 的两端入选域共 404614 个地址，保留全部 47798 对。右端在模 210 的各同余类内循环挪一位，保持单端完整形状频数，真素对变为 40640。另取 N=3145730，原真素对 10864，轮换后 11434。有限计数均以直接分解核验，未实际运行大规模张量收缩。

对连续积分另取 ln K=4、16、64、256、1024。式 (2) 中积分与 K 的比值在最后一例为 0.9992053，式 (3) 中乘 ln s 的积分和边界式在按 e^θ 缩放后差值均小于 10^−11。此检验针对积分和代数变换。渐近尾率来自 §2–4 的证明。

## 8. 固定和真素数补数的同一条尾

[推过] 这次只在每一个 N 的真实素数补数表上计数。令 I=(X/2,X]，
$$
 B_N(K)=\#\{m\in I\cap\mathbb Z:N-m\in I\cap\mathbb P,\ H_n(m)\ge\ln K\}.
$$
在 §1 的 K 范围内，对所有 N 一致有
$$
 B_N(K)\le\frac X{\ln X}\exp(-\theta K+K+o(K)).
 \tag{4}
$$
若 K→∞，K=o(√(n/ln n))，则对 [1.5X,1.65X] 中除 o(X) 个外的全部偶数 N，
$$
 \boxed{\quad B_N(K)=\frac X{\ln X}\exp(-\theta K+K+o(K)).\quad}
 \tag{5}
$$
(5) 给的是对数精度，不要求指数内误差为 o(1)。上下界都不假设任何关于例外实零点的结论。

### 8.1 上界只用长度足够的进展

沿用 §3 的 h₀、t=n/K 和 z(p,a)。h>h₀ 的绝对数 ≪X exp(−c√(Kn))，即使与 X/ln X 为基准比较也可忽略。对其余满足门限的 m，取 z>0 的全部素数幂。若这些叶的总宽 W₊ 超过 n−t，按宽由大到小删去最短的首段，使剩余宽≤n−t。每片正权叶宽<et，故删除的宽度至多 h₀+(1+e)t。由于 z/w=(1−ln(w/t))/t 递减，删除的总 z 占比至多删除宽度的占比
$$
 O(h_0/n+1/K).
$$
未超限时一片也不删。因 θ(h₀/n+1/K)=o(1)，剩余叶的 z 总和至少 K−o(K/θ)。它们的任意子集乘积 d 均不超过 2^{n−t}。置
$$
 b(d)=\prod_{p^a\parallel d}(e^{\theta z(p,a)}-1)\ge0 .
$$
在剩余叶上展开指数乘积便得
$$
 \sum_{\substack{d\mid m\\d\le 2^{n-t}}} b(d)
 \ge \exp(\theta K-o(K)).
$$
这里的选择随每个真实 m 独立进行。扩成全部小 d 是对非负和取上界。

对固定 d，N−m 必须为 N mod d 的素数。若 (N,d)>1，该素数≤d<X/2，在此区间没有贡献。若既约，Brun–Titchmarsh 上界 ≪X/(φ(d) ln(X/d))≪K X/(φ(d)ln X)。也可直接使用 [ENGINE.md §4](ENGINE.md) 的 Selberg 平方。进展长 H≍X/d，取 z₀=⌊H^(1/4)⌋，只用与 d 互素的平方自由筛模，每个模只有一个根，主分母 G_d 满足 G_d·d/φ(d)≥G₁≫ln H。因为每个筛模可唯一写作 rad(d) 的一个除数乘以与 d 互素的部分。平方展开的余项 O(z₀²) 可吸收。

于是
$$
 B_N(K)\ll X e^{-c\sqrt{Kn}}
 +\frac{K X}{\ln X} e^{-\theta K+o(K)}
 \prod_p\left(1+\sum_{a\ge1}\frac{e^{\theta z(p,a)}-1}{\varphi(p^a)}\right).
$$
§3 的每段估计照用。峰值 J 内的 p 指数大，p/(p−1)=1+o(1)，其他段至多多乘 2，仍为 o(K)。整个积的对数至多 K+o(K)。吸收 K 前因子即得 (4)。

### 8.2 生成许多带长末段的整数

按 §4 的参数 K' 和 t=n/K' 抽同一列素数。这次令首次超过 X/2^(2t) 的积为 P。于是
$$
 X2^{-2t}<P\le X2^{-t/2},\qquad
 K'-3\le\sum_{i\le\ell} s_i\le K'.
$$
取所有奇 r 使 m=Pr∈J₀=[.75X,.875X]。每个前缀有 ≍X/P 个选择，皆≥常数乘 2^(t/2)。这些素数 p_i 也全为奇数。按照 §4 的同一好前缀条件，所有 m 都有 H_n(m)≥ln K，因合并余数后对应叶宽仍至多 3.5t+1。对固定好长度 ℓ，每个整数的有序前缀数≤(ℓ+4)!，因为 r≤2^(2t)。给每条前缀产生的每个 m 相同权 1/(⌈2K'⌉(ℓ+4)!)，对各前缀和长度叠加得到 0≤ν(m)≤1。由 §4 计算，
$$
 M=\sum_m\nu(m)\ge X\exp(-\theta K+K-o(K)).
 \tag{6}
$$
ν 的支集全为 J₀ 内的奇数，且由许多步长为 2P 的长进展以常权组成。这里没有提前读取 N−m 的素性。

### 8.3 逐段校验傅里叶界

置 B=K ln K+ln n，R=exp(√(tB))。当前 K 范围保证 B=o(t)，故 ln R≫B 且 B/ln R→0、ln R=o(t)。所有前缀素数都超过 R。记
$$
 f(y)=1_{\mathbb P\cap I}(y)-2\,1_{y\in I,\ y\ \mathrm{odd}}/\ln y ,
 \qquad
 \widehat u(\alpha)=\sum_z u(z)e^{2\pi i z\alpha},
$$
其中 f 在 I 外取零。要证
$$
 \sum_N|(\nu*f)(N)|^2
 =\int_0^1|\widehat\nu(\alpha)\widehat f(\alpha)|^2d\alpha
 =o(XM^2/(\ln X)^2).
 \tag{7}
$$
主弧为所有既约分数 a/q，q≤R，半宽 R/X。它们两两不交。

* 在余集上，[Tao 254A Notes 8 命题 18](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/) 取 δ=exp(−3B)，得到 |f̂|≪X exp(−2B)。理由是命题所迫的小分母、距离乘 X 均为 exp(O(B))，小于 R。真素幂可直接去掉，奇数对照项用等比和及分部求和。利用 ∫|ν̂|²≤M 和 (6)，贡献 ≪X² M exp(−4B)=o(XM²/(ln X)²)。
* 对 3≤q≤R 写 α=a/q+β。因 (P,q)=1，2Pa/q 与整数的距离≥1/q。扰动 |2Pβ|≤2R·2^(−t/2)=o(1/R)。在一个前缀的全部奇 r 上相位构成等比列，和的模≪R。除以该列长度后再按原权加起来，得 |ν̂|≪M R·2^(−t/2)。由 ∫|f̂|²≪X/ln X，贡献满足 (7)。
* q=1 或 2 时，若 n²/X<|β|≤R/X，同一列和的模 ≪1/(P|β|)，从而 |ν̂|≪M/(X|β|)。配 |f̂|≪X/ln X 对 β 积分，贡献 ≪XM²/(n²(ln X)²)。
* 余下 |β|≤n²/X，使用普通素数定理的误差 O(X exp(−c√ln X))，与奇数上的 2/ln y 作分部求和比较，得 |f̂|≪n²X exp(−c'√ln X)。因为两项都支持奇数，1/2 的弧只变一个符号。配 |ν̂|≤M 后同样给 (7)。

在所取的每个偶 N 上，m∈J₀ 自动有 N−m∈I，且 N−m 为奇数。故对照项卷积为 (2+o(1))M/ln X。由 (7) 和 Markov，除 o(X) 个目标外，实际素数卷积至少 M/ln X。ν≤1 且只支持合格整数，故 (6) 给 (5) 的下界。(4) 给上界。

### 8.4 固定和的后果

当 K=⌈(1+ε)ln n/ln ln n⌉，ε>0 固定，(4) 对每个 N 给 B_N(K)≤X/(ln X)^(2+ε+o(1))。取 K=⌊(1−ε)ln n/ln ln n⌋，0<ε<1 固定，则 (5) 对几乎所有 N 给 B_N(K)=X/(ln X)^(2−ε+o(1))。从而相对于预期素对的 X/(ln X)² 尺度，真实表中的高成本地址数在这一门限附近换阶。若将这些地址上的读数绝对值统一限制为 1，便可用 (4) 逐 N 控制删掉它们带来的总误差。真正允许任意振幅时，还需单独估计读数的权。


## 9. 高成本地址可带的全部除数权

[推过] 进一步把 §8 的计数改为对手可分配的最大总权。固定 C>0，取 K=(C+o(1))ln n/ln ln n。设 Y=exp(n^.4)，D=X/Y。令 A 为 (4) 所数的真实地址集，A_d=#{m∈A:d|m}。那么
$$
 \mathcal E_N=\sum_{d\le D}d A_d^2
 \le X^2 n^{-C-1+o(1)}\quad \text{对每个 }N,
 \qquad
 \mathcal E_N=X^2 n^{-C-1+o(1)}
 \quad \text{对 §8 区间的几乎所有偶 }N .
 \tag{8}
$$
这里也可取 Y=exp((ln X)^.4)。d 无平方自由限制。精确对偶为
$$
 \sup_{\sum c_d^2/d\le E}\ \sum_{m\in A}
 \left|\sum_{\substack{d\mid m\\d\le D}}c_d\right|
 =\sqrt{E\,\mathcal E_N}.
 \tag{9}
$$
上界由三角不等式与 Cauchy–Schwarz，下界取非负 c_d 正比于 d A_d。若 E=n^a，相对于 X/(ln X)^2 的临界常数为 C=a+3。C>a+3 时逐 N 可忽略，C<a+3 时几乎所有 N 都能超过该尺度，等号边界未由 (8) 决定。

### 9.1 上界

按 §8.1 的单根筛，对 d≤D，
$$
 dA_d\ll X\frac{d}{\varphi(d)\ln(X/d)}
 \ll \frac{X\ln n}{\ln(X/d)}.
$$
所以
$$
 \mathcal E_N\ll X\ln n\sum_{m\in A}\sum_{\substack{d\mid m\\d\le D}}\frac1{\ln(X/d)}.
$$
设 r=m/d，则 r≥Y/2 且 ln(X/d)≥ln r。按 ln r∈[v,2v) 分段，v=2^j ln(Y/2)≤ln X，共 O(ln n) 段。只需证明每段的
$$
 V(v)=\frac1v\sum_{m\in A}\sum_{\substack{r\mid m\\r\le e^{2v}}}1
 \ll X n^{-C-1+o(1)} .
$$
h>h₀ 的尾用 §3 及 Σ_{m≤X}τ(m)²≤Σ_{m≤X}τ₄(m)≪X(ln X)^3 作 Cauchy–Schwarz 后小于任何固定对数幂的要求。

对其余 m，复用 §8.1 的非负展开，把该处的筛模改记为 l，保留 l≤2^(n−t)。对 l|m 写 m=lb，H=X/l。每个 r|m 可分解成 r=r₁r₂，r₁|l，r₂|b，且 r₂≤e^(2v)。因 b≤H，把 r₂>√H 换成 b/r₂ 后，
$$
 \sum_{\substack{r\mid m\\r\le e^{2v}}}1
 \le 2\tau(l)\sum_{\substack{u\mid b\\u\le \min(\sqrt H,e^{2v})}}1 .
$$
对每个 u 再用 §8.1 于模 lu。此时 ln(X/(lu))≥(ln H)/2，且 φ(lu)≥φ(l)φ(u)。由 Σ_{u≤U}1/φ(u)≪ln(2U)，相应的素数计数总量除以 v 后至多
$$
 \ll\frac{X\,\tau(l)}{\varphi(l)\ln H}\cdot\frac{\min(\ln H,v)}v
 \ll \frac{K X\,\tau(l)}{\varphi(l)\ln X}.
$$
最后
$$
 \sum_l\frac{b(l)\tau(l)}{\varphi(l)}
 \le \prod_p\left(1+\sum_{a\ge1}
 \frac{(a+1)(e^{\theta z(p,a)}-1)}{\varphi(p^a)}\right)
 \le\exp(2K+o(K)).
$$
证明同 §3，在 a≥2 的几何尾界中加一个 a+1 仍收敛。由 §8.1 所需的除量 exp(θK−o(K))，以及 θK=(C+o(1))ln n、K=o(ln n)，便得 V(v) 的界。上述 1/φ 的部分和也可直接用 u/φ(u)=Σ_{d|u}μ²(d)/φ(d) 求和。

### 9.2 下界的多份除数

沿用 §8.2 的好前缀，记不同乘积的集合为 𝒫。每个 P 自身已满足 H_n(P)≥ln K，因为 §4 的前缀和证明无须乘余数。这里还需调和计数
$$
 \sum_{P\in\mathcal P}\frac1P\le n^{-C+o(1)} .
$$
确实每个 P 是不同素数的乘积，其 s_p 在 J 内，且 Σ_{p|P}g(s_p)≥K−o(K)，由停时前缀的两个和直接得出。故
$$
 \sum_{P\in\mathcal P}\frac1P
 \le e^{-\theta(K-o(K))}
 \prod_{s_p\in J}\left(1+\frac{e^{\theta g(s_p)}}p\right)
 \le n^{-C+o(1)} .
$$
取 R=n^B，B 为依 C 的充分大常数，Z₀=2^(t/4)。取集合 𝒰 为所有 u≤Z₀、素因子均>R 的整数，包括 1。则
$$
 n^{1-o(1)}\le\sum_{u\in\mathcal U}\frac1u\le O(n).
$$
下界可仅用 R<p≤Z₀^(1/3) 中素数的平方自由积。全部积的倒数和为 Π(1+1/p)≍ln Z₀/ln R。以倒数归一后，积的对数期望为 Σ ln p/(p+1)≤(ln Z₀)/3+O(1)。Markov 保留至少一半。由于 P 的素因子均≥2^(t/2)，d=Pu 唯一确定 P,u，且 d≤X 2^(−t/4)≤D。于是
$$
 \mathcal D=\{Pu:P\in\mathcal P,\ u\in\mathcal U\}
 \quad\text{满足}\quad
 \sum_{d\in\mathcal D}\frac1d\le n^{1-C+o(1)} .
 \tag{10}
$$

### 9.3 使用同一段真实地址

对 §8.2 的 ν，取
$$
 \nu_*(m)=\nu(m)\sum_{\substack{u\in\mathcal U\\u\mid m}}1 .
$$
每个前缀的奇数 r 改为奇数倍 u r'。因 (P,u)=1、u 奇，余数计数分别为 ≍X/(Pu)≥常数乘 2^(t/4)。故质量 M_*≥X n^{1-C+o(1)}，且 Σ ν_*²≤Σ τ²≪X n³。对每个固定 P，原来归一后的全部排列贡献≤1，所以逐项有
$$
 \nu_*(m)\le 1_{\{m\in J_0,\ H_n(m)\ge\ln K\}}
            \sum_{\substack{d\in\mathcal D\\d\mid m}}1 .
$$
将 §8.3 应用于这份权。模数分母 3≤q≤R 的弧上，(Pu,q)=1，逐列等比和仍为 O(R)，列长改为 ≫2^(t/4)。q=1、2 的两段推导完全相同。小弧改取 δ=n^(−C−6)，使 B 足够大令命题 18 的分母及距离乘 X 都小于 R。小弧平方和 ≪X³ n³ n^(−2C−10)=o(X M_*²/(ln X)²)。于是对几乎所有目标偶数 N，
$$
 \sum_{d\in\mathcal D}A_d
 \ge\sum_{m:N-m\in I\cap\mathbb P}\nu_*(m)
 \ge M_*/\ln X\ge X n^{-C+o(1)} .
$$
由 (10) 和 Cauchy–Schwarz 即得 (8) 所需的下界。这里的额外 u 用来覆盖同一 m 在不同 d 上的真实重复次数。若只保留 P，一个 ln X 的幂就丢失了。

### 9.4 直接读数

[数值] 运行 `python3 -B energy.py > energy.json`。取 n=13、16、19、21 和 K=2、3、4、5 的四组对应值。每组在 1.50、1.57、1.65 倍 X 附近各取一偶数，逐个分解补数。每例同时逐行、逐除数核验未归一的极值向量 c_d=d A_d 给总权 Σ d A_d²。n=21、N=3292528 时 D=113232，63001 个素数行里真素对 5802，高位宽熵地址 421。后者的 3798 个不同除数列共出现 20294 次。只算 Σ d A_d 得 178998392，连同所有重复交叉项为 580295804。仍在模 210 各类内轮换右端，保持 63001 个素数行，高位宽熵地址改为 300，平方和变为 377164157。
