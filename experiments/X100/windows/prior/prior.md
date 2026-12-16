# X100 · 偶模相邻提升的差分

[B] 独立查新，2026-12-16。状态为推过、数值。令 $L=\log q,\ W=\sqrt{L\log L},\ 3W\le\log B\le6W$，$q=2^v h$ 偶，$h$ 奇，$h\le q^{1/40000}$，$q\le X\le q^{2.05}$，$T=X/q$。令 $b$ 指示平方自由且素因子全在 $(\sqrt B,B]$ 的正整数，计入 1。记

$$
 C_m(a)=\sum_{n\le X,\ n\equiv a\bmod m}b(n),\quad
 E_m(a)=C_m(a)-\frac{1}{\varphi(m)}\sum_{n\le X,\,(n,m)=1}b(n),
 \qquad A_m(a)=C_{2m}(a)-C_{2m}(a+m).
$$

$a$ 取模 $m$ 的简化代表 $1\le a\le m$。改变提升只改变 $A_m$ 的符号。下文 $A=A_q$，所有余类范数都取简化余类上的概率平均。两个目标为 $|A|\ll B^C T^{1-\eta}$ 及 $\|A\|_{2k}\ll B^C\sqrt T$，$k$ 可增长。常数与 $q,X,B$ 无关。

**查新结论。** 单个模数、全部给定窗口、原始最高位、带内平方自由筛的这个高矩估计和逐点幂节省，在所查文献中均没有直接命中。最接近的旧路线是部分 Euler 积控制单个字符、Leung 用平移的素数元组求固定阶矩、Friedlander–Granville 对素数 Montgomery 猜想的修正。这里可把高矩缩成**一次全长平移的单个频点、单边上界**，见 §2。实际整数的无平方关系区见 §3。§4 写清对一般余类猜想的转移与边界。

## 1　从 Dirichlet GRH 已经得到的部分

令 $U_m=(\mathbb Z/m)^\times$。对任意 $m\le2q$ 的非主字符，均有

$$
 S_X(\chi)=\sum_{n\le X} b(n)\chi(n)\ll B^{O(1)}\sqrt X.             \tag{1}
$$

直接用 [Dirichlet 光滑窗稿 L5–22，式 (1)](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-dirichlet-smooth-windows.md#L5-L22) 的逐字符估计。取 $\delta=D\log L/\log B$，$D$ 充分大。对 $1/2+\delta\le\sigma\le1,\ |t|\le X^2$，有 $\prod_{\sqrt B<p\le B}(1+\chi(p)p^{-\sigma-it})=1+O(L^{-10})$。删去模数中的素因子不会破坏估计。其来源是在临界线右侧用带扭的 von Mangoldt 公式，再去掉素数幂并分部求和。另见 [Lagarias–Soundararajan §5.2，Proposition 5.1](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.757.pdf#page=19) 的固定参数先例。

在 $\sigma>1$ 上绝对值至多 $\prod_{\sqrt B<p\le B}(1+1/p)=O(1)$。于 $\lfloor X\rfloor+1/2$ 截断 Perron，初线 $1+1/\log X$，高度 $X^2$。系数绝对值至多 1，截断误差 $O(X\log X/X^2)$，用端点附近的半整数调和和及远端绝对收敛得到。有限 Euler 积没有极点，移到 $1/2+\delta$，水平线共 $O(1/X)$，竖线为 $O(X^{1/2+\delta}\log X)$。因 $\delta\log X\le(2.05D/9)\log B$ 即得 (1)。固定 $\epsilon$ 的 $X^{1/2+\epsilon}$ 不能直接换成这一界。

$U_{2q}\to U_q$ 的核为 $\{1,1+q\}$，且 $(1+q)a\equiv a+q\bmod 2q$。因此

$$
 A(a)=\frac{1}{\varphi(q)}
       \sum_{\chi\bmod 2q,\ \chi(1+q)=-1}\overline{\chi(a)} S_X(\chi).
$$

这里的字符恰有完整的二部导子，奇部允许退化。两两之比下降到 $U_q$，所以各项在所选代表上两两正交。于是

$$
 \|A\|_2^2=\frac1{\varphi(q)^2}\sum_{\chi(1+q)=-1}|S_X(\chi)|^2
       \ll B^{O(1)}T,\qquad
 \|A\|_\infty\ll B^{O(1)}\sqrt X.                                \tag{2}
$$

这里 $q/\varphi(q)\ll\log q$ 已吸收。对 $E_m$ 也有同类界。若 $X\ge q^{2+\gamma}$，$\gamma>0$ 固定，(2) 已给逐点目标，取 $\eta\le\gamma/(2+2\gamma)$ 即可。若 $T\le B^D$，任意固定 $D$，则 $|A|\le T+1$ 已满足两个目标，只须调常数。所以真正困难的量词包含 $\log T/\log B\to\infty$ 且 $X\le q^{2+o(1)}$；不能只看多对数短窗反例。

## 2　互异点的一个频点就够了

设 $r=2k$，$1\le k\le C_0 L/\log B$。定义

$$
 \mathcal D_r=\sum_{0=j_1<j_2<\cdots<j_r<T}
 (-1)^{\sum_i j_i}
 \sum_{\substack{1\le n\le X-qj_r\\(n,q)=1}}
                     \prod_{i=1}^r b(n+qj_i).
$$

**等价。** 在所给范围内，允许调整 $B$ 的固定指数，$\|A\|_r\le B^C\sqrt T$ 等价于

$$
                 r!\,\mathcal D_r\ \le\ \varphi(q) B^{Cr} T^{r/2}.      \tag{3}
$$

右边只需一个单边上界。无逐组平移渐近、无下阶矩条件、无绝对值和、无局部密度主项。右端 $r!$ 可吸收在 $B^{O(r)}$ 内。

**证明。** 固定余类，在 $m=C_q(a)$ 个合格点上赋 $\epsilon_n=(-1)^{(n-a)/q}$。定义 $D_s(a)$ 为 $s$ 个有序互异点上的符号积之和。取 $D_0=1,\ D_1=A$，则

$$
 D_s=A D_{s-1}-(s-1)(m-s+2)D_{s-2}.
$$

因为多加一个位置时，撞到原位的符号平方为 1。等价地，$D_s/s!$ 是 $(1+t)^{(m+A)/2}(1-t)^{(m-A)/2}$ 的 $s$ 次系数。若 $r>m$，$D_r=0$ 且 $|A|\le m$。若 $r\le m$，展开递推为一条 $r$ 顶点路径的匹配和，匹配边的权绝对值至多 $rm$，未匹配点各带一个 $A$。大小为 $j$ 的匹配数至多 $r^j/j!$。当 $|A|\ge2r\sqrt m$ 时，$|D_r-A^r|\le(e^{1/4}-1)|A|^r<|A|^r/2$。其余情形 $|D_r|\le(4r\sqrt m)^r$，把每个 $|A|$ 用 $2r\sqrt m$ 代入绝对和即可。故两者相互控制，允许加 $(4r\sqrt m)^r$ 级误差。因 $m\le T+1$，该误差满足 (3) 的量级。

将有序元组从小到大排序，写最小项为 $n$，其余为 $n+qj_i$。$r$ 偶使 $\epsilon_n^r=1$，故所有符号的乘积只剩 $(-1)^{\sum j_i}$。于是 $\sum_{a\in U_q}D_r(a)=r!\mathcal D_r$。这就完成了等价证明。

**与 Leung 的距离。** [Leung，Conjecture 1.1 与 Theorem 1.1](https://www.degruyterbrill.com/document/doi/10.1515/forum-2024-0292/pdf#page=2) 用 $q$ 倍移位的素数 $K$ 元组的逐组猜想推固定阶高斯矩，范围 $\varphi(q)\ge X^{1-2\delta/(K+3)}$，常数依赖 $K$。本题 $b$ 的支撑不同。即使另有本题逐组误差 $B^{O(r)}X^{1-\delta}$，三角不等式计 $O(T^{r-1})$ 组后，相对 (3) 的损失仍有 $T^{r/2}/X^\delta$。在 $T^k\le X^\delta$ 且主项的交错和已控制时可以用。扩大窗口则须利用平移之间的相消或更强逐组界。

## 3　同一实际余类上的平方关系

给每个带内素数独立取 $\xi_p=\pm1$，把每个合格点的符号改成 $\epsilon_n\prod_{p\mid n}\xi_p$。这保留整数、截断、低 $q$ 位地址、各素数的复用与全部平方关系。等价于把每个素数模 $2q$ 的提升独立乘 $1$ 或 $1+q$ 后按原素因子集相乘，保留原数值作为截止依据。记所得和为 $A^\xi(a)$。

* 每个多项式的次数至多 $D=2\log X/\log B$，不同平方自由数给出不同 Walsh 单项式。[Bonami 引理](https://cseweb.ucsd.edu/~slovett/teaching/WI17-CSE291/6-hypercontractive.pdf#page=2) 给出 $\|A^\xi(a)\|_{L^{2k}(\xi)}\le(2k-1)^{D/2}\sqrt{C_q(a)}\le B^{O(1)}\sqrt T$。最后一步用 $D\log(2k)=O(\log B)$。$k\asymp L/\log B$ 时再作全余类并集只损 $q^{1/(2k)}=B^{O(1)}$，故可使超界概率 $\le q^{-1}$。
* 随机化也给实际矩的一个确定性部分。实际矩展开中，乘积为平方的所有元组的**绝对**总贡献至多 $\varphi(q)B^{O(k)}T^k$。因为把原 $\epsilon_n$ 全设为 1 后对 $\xi$ 平均，恰好筛出这些元组，再用同一个 Bonami 界。
* 若 $T^{2k-1}<q$，互异的非平凡点 $n_1,\ldots,n_s$，$s\le2k$，乘积不可能为平方。若为平方，每个 $n_i$ 的每个素因子至少在另一个点出现一次。由约化余类与平方自由性，
  $$
  n_i\mid\prod_{j\ne i}\left|\frac{n_i-n_j}{q}\right|,
  \qquad n_i\le T^{s-1}<q .
  $$
  同一余类至多有一个小于 $q$ 的正数。$s=1$ 时只有 1 能为平方。因此除常数项 1 外，随机翻转模型在同一实际余类上至多 $2k$ 重独立。该区域中 (3) 的互异点乘积一定非平方。若把 $k$ 取为 $(L/\log B)^{1/4}$ 量级，这个区域包含 $\log T=o(L^{3/4}(\log B)^{1/4})$ 的窗口。

这些结论没有把随机翻转改成真实全正号的权力。反向还可检查一种过强推广。若允许任意独立的按整数高位翻转，逐点取翻转等于 $\epsilon_n$，和就变成 $C_q(a)$。这种自由度在原问题中不存在。

## 4　与通常 Montgomery 型猜想的关系

对每个偶数 $m$ 及两种提升，$\varphi(2m)=2\varphi(m)$，故

$$
               2E_{2m}(a)=E_m(a)\pm A_m(a\bmod m).
$$

对任一概率范数 $1\le p\le\infty$，$\|A_m\|_p\le 2\|E_{2m}\|_p$。反过来令 $m_0=q/2^J$ 偶，按 $m=q/2,q/4,\ldots,m_0$ 递推，

$$
 \|E_q\|_p\le(m_0/q)\|E_{m_0}\|_p+
                      \sum_{m=q/2,\ldots,m_0}(m/q)\|A_m\|_p.          \tag{4}
$$

这里的余类提升推前保持均匀。若各 $A_m$ 满足 $B^C(X/m)^\alpha$ 型的统一界，$\alpha<1$，和式是几何级数，得到 $O_\alpha(B^C T^\alpha)$。

明确处理参数边缘。取内域 $3W\le\log B\le4W,\ h\le q^{1/90000}$，保持 $B,X$ 不变。

* **逐点。** 取 $m_0$ 为沿二分首次 $\le X^{1/2.05}$ 的层，必要时把最末差分从和中去掉，从上一个允许的偶模启动粗层。等价地，直接选 $X^{1/2.05}\le m_0<2X^{1/2.05}$。各差分层满足原范围，因为 $\log m\ge L/2.05$，$6\sqrt{\log m\log\log m}>4W$，且 $h\le m^{1/40000}$。由 (1) 粗项 $\ll B^{O(1)}(m_0/q)\sqrt X$，对 $\eta\le1/42$ 至多 $B^{O(1)}T^{1-\eta}$。可用 $\sqrt X\ll(X/m_0)^{1-1/42}$ 直接核算。
* **高矩。** 若另有 $X\le q^{1.025}$，可取 $\sqrt q\le m_0<2\sqrt q$，各差分层都满足 $X\le m^{2.05}$。粗层用同一步即 $\ll B^{O(1)}\sqrt T$。若原高矩阶随 $L/\log B$ 或其四次方根增长，取沿途允许的最小阶，按概率范数单调性使用，仍有相同阶的增长率。

因此在这些内域，从相邻差分能恢复通常相对均值的偏差。反向只需对 $2q$ 的通常偏差，在端点须给扩一层的参数。不能把“只取最高位”等同于已自动避开固定模数的 Montgomery 问题。并且 $k\asymp L/\log B$ 时单独的高矩也给 $\|A\|_\infty\ll B^{O(1)}\sqrt T$；若只取四次方根阶，范数直推的额外因子是 $\exp(O(L^{3/4}(\log B)^{1/4}))$。

## 5　前例与极端窗口

* [Friedlander–Granville I，Corollary 2、Theorem 3、Conjecture 1(b)](https://dms.umontreal.ca/~andrew/PDF/Equidist1.pdf#page=4) 在素数上已否定全域 $(X/q)^{1-\eta}\log^N X$ 的统一界。Theorem 3 的模数条件包括二幂。修正版本允许 $\sqrt{X/q}\,X^\epsilon$。本题 $B^C$ 比固定 $X^\epsilon$ 小，但覆盖全部多对数窗口。[Granville–Soundararajan，Theorem 5.1](https://dms.umontreal.ca/~andrew/PDF/Uncertain.pdf) 在 $T=\exp((\log q)^\tau),\ \tau<1/2$ 有素数不规则性。这个例示范围也是 $T=B^{o(1)}$。两个反例不能直接否定题面。
* [Klurman–Mangerel–Teräväinen，Theorems 1.2、1.3](https://pure.mpg.de/rest/items/item_3521580_2/component/file_3524771/content#page=4) 对光滑支撑乘法函数在 $q\le X^{1/2-100\eta}$ 给全余类对数节省，对光滑模数有二阶方差。题面要求固定稀薄集合、单独模数及可增长阶。这里单独二阶由 (1) 已够。
* [Jain 的 2026 年 11 月稿](https://hexagonmath.org/pdf/2611.00530v1#page=1) 虽强调余类一致，$5/8$ 仍是模数平均。[Pascadi 的 $66/107$](https://www.cambridge.org/core/journals/compositio-mathematica/article/smooth-numbers-in-arithmetic-progressions-to-large-moduli/D8E4EE07BDAA6D41CCD8C5455D81CD7A) 同样对模数求和。[Munsch–Shparlinski](https://arxiv.org/pdf/1710.04705#page=1) 处理素模下平方自由光滑代表的存在性，光滑界为素模固定次幂。[Mangerel 的单模幂节省](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/775AB0CC7F91196125280810A63F0FD1/S2050509421000670a.pdf/squarefree_integers_in_arithmetic_progressions_to_smooth_moduli.pdf#page=1) 的模数本身要求平方自由，计数对象也没有本题的带限制。阅读范围见 sources.json。

## 6　复算

本目录运行 python3 -B check.py | cmp - check.json。全余类例子分别用重数递推、实际互异组合和最小点平移三种方式检验 (3) 的恒等式。$q=16384,\ X=7q,\ B=2^{22}$ 时四阶矩总和 22892，互异有序和 624，锚定和 26。这里 $B>X$，另取原范围 $q=2^{40},\ X=12q,\ B=2^{42}$ 的指定余类 $159384555$，两个合格点出现在地址 1、4，第二个是 $2097169\cdot2097211$。去掉无平方关系区的玩具例取 $q=8,\ B=41$，四个同类数 $91,203,299,667$ 的积为 $60697^2$。程序另列原参数域外的窄带与奇部测试。数值只检验恒等式及量词边界。
