# X102 · 四点间距翻转，删去全部低系数仿射平面

[B] [证过] 下述条件定理、仿射平面消元和随机积性模型。[灵感] 两份真四点表的有号和假设。与 [WORDS](WORDS.md) 同用合数列以及两段分离。这里把阶数固定为四，间距可达区间长度。两份表均从左向右计算，各自只查同向平移的四个不同位置。证明中出现的每个加法中心均从这两份表恢复。

## 1　输入和结论

让 $X=2^j$ 趋于无穷，$L=\log X,\ D=X^{1/20}$。取
$$
        A=[X/8,X/4]\cap\mathbb Z,\qquad
        J=[3X/4,15X/8]\cap\mathbb Z .
$$
取所有正整数上的一列
$$
        F(n)=\sum_{\substack{em=n\\m>D,\ e>1}}\mu(m)\log e,
                 \qquad F_I(n)=1_I(n)F(n)\quad(I=A,J).
$$
两因子都大于 1，素数行严格为零。保留非平方自由整数，两段外补零。对 $a,b,c$ 为正整数，记录两张表
$$
        C_I(a,b,c)=\sum_x F_I(x)F_I(x+a)F_I(x+a+b)F_I(x+a+b+c).
$$

取 $T=\lfloor\log\log\log X\rfloor$，只考虑足够大的 X。定义 $\mathcal G$ 为正整数三元组中满足下述条件的集合。令 $d=(0,a,a+b,a+b+c)$，每个非零整数向量 $k=(k_1,k_2,k_3,k_4)$ 满足 $\sum k_i=0,\ \max |k_i|\le T$ 时，都有
$$
                            |k\cdot d|>T.                             \tag{1}
$$
故 $a,b,c$ 均大于 T，四个点没有三点等差，也没有 $a=c$ 的镜面对称。更一般地，一切给定的整数仿射平面及其固定厚度邻域最终全被删掉。将 $d$ 的次序反过来并作整体反射，(1) 不变。

**假设 (Q)。**
$$
    \limsup_{X=2^j\to\infty}
       \frac{1}{X^4}
           \sum_{(a,b,c)\in\mathcal G} C_A(a,b,c)C_J(c,b,a)
                          \ \le\ 0 .                                 \tag{Q}
$$
右侧只需要一个有号上界。没有给定任何和、特殊位置、特定奇偶类或例外集。区间有限，只需枚举 $a+b+c\le|A|-1$。将 T 换成任何固定正整数也可以。

**条件定理。** (Q) 推出对每个充分大的偶数 $X\le N<2X$ 一致有
$$
      \sum_{x\in A}\Lambda(x)\Lambda(N-x)=|A|S(N)+o(X),\qquad
      \frac{L^2}{|A|S(N)}\sum_{x\in A}1_{\mathbb P}(x)1_{\mathbb P}(N-x)
                  =1+o(1),                                          \tag{2}
$$
其中 $S(N)=\prod_{p\mid N}p/(p-1)\prod_{p\nmid N}(1-(p-1)^{-2})$。反过来，若某列 $N$ 上第二项绝对偏差至少为 $\eta>0$，则相应尺度上
$$
   \frac{1}{X^4}
          \sum_{(a,b,c)\in\mathcal G} C_A(a,b,c)C_J(c,b,a)
                   \ \ge\ \frac{(\eta-o(1))^4}{24\cdot 8^4}.           \tag{3}
$$
这里利用 $S(N)\ge1$。式 (Q) 甚至推出两段零延拓卷积在所有中心的一致小量。更精确的等价式见 (9)。当前证明没有把 (Q) 从 GRH 或已有平移定理推出。

## 2　剥出单一合数列

记
$$
       U(n)=\Lambda(n)-F(n)=\sum_{\substack{d\mid n\\d\le D}}
                                              \mu(d)\log(n/d).
$$
有限等式来自 $\Lambda=\mu*\log$ 的 Dirichlet 卷积，此后星号一律表示加法卷积。对 $x\in A$，若 $N\in[X,2X)$，则 $N-x\in J$。当 N 为偶数，
$$
   \sum_{x\in A} U(x)\Lambda(N-x),\qquad
   \sum_{x\in A}\Lambda(x)U(N-x),\qquad
   \sum_{x\in A} U(x)U(N-x)
$$
三项均为 $|A|S(N)+o(X)$，误差对 N 一致。前两项用普通 Bombieri–Vinogradov 的端点最大形式及部分求和，因为 $D=X^{1/20}$，权 $\log(n/d)$ 的绝对值及总变差都是 $O(L)$。不互素模强制素数权端是 N 的素因子或该素因子的幂，花费 $X^{1/2+o(1)}$。后者逐模对用 CRT，总误差 $O(D^2 L^2)$。

核对三项主项可在积分中逐点进行。模数的系数是 $\mu(d)1_{(d,N)=1}/\varphi(d)$ 或 $\mu(d)\mu(e)1_{(d,e)\mid N}/[d,e]_{\rm lcm}$。其 Dirichlet 级数提出一份或两份 $\zeta(1+s)^{-1}$ 后，剩余 Euler 积分别为
$$
 \prod_p\frac{1-1_{p\nmid N}p^{-s}/(p-1)}{1-p^{-1-s}},\qquad
 \prod_p\frac{1-p^{-1-s}-p^{-1-t}+1_{p\mid N}p^{-1-s-t}}
               {(1-p^{-1-s})(1-p^{-1-t})}.
$$
在零点都等于 $S(N)$。取 $\tau=1/(10\log L)$，在 $s=t=-\tau$ 对剩余系数取绝对值后，和至多 $L^{O(1)}$。对 $p\nmid N$ 局部代价 $1+O(p^{-2+2\tau})$，对 $p\mid N$ 为 $1+O(p^{-1+2\tau})$，后者按 $p\le L^2$ 和其余至多 $O(L)$ 个因子分开即可。故卷积中额外除数超过 $D^{1/2}$ 的尾任意省对数幂。固定其余额外除数 $u\le D^{1/2}$，每侧有
$$
        \sum_{d\le D/u}\frac{\mu(d)}d\log\frac{x}{ud}
                             =1+O_B(L^{-B})                           \tag{4}
$$
任意固定 B，由经典素数定理的尾界及 $\sum\mu(d)/d=0,\ \sum\mu(d)\log d/d=-1$。这就给出主项。于是
$$
         (F_A*F_J)(N)=\sum_{x\in A}\Lambda(x)\Lambda(N-x)
                                       -|A|S(N)+o(X).                \tag{5}
$$
从第一式到 (2) 第二式只需去掉 $O(X^{1/2+o(1)})$ 的真素数幂贡献并用 $\log x,\log(N-x)=L+O(1)$。这个步骤保留了所有原始合数行。
## 3　低维退化的两个无条件估计

本文 Fourier 变换为 $\widehat G(\alpha)=\sum_x G(x)e(\alpha x)$，$e(t)=\exp(2\pi i t)$，$\alpha\in\mathbb T$。用整数上的**未归一** Gowers 范数
$$
    \|G\|_{\widetilde U^3}^8
       =\sum_{x,h_1,h_2,h_3\in\mathbb Z}
          \prod_{\omega\in\{0,1\}^3}G(x+\omega\cdot h),
$$
这里 G 都是有限支撑实列。对 $I=A,J$ 有任意固定 B 和某固定 $c_0>0$ 使
$$
 \|\widehat{F_I}\|_\infty\ll_B X L^{-B},\qquad
 \|F_I\|_{\widetilde U^3}^8\ll X^4(\log L)^{-c_0}.                   \tag{6}
$$
此外逐点 $|F_I|\le X^{o(1)}$，固定次绝对矩 $\sum_x|F_I(x)|^k\ll_k X L^{O_k(1)}$，由 $|F_I(x)|\le L\tau(x)O(1)$ 和除数矩。

**Fourier。** 取 $P=L^{B'}$，$B'$ 相对 B 足够大。Dirichlet 逼近 $\alpha=a/q+\beta$，$(a,q)=1,\ q\le X/P,\ |\beta|\le P/(qX)$。若 $q>P$，Vinogradov–Vaughan 给 $\Lambda$ 的指数和
$$
       \ll (X/\sqrt q+X^{4/5}+\sqrt{Xq})L^5.
$$
对 U，先用分部求和和有限几何级数，上界为
$$
             O(L)\sum_{d\le D}\min(X/d,\|\alpha d\|^{-1}).
$$
其中 $\|y\|$ 表示距最近整数的距离。因 $d|\beta|<1/(2q)$，在 $q\nmid d$ 的位置按整块 q 个余类计数，合计 $O((D+q)\log(2q))$，在 $q\mid d$ 时为 $O(XL/q)$。故两项都够小。

若 $q\le P$，则 $\Lambda$ 在主弧由 Siegel–Walfisz 和分部求和给
$$
              \frac{\mu(q)}{\varphi(q)}\int_I e(\beta x)\,dx
                       +O_B(XL^{-B}) .
$$
这里积分用区间对应的实端点。对 U 先固定 d 求倍数和，不被 q 整除时有限几何级数及分部求和给 $O(qL(1+P))$，被 q 整除时取积分，误差 $O(L(1+P))$。总误差可吸收。所得积分的点态系数
$$
  \sum_{\substack{d\le D\\q\mid d}}\frac{\mu(d)}d\log(x/d)
                          = \frac{\mu(q)}{\varphi(q)}+O_B(L^{-B}).
$$
q 不平方自由时两端为零到误差。其余写 $d=qj$，提出 $\mu(q)/q$ 后，$(j,q)=1$ 的 Dirichlet 级数为 $\zeta(1+s)^{-1}\prod_{p\mid q}(1-p^{-1-s})^{-1}$。照 (4) 即得。两份主项相消。

**三阶 Gowers。** 取 $w=\log L$，$W=\prod_{p<w}p$，$C_w(n)=W1_{(n,W)=1}/\varphi(W)$。[Tao–Teräväinen，定理 1.4](https://arxiv.org/pdf/2107.02158#page=4) 给
$$
      \|1_I(\Lambda-C_w)\|_{\widetilde U^3}
                         \ll X^{1/2}(\log L)^{-c}
$$
某个 $c>0$。确实，I 是两个初段之差，分别使用定理，乘回 $\|1_{[M]}\|_{\widetilde U^3}\ll M^{1/2}$，再用三角不等式。故只需给 $1_I(U-C_w)$ 同样的界。

在整数立方的八个顶点上展开。设 $E\subseteq\{0,1\}^3$ 为使用 U 的顶点集合，其余使用 $C_w$。令 $\psi_i(x,h)=x+i\cdot h$。对 $i\in E$ 固定 $d_i\le D$，条件为 $d_i\mid\psi_i$，对面为 $(\psi_i,W)=1$。取共同周期 $q=[W,(d_i)_{i\in E}]_{\rm lcm}\le WD^8$。在所有 $\psi_i\in I$ 的四维凸体上以周期格计数替换为局部密度乘实积分。每格边长 q，边沿格总点数 $O(X^3q)$，内部一格中的 $\prod_{i\in E}\log(\psi_i/d_i)$ 变化 $O((q/X)L^8)$，且 $W/\varphi(W)=X^{o(1)}$。连同全部模数组合，总误差
$$
                     O(X^{3+o(1)}D^{16})=O(X^{3.8+o(1)}).
$$
对每个实积分位置，设 $z_i=\psi_i(x,h)$，所有 $z_i\asymp X$。密度乘 $\prod_{i\in E}\mu(d_i)$ 形成的多元 Dirichlet 级数在 p 的局部因子为
$$
 \mathbb E_{x,h\bmod p}
    \prod_{i\in E}(1-p^{-s_i}1_{p\mid\psi_i})
    \prod_{\substack{i\notin E\\p<w}}\frac{1_{p\nmid\psi_i}}{1-1/p}.
$$
每两枚不同立方顶点的线性式在每个 $\mathbb F_p$ 上独立，因首坐标都为 1 且某个坐标差为 $\pm1$。提出 $\prod_{i\in E}(1-p^{-1-s_i})$ 后，剩余局部因子在所有 $s_i=-1/32$ 处的系数绝对和为 $1+O(p^{-2+8/32})$ 的上界。理由是常数和一阶项的误差分别为 $O(p^{-2})$，二枚以上同时整除的概率至多 $p^{-2}$，每个几何分母在该点绝对收敛。故剩余系数的全局绝对加权和有统一常数界。在某一额外因子 $>D^{1/2}$ 时可任意省对数，否则逐顶点用 (4) 取 $x=z_i$。于是每份顶点选择的主项为同一凸体体积乘下式，再加 $O_B(X^4 L^{-B})$，
$$
 \prod_{p<w}\mathbb E_{x,h\bmod p}
       \prod_i\frac{1_{p\nmid\psi_i}}{1-1/p}
     \ \cdot\
 \prod_{p\ge w}\mathbb E_{x,h\bmod p}
       \prod_{i\in E}\frac{1_{p\nmid\psi_i}}{1-1/p}.
$$
第一积一致有界，第二积 $1+O(1/w)$。对 E 按 $(-1)^{8-|E|}$ 相加，公共项恰好相消。这给 $\|1_I(U-C_w)\|_{\widetilde U^3}^8\ll X^4/w$，从而 (6) 成立。
## 4　为什么任意仿射平面都能删除

对任意有限支撑实列 G，写 $C_G(d)=\sum_x\prod_{i=1}^4 G(x+d_i)$，只把 d 看作整体平移的等价类，每类恰取一次，如令 $d_1=0$。令 $\Delta_hG(x)=G(x)G(x+h)$。若 $\sum k_i=0$ 且每个 $k_i\ne0$，则任意整数 t 上有
$$
 \boxed{\quad
       \sum_{[d]:\,k\cdot d=t}|C_G(d)|^2
                         \ \le\ \|G\|_{\widetilde U^3}^8 .
       \quad}                                                        \tag{7}
$$
在左边展开平方，两起点相差 h，取 $z_i=x+d_i$。每个满足 $\sum k_i z_i=t$ 的有序四元组和每个 h 都出现一次。因此左边等于
$$
       \sum_h\int_\mathbb T e(-t\alpha)
                          \prod_i\widehat{\Delta_h G}(k_i\alpha)d\alpha .
$$
乘非零整数保持圆周的均匀测度。逐 h 用 Hölder，得
$\sum_h\int|\widehat{\Delta_hG}(\alpha)|^4d\alpha
=\|G\|_{\widetilde U^3}^8$，末式是整数平行四边形恒等式。没有系数大小损耗。

若某个 $k_i=0$，不妨 $k_4=0$，并令 $d_3=0$。取 $G=F_I$。实际有贡献的 $(d_1,d_2)$ 满足 $k_1 d_1+k_2d_2=t$，在 $O(X)$ 大小的盒里至多 $O(X)$ 组。每组对所有 $d_4$ 按 Parseval 得平方和至多
$$
     \|\widehat G\|_\infty^2\sum_x|G(x)G(x+d_1)G(x+d_2)|^2
                        \ll_B \|\widehat G\|_\infty^2 X L^{O(1)}
$$
由六次矩。故此类平面的上界任意省对数。

对镜面翻转后的 J 表用反序的 k 和相反的 t 即可。由 Cauchy，(6)、(7) 意味着
$$
     \sum_{\substack{a,b,c>0\\(a,b,c)\notin\mathcal G}}
                      |C_A(a,b,c)C_J(c,b,a)|=o(X^4).                 \tag{8}
$$
这里只付 $O((1+T)^4)$ 个平面，常数不依赖 k 和 t。甚至可以删去任意给定、数目 $o((\log L)^{c_0})$ 的整数系数平面，包括随 X 移动的平面。若每个平面都含自由位置，即有一个系数为零，数目可放到任意固定对数幂。

## 5　四次幂及其反向

记 $H=F_A*F_J$。有
$$
    \boxed{\quad
        \sum_n H(n)^4
              =24\sum_{(a,b,c)\in\mathcal G} C_A(a,b,c)C_J(c,b,a)
                   +o(X^4).
          \quad}                                                     \tag{9}
$$
确实，对固定 n 令 $z_x=F_A(x)F_J(n-x)$，$p_j=\sum_x z_x^j$。四点两两不同的有序乘积和等于
$$
             p_1^4-6p_1^2p_2+3p_2^2+8p_1p_3-6p_4 .
$$
每项 $p_j\ll X L^{O_j(1)}$ 由 Cauchy 和固定除数矩。除 $p_1^2p_2$ 外的校正项对所有 n 求和 $\ll X^3 L^{O(1)}$。又
$$
   \sum_n |H(n)|^2
         \le \|\widehat{F_A}\|_\infty^2\sum_y |F_J(y)|^2
                    \ll_B X^3 L^{-B}
$$
任意 B，故首项校正也为 $o(X^4)$。对四个不同位置排序，把第一位置记作 x，三个连续间距为 $a,b,c$，则反段从 $y=n-x-a-b-c$ 开始，间距为 $c,b,a$。对所有 n 求和等于让 x 与 y 独立求和。排列共 24 种，最后按 (8) 删除平面，得到 (9)。

由 (9)，(Q) 等价于 $\sum_n H(n)^4=o(X^4)$。每项非负，因此每个 n 同时满足 $H(n)=o(X)$。代入 (5) 就得到 (2)。若目标偏差至少为 $\eta$，则由 $S(N)\ge1$、$|A|=X/8+O(1)$ 及 (5) 得 $|H(N)|\ge(\eta-o(1))X/8$，再用 (9) 即得 (3)。某个 N 处的负异常和正异常同样处理。

**为什么还需要新输入。** 把单个区间与本区间同向相关，则
$$
       \sum_{[d]} |C_{F_I}(d)|^2
           =\sum_h\left(\sum_x F_I(x)F_I(x+h)\right)^4 .
$$
这一次含 $h=0$ 的整项。用两个单侧平方和的乘积替代 (Q)，一般会多付这个代价。三阶 Gowers 控制了每个仿射平面，直接覆盖整个三间距空间则要 X 量级的平面，(6) 的节省不够。正向输入只保留没有低系数关系的跨段翻转。
## 6　同一批随机素数符号，包含所有平方行

每个素数 p 独立赋一个等概率正负号，完全积性延拓为 $\sigma(n)$。只把 $F(n)$ 换为 $\sigma(n)F(n)$，所有区间、尺度和位置共用一份符号。记相应的表为 $C_I^\sigma$。则
$$
 \mathbb E\left|\sum_{(a,b,c)\in\mathcal G}
                    C_A^\sigma(a,b,c)C_J^\sigma(c,b,a)\right|
                            \le X^{3+o(1)}.                          \tag{10}
$$
从而对几乎每一份无限素数符号，沿所有二幂尺度上左侧绝对值为 $O_\epsilon(X^{3+\epsilon})$。下文保留非平方自由行的重数。

**一条初等计数。** 记 $\operatorname{sf}(n)=\prod_{v_p(n)\ {\rm odd}}p$，即去掉最大平方因子。固定 $v\le4X^2$，对下列任一条件，正整数 $x,y\ll X$ 且 $\operatorname{sf}(xy)=v$ 的解数至多 $X^{o(1)}$，
$$
       x+y=n,\quad 1\le n\ll X,\qquad \text{或}\qquad
       y-x=h,\quad 1\le h\ll X.                                    \tag{11}
$$
令 $d=(x,y)$，则 d 整除 n 或 h。写
$$
          x=dus^2,\quad y=dwt^2,\quad uw=v,\quad (us,wt)=1.
$$
d 及 u,w 的选择数为 $X^{o(1)}$。置 $q=n/d$ 或 $q=h/d$。由互素性，$u,t$ 均为模 q 的单位。$\rho=us\bar t\bmod q$ 满足 $\rho^2\equiv-v$ 或 $v\bmod q$。因 v 平方自由，模奇素数幂至多两个根，在 2 的幂上至多四个。故共有 $O(2^{\omega(q)})$ 个根。$q=1$ 只取一个剩余类。

同一根的两份解满足 $q\mid st'-s't$。和的情形 $0<st',s't<q$，故行列式为零。差的情形把 x 按倍程分开，在同一倍程有
$$
    |st'-s't|=\frac{h|x-x'|}
     {d\sqrt{uw}(\sqrt{x(x'+h)}+\sqrt{x'(x+h)})}
            \le\frac h d \frac{|x-x'|}{2\sqrt{xx'}}<q .
$$
每组 $s,t$ 都互素，行列式为零即为同一解，(11) 得证。

对有限实系数 Walsh 和有初等矩界
$$
   \left\|\sum_{v\ {\rm squarefree}} a_v\sigma(v)\right\|_{2k}^2
                  \le \sum_v |a_v|^2 (2k-1)^{\omega(v)}.             \tag{12}
$$
单一符号时由 $\binom{2k}{2j}\le\binom kj(2k-1)^j$ 展开，再用 $L^k$ 三角不等式对其余符号归纳。复系数分实虚部即可。对每个固定 k，$v\le X^{O(1)}$ 时最后的幂因子为 $X^{o(1)}$，因为 $\omega(v)!\le v$。

**三项估计。** 令 $G_I=\sigma F_I$。
* 每个 n 上 $(G_A*G_J)(n)$ 以 $v=\operatorname{sf}(x(n-x))$ 合并。由 (11) 各 v 重数 $X^{o(1)}$，系数平方和至多 $X^{1+o(1)}$。取 $k=2$ 得 $\mathbb E\sum_n |(G_A*G_J)(n)|^4\le X^{3+o(1)}$。
* 每个 $h\ne0$ 和每个 $\alpha$，在 $\widehat{\Delta_h G_I}(\alpha)$ 中按 $\operatorname{sf}(x(x+h))$ 合并。同样由 (11)、(12) 给第四矩 $\le X^{2+o(1)}$。对 h 求和并对 $\alpha$ 积分，$h=0$ 用固定除数矩或直接计平行四边形，得 $\mathbb E\|G_I\|_{\widetilde U^3}^8\le X^{3+o(1)}$。
* 固定 $\alpha$，在 $\widehat G_I(\alpha)$ 中按 $\operatorname{sf}(x)=v$ 合并，重数至多 $\sqrt{2X/v}$。重数平方和 $\ll X\log X$。由 (12) 得任意固定 $2k$ 阶矩 $\le X^{k+o(1)}$。取间距 $X^{-4}$ 的圆周网格，因导数逐点 $\le X^{2+o(1)}$，可把上确界换成网格最大再加 $o(1)$。最大值的 $2k$ 次幂用全部网格点之和控制，令 k 任意大，得 $\mathbb E\|\widehat G_I\|_\infty^2\le X^{1+o(1)}$。

把三项估计分别代入 §5 的四阶、§4 的仿射平面、§5 的重合项证明。每份 $|G_I|$ 逐点等于 $|F_I|$，故所有用除数矩的上界不变。所有校正项的绝对值期望总和 $\le X^{3+o(1)}$，得 (10)。最后用 Markov 和二幂尺度可和性。这里乘性符号的真输入为恒取 $+1$，随机结论不承担假设 (Q)。

## 7　前例和用处

* [Tao–Teräväinen，Quantitative bounds for Gowers uniformity of the Möbius and von Mangoldt functions，arXiv:2107.02158v4，第 1–4 页定义 1.1、定理 1.4](https://arxiv.org/pdf/2107.02158#page=4)。实际使用 $k=3,w=\log\log X$ 的 $\Lambda-C_w$ 界。其归一化先除以整数初段指示的未归一范数。该定理只承担 (6) 一项，不能直接处理 (Q) 的完整三间距和。
* [Ren Xiumin，On exponential sum over primes and application in Waring-Goldbach problem，第 1 页推论 1.2 后](https://hkumath.hku.hk/~imr/IMRPreprintSeries/2004/IMR2004-9.pdf#page=1)。使用紧接推论所述 Vaughan 版本，不带 $\tau(q)^{1/2}$，对数五次。倍程估计经二分初段再相减可用于任意内区间。其余素数定理、Siegel–Walfisz、Bombieri–Vinogradov 均按经典形式。
* 项目内部直接前例为 [WORDS](WORDS.md) 的两段抽样、合数权和短词展开，以及 [X75 CROSS](../X75/CROSS.md) 的双短模主项。这里保留任意三段间距的四点相关，不使用逐个未知中心的额外假设。外部线性形式定理控制已删除的若干低维配置，主输入 (Q) 仍保留全部一般三间距。
## 8　有限反查

运行 `python3 -B mirror.py --verify`，数表见 [mirror.json](mirror.json)。从真实因数对重建 F 并独立核对 $F+U=\Lambda$。再分别按中心和按两份四点间距表统计，核对 §5 的四点恒等式，先保留全部重合校正和平面项。另给同一地址上的同序错位、同一份固定乘性符号扭曲、$a=c$ 平面的平方和与三阶范数比值。区间 $1\le x,y\le256$ 中，(11) 的和标签和差标签最大重数分别为 17 和 9，逐对核对余类及唯一性。

X 为 128 和 256 时原截点 $D$ 的整数部分仅为 1，表中原列有很大偏移。另设 $D=3,5$ 和 $T=1,2$ 测试删除及错位，均明确标出。比如 $X=256,D=3,T=1$ 有 3094 组满足 (1) 的间距，乘性扭曲后，含 24 的翻转和除 $X^4$ 为 $-.003153692$，同序为 $.001796222$。两者在完全相同地址上已有相反符号。有限表用于复核符号与变换，这些小 X 读数没有验证 (Q) 的渐近上界。
## 9　反查 (Q) 多要了什么

**定理。** 只改变每个位置的符号，保留上文所有真实 $|F(n)|$、半素数及零地址，可以在每个二幂尺度造出两张实表 G 和 G'，满足以下同样的上界。与 §6 的完全积性随机模型分开，这里的逐位置符号允许依赖 X。

1. 对 $I=A,J$，任一固定阶 k 的不同平移相关一致为 $O(X^{1/2+o(1)})$。这里是未归一和，可任取整数平移、任意子区间，并可再乘任意线性相位 $e(\alpha x)$。特别地，$\|\widehat G_I\|_\infty\le X^{1/2+o(1)}$，$\|G_I\|_{\widetilde U^3}^8\le X^{3+o(1)}$，G' 也如此。
2. 对每个中心 n 同时有 $|(G_A*G_J)(n)|, |(G'_A*G'_J)(n)|\ll X/L^{1/3}=o(X)$。所以 (5) 所需的误差尺度在所有中心都已满足。

但用两张表各自替换 F 后，第一张在 (Q) 中趋零，第二张的下极限严格为正。所有单个仿射平面上的交叉贡献绝对和都 $\le X^{3+o(1)}$，失败集中在一般三间距。此例不保持真实 Möbius 公式的符号。

**取真实半素数。** 令 $J_0=[X,5X/4]\cap\mathbb Z\subset J$。在 A 和 $J_0$ 分别取 $n=pq$，p,q 为素数且 $X^{1/5}<p<X^{1/4}$。由素数定理和 $\sum_{X^{1/5}<p<X^{1/4}}1/p\sim\log(5/4)$，各至少 $c_1 X/L$ 个，$c_1>0$ 固定。没有重数，因为 q 严格大于 p。此时两个素因子都 $>D$，故原始 $F(n)=-\log n$。

记 $K=\lfloor L^{4/3}\rfloor$，$m=\lfloor c_2 X/L^{7/3}\rfloor$，$0<c_2<c_1/4$ 固定。贪心选择 K 个不同偶数中心 $N_j\in[X,2X)$，每个中心选 m 对半素数 $x\in A,y\in J_0,x+y=N_j$，所有被选位置在全部中心中各用一次。确实 $Km\le c_2 X/L$，任一步两侧都有 $\gg X/L$ 个未用位置。把这些位置两两配对，共 $\gg X^2/L^2$ 对，所有和都在目标范围且为偶数。此前挑过的中心共至多 $K\,O(X)=o(X^2/L^2)$ 对。故某个新中心至少有 $\gg X/L^2>m$ 对，它们不共用位置。

**只改符号。** 表 G 的每个位置取独立等概率正负号乘 $|F|$。表 G' 在每个已选对上共用一个符号，左端取正向、右端取反向，未选位置仍独立。每张表在每一段内部保持逐点独立的随机符号。对固定阶 k、不同平移 $d_1,\ldots,d_k$、子区间 B 和频率 $\alpha$，总和
$$
               \sum_{x\in B}e(\alpha x)\prod_{j=1}^k G_I(x+d_j)
$$
均值为零，任一符号只改动至多 k 项，影响至多 $X^{o(1)}$。由有界差分不等式，取上界 $\sqrt X\,L^2(1+\max|F|)^k$，失败概率 $\le 4\exp(-c_k L^4)$。对所有有贡献的有限平移类、区间和 $X^{-4}$ 网格作并集只用 $X^{O_k(1)}$ 次。平移中先把一个位置定在原点，平移区间和相位即可。频率网格用导数 $X^{2+o(1)}$ 补齐。按二幂尺度求和并对所有固定 k 取可数交。对 $h\ne0$，上述二点相位界给 $\|\widehat{\Delta_h G_I}\|_\infty\le X^{1/2+o(1)}$，故按 (7) 后的四次积分式，$h\ne0$ 合计 $\le X^{3+o(1)}$。$h=0$ 直接数平行四边形也是同一界。仿射面结论由 §4 得到。

对固定 n，$G_A*G_J$ 的均值为零，$G'_A*G'_J$ 仅在 K 个所选中心的均值非零。这些均值为
$$
             -\sum_{x+y=N_j,\ {\rm 已选}}\log x\log y
                          =-(1+o(1))\,m L^2 .
$$
每个独立符号至多改动两个位置的乘积，同一有界差分论证使所有中心同时偏离其均值至多 $X^{1/2+o(1)}$。因此第一张表的四阶和 $\le X^{3+o(1)}$，第二张为
$$
                 (1+o(1))\,K(mL^2)^4=(c_2^4+o(1))X^4 .
$$
两表都满足 (9) 所用的 Fourier、三阶和固定除数矩条件，故第二张表在 (Q) 的极限等于 $c_2^4/24$。对照反映的是小偏差在不同中心累积的代价。

**和 [ONEORDER](ONEORDER.md) 的分工。** 该文取短窗，在单个中心上安排局部大、整段互相抵消的信号。这样的局部抵消不会增加 (9) 的整段四次幂。本节在多个不同中心各留一个较小的整段偏差。所有中心已一致为 $o(X)$，仍能使整段四阶和达到临界量级。这里的额外约束是保留每个实际振幅、控制三阶 Gowers 范数，并在删去低系数仿射平面之后测量超额。
**实配检查。** `python3 -B mirror_match.py --verify` 从素数表枚举本节指定的半素数，贪心挑当前剩余配对数最多的新中心，并逐项删除已用位置。取 $c_2=.004$，$X=2^{17},2^{18}$ 时分别得到 26 和 28 个不同中心，每个中心取 1 和 2 对。最少的一轮仍有 119 和 155 个备选。首轮的一个真配对分别为 $(16397,146623)$ 和 $(32773,319943)$，见 [mirror_match.json](mirror_match.json)。该脚本计算匹配位置、各中心期望的最大绝对值与四次方和，集中估计使用上面的证明。
