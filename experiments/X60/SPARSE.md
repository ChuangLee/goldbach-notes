# X59 后续　抽走固定数目的带内因子，余下的精确到整数

[B] 独立分路，2026-12-16。状态为推过。以下一律保留 GRH 与反射平方输入 (R)。本稿用的 (R) 是 Aquila 的 (3) 的 (I) 版，其声明另有行列式证明前件。文献范围、K3 与此稿的交集和未查处列于 SPARSE-SOURCES.md。本稿不作首先得到稀疏层首项的主张。

## 0　可检验输出

令 $N$ 沿偶数趋于无穷，$L=\log N,\ H=\log L$。令 $I\Subset(0,1)$ 为非退化固定区间，$p,q,r$ 均为素数。令
\[
 S(N)=2\prod_{r>2}(1-1/(r-1)^2)
       \prod_{r>2,\ r\mid N}\frac{r-1}{r-2},\qquad
 h_r=\frac{r-1}{r-2}\ (r>2),\quad
 h(m)=\prod_{r\mid m}h_r\quad(m\ \text{奇}),
\]
\[
 B=B_N=\sum_{r\le N,\ r\nmid N}\frac{h_r}{r}
       =H+O(1+\log H).
\]
最后一个估计可把 $r\mid N$ 分在 $r\le L$ 与 $r>L$ 估计。$B$ 可保留目标的所有小因子依赖。

**结论 A。** 取任意 $k=k(N)\to\infty,\ k=o(B)$，则
\[
 \#\{p/N\in I:\Omega(N-p)=k+1\}
  =(|I|+o(1))\,\frac{NS(N)}{L^2}\frac{B^k}{k!}.\tag{A}
\]
另限 $N-p$ 平方自由也同式。固定 $k$ 不在这个极限里。用 $H$ 替换 $B$ 需另有 $k\,|H-B|=o(H)$。

**结论 B。** 从 (A) 左端均匀取 $p$。令 $q=P^+(N-p)$，$m=(N-p)/q$。独立抽 $k$ 个素数 $R_i$，每次在 $r\le N,r\nmid N$ 上以 $h_r/(rB)$ 为概率。任选
$1/10<a<b<1/5$，删除 $\mathcal W=(\exp L^a,\exp L^b]$ 内的因子。对留下的**无序素数多重集的整个分布**，
\[
 \operatorname{TV}\bigl(\operatorname{factors}(m)\setminus \mathcal W,\
       \{R_i:R_i\notin\mathcal W\}_{i\le k}\bigr)=o(1).\tag{B}
\]
删除是在多重集上逐个元素进行。同样允许先固定互不相交的固定比例素端窗口及在其内测试任意外部事件。该结论强于只读 $\Omega$ 或归一化大因子。

例如，$\frac{k}{B}\log(L/\log m)$ 在 $m>1$ 时趋向参数 1 的指数分布。更精确地，把 $m$ 的每个因子 $r$ 放在 $(k/B)\log(L/\log r)$ 处，在任意固定有界区间上得到强度 1 的 Poisson 点过程的有限维极限。这给出了大素数旁边的下一批因子所处的移动尺度。

**结论 C。** 若固定 $k\ge K$，并要求 $m$ 的所有因子都在 $\mathcal W$，则
\[
 \#\{p/N\in I:\ N-p=mq,\ \Omega(m)=k,\
                 r\mid m\Longrightarrow r\in\mathcal W\}
 \sim |I|\frac{NS(N)}{L^2}\frac{((b-a)H)^k}{k!}.\tag{C}
\]
这里及下文 $r\mid m$ 指素数。$K$ 由 (R) 给出，既不随 $N$ 变，也不从七标记结论自动继承具体值。证明 C 时先固定一个精度大于 2 的 (R) 输入，再取由它给出的 $K$。无多计问题，因为此时 $q>N^{1-o(1)}/C$。这个量词与只知全体 $k$ 层有一个固定比例不同。

核心估计 (T) 还允许在一个可用的带元组抽走后，对余下的乘子整数 $u$ **任意赋予**模长不超过一的权。它避免均匀逼近全体乘子标签的维数代价。

## 1　所用的输入

为免端点负担，先对光滑 $w(p/N)$ 证明，$w$ 支持在某个 $[\kappa,2\kappa]\cap[c,1-c]$ 内部，$0<c<1/2$ 固定。最后再固定有限个光滑函数逼近 $1_I$。写 $x=\kappa N,\ l=\log x,\ U=V=x^{1/5}, Z=\exp(l^{.24})$，$R_Z(t)=1_{P^-(t)>Z}$，
$c_V(s)=\sum_{d\mid s,d>V}\Lambda(d)$。

使用 [Aquila 第 4 页引理 2.1](https://hexagonmath.org/pdf/2612.00985v1#page=4) 的 (I) 及 [第 16 页](https://hexagonmath.org/pdf/2612.00985v1#page=16) 的分离手续。固定任意精度 $D$ 和固定对数幂的 Mellin 高度，可先取 $K$。每个固定分离指数向量
$1/10<s_1<\cdots<s_K<1/5$ 定义 $K$ 个带，带 $i$ 为
\[
     \{r\nmid N:\ \exp(l^{s_i})<r\le\exp(2l^{s_i})\}.
\]
记 $\mathcal A$ 为每带一枚的乘积。对筛版 Vaughan 长长盒 $d\asymp M,s\asymp P,\ X=MP\asymp x$，平滑二倍分割 $\eta(A/Y)$，在容许高度内有
\[
 \sum_{\nu\ne0}\left|
 \sum_{\substack{A\in\mathcal A,\ ds+A\nu=N}}
 \eta(A/Y)\alpha_d\beta_s
 \right|^2\ll XY l^{-D}.\tag{R}
\]
其中 $\alpha_d=\mu(d)R_Z(d)1_{(d,N)=1}$，$\beta_s=c_V(s)R_Z(s)1_{(s,N)=1}$，另在两侧放相同的 Mellin 相位以分离 $ds$。这里用源小模取 1 的版本。$x\asymp N$ 满足 (I) 的比例要求。允许常数依赖固定的指数向量。

另用 Dirichlet GRH 下的素数进展估计，每个互素类 $b\bmod Q$，在 $T\asymp N/m$ 的区间 $\mathcal J$ 上
\[
 \sum_{q\in\mathcal J,\ q\equiv b\bmod Q}\log q
 =|\mathcal J|/\varphi(Q)+O(\sqrt T\,L^2),\qquad Q\le N .\tag{P}
\]
这一处是把标准结果单独列成输入。若不取 GRH，也可以直接取 (P)。不使用任何关于 $N-p$ 的整体 Sathe–Selberg 式。

## 2　从定点指数向量到整个网格

给定有限个互不相交、相互有正距离的闭区间 $J_j\subset(a,b)$。在每个 $J_j=[u_j,v_j]$ 内用微带
\[
 2^{t+\theta_j}l^{u_j}<\log r\le 2^{t+1+\theta_j}l^{u_j},
 \quad t=0,1,\ldots,\qquad
 2^{t+1+\theta_j}l^{u_j}\le l^{v_j},
\]
且排除 $r\mid N$。位移 $\theta_j\in[0,1]$。总带数 $M_0\le (.1/\log 2)\log l$，故空/非空模式数 $2^{M_0}\le l^{.1}$。每带素数倒数和为 $\log 2+o(1)$，均匀，删除 $r\mid N$ 的总代价可忽略。

可选一套位移，使每个固定的 $K$ 区组合中，除 $o(H^K)$ 个微带元组外，(R) 以常数 1 和精度 $D$ 成立。证明取精度 $D+2$ 的 (R) 先选 $K$。固定内部指数向量时，存在任一个允许的盒、相位或二倍片违例的指示趋于零。它是可测的，因带在固定高度只在有限个素数阈值变化。有界收敛给其积分为 $o(1)$。每个区的位移独立均匀，积分变到间距 $\log 2/\log l$ 的格子，坏数期望为 $o(H^K)$。对固定有限个区组合相加即可。这个步骤取自 [Aquila 引理 3.1，第 15 页](https://hexagonmath.org/pdf/2612.00985v1#page=15)，本稿后面只要坏元组的**比例**。$H$ 与 $\log l$ 可互换于这里的估计。

令 $P(m)$ 记录这些微带的空非空模式。若模式中存在 $K$ 个均非空、来自不同区、所成元组为好的微带，叫它可用模式。对每个可用模式按固定顺序选一个这样的元组。令 $\mathcal A(P)$ 是这些微带各一枚的积。为研究 C 时可以先令区数很大，在固定这些区后使 $N$ 趋于无穷，最后再让区数增长。其余结论可直接取 $K$ 个区。

## 3　保留余因子整数的转移

固定 $0<\alpha<1/5$。每个可用模式 $P$ 自行选任意函数
$W_P:\mathbb N\to\mathbb C$，$|W_P|\le1$，支撑在 $u\le N^\alpha$。
令
\[
 D_W(m)=\frac{1}{b(P,m)}
   \sum_{\substack{A\mid m\\ A\in\mathcal A(P)}} W_P(m/A),\qquad
 b(P,m)=\#\{A\in\mathcal A(P): A\mid m\},
 \quad P=P(m).
\]
模式不可用时取零。若出现任何所选网格的素数平方整除 $m$，也取零。于是 $|D_W|\le 1$，其支撑有
$m\le N^{\alpha+o(1)}$。在任意固定精度 $A_0>0$，先选 (R) 的精度，比所有进入的对数损耗大即可。上述选择下，**同时对所有 $W$**，
\[
 \begin{split}
 &\sum_{\substack{p+mq=N\\(m,N)=1}}
    w(p/N)\log p\log q\,D_W(m)\\
 &=N\left(\int w\right)
    \sum_{\substack{m\ge1\\(m,N)=1}}
      \frac{S(Nm)}mD_W(m)
       +O_{w,\alpha,A_0}(NL^{-A_0}).
 \end{split}\tag{T}
\]
这个量词允许对每个整数 $u$ 和模式分别取复符号。若想以绝对值求和，可对 $\{(P,u)\}$ 上两侧的质量差取其共轭相位。

### 3.1　长长盒

在 $t\asymp x$ 写
\[
 F(t)=\sum_{\substack{t+mq=N\\(m,N)=1}}\log q\,D_W(m).
\]
限在 $t/N\in\operatorname{supp}w$ 时 $q>N^{1-\alpha-o(1)}>\sqrt N$，因此至多一项，$|F|\le L$。下文先在 $q>\sqrt N$ 上延拓 $F$，原支撑不变。用 $\Lambda(t)$ 代素数，素数幂总误差 $\ll \sqrt N L^3$。筛版 Vaughan 恒等式为 $T_1-T_2+T_3+O(\|wF\|_\infty Z)$，见 [Lü–Wang–Wu v1，第 4 页命题 2.1](https://arxiv.org/pdf/2610.20242v1#page=4)。$T_3$ 恰以 $d>U,s>V$ 的 $\alpha_d\beta_s$ 为系数，先不加与 $N$ 的互素限制。若粗因子与 $N$ 不互素，$t$ 是某个 $r\mid N,r>Z$ 的倍数，至多 $O(NL/Z+L)$ 个，因子权用二次矩代付，损失任意对数精度皆可。

固定可用模式 $P$ 和所选元组。任取 $A\in\mathcal A(P)$，在 $N-t=A\nu$ 中从 $\nu$ 恢复 $q=P^+(\nu)>\sqrt N$ 与 $u=\nu/q$，无这样的 $q$ 时取零。对未选中的微带按 $u$ 的命中与否核模式。所选带必命中，若带 $i$ 在 $u$ 中有 $b_i(u)$ 枚不同素因子，则
\[
 b(P,Au)=\prod_{i\ {\rm selected}}(1+b_i(u))
\]
在 $Au$ 没有网格素数平方因子时成立。因此该项权可写成
\[
 1_{(u,N)=1}\,1_{\rm pattern}\,
 \log q\,W_P(u)\prod_{i\ {\rm selected}}(1+b_i(u))^{-1},
\]
只依赖 $\nu$，模至多 $L$。把网格平方限制在这一表达式里先去掉，所多出的 $N-t$ 属于
\[
 \bigcup_{r\ {\rm grid}}\{v\le N:r^2\mid v\}.
\]
其大小 $\ll N\exp(-l^a/2)$，$r$ 均大于 $\exp(l^a/2)$。同一模式每个 $A$ 是 $N-t$ 的一个因子，只有一个带内拆法。所有重数由固定次的 $\tau(t)\tau(N-t)$ 和至多 $L$ 个模式控制，故 Cauchy 及除数矩给任意对数精度的余项。

分离光滑 $w(ds/N)$ 时 Mellin 高度取固定大对数幂，尾部用光滑性和刚才的绝对矩。每个标记二倍片 $A\asymp Y$，余商正且 $\nu\ll N/Y$。Cauchy 与 (R) 给
\[
  L(N/Y)^{1/2}(XY l^{-D})^{1/2}\ll N L^{1-D/2}.
\]
长长盒数 $O(L^2)$，标记二倍片数 $O_K(L)$，模式数至多 $L$。高度可先取 $L^{A_0+30}$，Mellin 范数 $O_w(1)$，再取 $D=2A_0+60$ 或更大，最后取 $K$。这样所有损耗都与 $K$ 无关。只要 $w$ 固定，不同光滑函数可以共用这一精度和 $K$。

### 3.2　短长盒

在 $T_1,T_2$ 中先对每个允许的 $m$ 固定其权，完全不用分解 $m$。记 $Q$ 为外层粗因子，在 $T_1$ 是 $d\le U$，在 $T_2$ 是 $d f$，$d\le U,\ f\le V$。两者都有 $R_Z(Q)=1,Q\le x^{2/5}$，内层权分别是 $\log(t/d)$ 和 1，且需 $Q\mid t,\ R_Z(t)=1$。外系数为 $\mu(d)$ 或 $\mu(d)\Lambda(f)$，同一个 $Q$ 后者的绝对和至多 $\log Q$。

用 $\sum_{\ell\mid P(Z),\,\ell\mid t}\mu(\ell)$ 展开 $R_Z(t)$，其中 $P(Z)=\prod_{r\le Z}r$。截在 $\omega(\ell)\le C\log L$。点态尾至多 $2^{\omega(t)}1_{\omega(t)>C\log L}$。$Q\mid t$ 的重数至多 $\tau(t)$，$m$ 仍唯一。用 $1_{\omega(t)>C\log L}\le e^{\omega(t)}L^{-C}$ 及固定除数矩，$C$ 取足够大即可。保留的 $\ell\le Z^{C\log L}=N^{o(1)}$。

因 $(m,N)=1$ 且 $q>\sqrt N>Q\ell$，非空的项有 $(Q\ell,Nm)=1$。进展为
$q\equiv N\overline m\bmod Q\ell$。按 (P) 和分部求和，用
\[
 \frac1{m\varphi(Q)\varphi(\ell)}
     \int w(t/N)\{\log(t/d)\ \text{或}\ 1\}\,dt
\]
代掉对 $q$ 的 $\log q$ 加权和。累计误差至多
\[
 N^{2/5+o(1)}\sum_{m\le N^{\alpha+o(1)}}\sqrt{N/m}
 \le N^{9/10+\alpha/2+o(1)},
\]
严格小于 $N$ 的固定幂。到这里为止任给绝对值不超过一的乘子权均可。

### 3.3　逐个乘子的主项

写 $\mathcal P_Z=\prod_{r\le Z}(1-1/r)$。$\ell$ 的主项可放回全和，因截尾绝对值至多
$L^{-C}\prod_{r\le Z}(1+e/(r-1))$。故它给
\[
 \prod_{\substack{r\le Z\\r\nmid Nm}}(1-1/(r-1)).
\]
粗 $Q$ 满足 $\varphi(Q)^{-1}=Q^{-1}(1+O(L/Z))$，且 $Q$ 的互素限制可删，因涉及 $r\mid Nm,\ r>Z$ 的调和质量 $\ll L^{O(1)}/Z$。于是其余系数在 $t\asymp N$ 为
\[
 \sum_{d\le U}\frac{\mu(d)R_Z(d)}d(\log t-\log d)
 -\left(\sum_{d\le U}\frac{\mu(d)R_Z(d)}d\right)
  \left(\sum_{f\le V}\frac{\Lambda(f)R_Z(f)}f\right)
 =\mathcal P_Z^{-1}+O_J(L^{-J})
\]
对任意固定 $J$ 成立。最后一步可由
$\mu R_Z=\mu * 1_{P^+\le Z}$ 直接看出。卷积中光滑因子 $v\le\sqrt U$ 时用
$\sum_{d\le U/v}\mu(d)/d=O_J(L^{-J})$ 与
$\sum_{d\le U/v}\mu(d)\log d/d=-1+O_J(L^{-J})$，它们来自经典 PNT 和 $1/\zeta$ 在 1 的简单零。大 $v$ 部分用
\[
 \sum_{\substack{v>\sqrt U\\P^+(v)\le Z}}\frac1v
 \le U^{-1/(2\log Z)}\prod_{r\le Z}
     (1-r^{-1+1/\log Z})^{-1}
\]
消去，右边是 $\exp(-cL^{.76})L^{O(1)}$。两个局部乘积相乘恰是 $S(Nm)$ 截至 $Z$，延长余项为 $O(L^{O(1)}/Z)$。最后 $\sum_m1/m\ll L$，任意精度中预留一幂。即得 (T)。

## 4　不用大模进展的尾部

先列一个按单个乘子的上界。对每个 $(m,N)=1$，$N/m$ 充分大，
\[
  \#\{q\le N/m:\ q,N-mq\ {\rm prime}\}
      \ll \frac{N S(Nm)}{m\log^2(N/m)}.\tag{U}
\]
确实，对 $q$ 和 $N-mq$ 两根同时作 Selberg 上界筛，$r\mid Nm$ 时一根，其余两根。$\ell=2$ 是一根。取 $T=N/m,\ z=T^{1/64}$，见 [Aquila 第 17 页引理 4.1](https://hexagonmath.org/pdf/2612.00985v1#page=17) 的证明，两个素数其中之一 $\le z$ 的个数 $O(z)$。局部积除以 $\prod_{r\le z}(1-1/r)^2$ 得 $S(Nm)$ 的截断，上界只需常数倍。这里 (U) 是实素数计数，未用任何关于联合素性的猜测。

若 $(N-p,N)>1$ 则 $p\mid N$，在 $p/N\in I$ 时至多 $O_I(1)$ 个。以下均删去。令 $v=N-p,\ q=P^+(v),\ m=v/q$，并取 $\Omega(v)=k+1$。由于 $v\gg_I N$，有 $\log q\ge(L+O_I(1))/(k+1)$。将 $q$ 按
\[
 \frac{L}{d+1}<\log q\le\frac{L}{d},\quad
 1\le d\le k+2
\]
分组。任意固定 $\delta>0$，在 $m>N^\delta$ 处，用 (U) 并利用 $r\mid m\Rightarrow r\le N^{1/d}$，可得总数至多
\[
 \ll\frac{NS(N)}{L^2}
 \sum_{d=1}^{k+2}(d+1)^2
 \sum_{\substack{\Omega(m)=k,\ (m,N)=1,\ \log m>\delta L\\
                    P^+(m)\le N^{1/d}}}\frac{h(m)}m.\tag{4}
\]
内和满足
\[
 \ll_\delta \frac{B^k}{k!}\frac{k}{B}e^{-\delta d}.\tag{5}
\]
为证此式，记 $t_r=e^{d\log r/L}$，$r\le N^{1/d}$ 时 $t_r\le e$。在 $d\le k+2$ 上 $d/L=o(1)$。求
\[
 F_d(X)=\prod_{\substack{r\le N^{1/d}\\r\nmid N}}
    \left(1+\frac{h_r t_r X}{r-t_r X}\right),
 \qquad
 B_d=\sum_{r\le N^{1/d},\,r\nmid N}h_r t_r/r.
\]
$B_d$ 比 $t_r$ 全换为 1 的值大 $O(1)$，因为
$\sum_{r\le N^{1/d}}(\log r)/r\ll L/d$。两者都是 $B-O(\log(2d))+O(1)\sim B$，且至多 $B+O(1)$。
对 $|X|\le1/4$，$e^{-X B_d}F_d(X)$ 一致有界，常数项为 1，线性项为 0。只需把局部一次项消掉后用 $\sum_r r^{-2}<\infty$。取系数并用
$(k)_j/B_d^j\le(k/B_d)^j$，这里 $(k)_j$ 是下降阶乘，得
\[
 [X^k]F_d(X)=\frac{B_d^k}{k!}(1+O((k/B)^2)).
\]
同理对 $t_r=1$。相减后系数是以 $e^{d\log m/L}-1$ 加权的质量，至多 $O((B^k/k!)k/B)$。除以 $e^{\delta d}-1$ 得 (5)。代回 (4)，所有 $m>N^\delta$ 的真实解所占归一化质量为 $O_\delta(k/B)$。

## 5　调和抽样与还原

对 $(m,N)=1,\Omega(m)=k,\ P^+(m)\le N$，取质量 $h(m)/m$。第 4 节同一系数法给总质量
\[
 M_k=\frac{B^k}{k!}(1+O((k/B)^2)).
\]
归一化后的分布与将独立 $R_1,\ldots,R_k$ 相乘的分布在总变差上差 $O((k/B)^2)$。证明是独立抽样的重复概率至多
$\binom k2\sum_r(h_r/(rB))^2=O((k/B)^2)$，互异时每个乘积的质量恰为 $k!h(m)/(mB^k)$。同一个论证也给平方自由版本。由 (5) 的 $d=1$ 或由独立抽样的 $\mathbb E\log m\ll kL/B$，任何固定 $\delta>0$ 有 $\log m/L\to0$ 依概率成立。

取 §2 的 $K$ 个区。每个区的网格带合起来在独立抽样中占一个固定正比例加 $o(1)$。当 $k\to\infty$ 时所有区都出现的概率趋向一。按独立抽样的顺序在每个区取第一次出现的素数，条件于抽到的区号序列，这些素数独立，每一微带在各自区内的概率为 $O(1/H)$。故所成坏元组概率为 $o(H^K)O(H^{-K})=o(1)$。这不要求 $k$ 增长速度超过任何给定函数，也不要求 (R) 的指数一致速率。不可用模式与重复因子的调和质量均为 $o(M_k)$。对 $m\le N^\alpha$，由 (U) 它们在真实双素上也只有 $o(NS(N)M_k/L^2)$。

取 $\|G\|_\infty\le1$ 为外部多重集的任意函数。把
\[
 W_P(u)=1_{u\le N^\alpha}\,
    1_{\Omega(u)=k-K}\,G(\operatorname{factors}(u)\setminus\mathcal W)
\]
放入 (T)。从每个 $m$ 中删去的 $K$ 个因子均属于 $\mathcal W$，这是因为先在开区间 $(a,b)$ 内取固定闭区间，$l/L\to1$。对每个 $m\le N^\alpha$ 且模式可用、网格无平方的整数，$D_W(m)$ 正好是目标权。$m>N^\alpha$ 的额外项可并入 (4) 与 (5)；其支撑中 $q$ 仍是唯一最大素因子。两侧均能忽略小质量的异常项。$\log p/L$ 一致趋于 1，$\log q/L$ 在主质量上趋于 1，因为 $m>N^\delta$ 对每个固定 $\delta>0$ 已处理。只需先取 $N\to\infty$ 再取 $\delta\downarrow0$。所以
\[
 \sum_{\substack{p:\ \Omega(N-p)=k+1}}
  w(p/N)\,G(\operatorname{factors}(m)\setminus\mathcal W)
 =
 \frac{NS(N)}{L^2}\frac{B^k}{k!}
 \left\{\left(\int w\right)
 \mathbb E\,G(\{R_i:R_i\notin\mathcal W\})+o(1)\right\}.\tag{6}
\]
余项对 $G$ 一致。取 $G=1$，再以非负光滑函数控制边缘窗，即得固定区间的 (A)、(B)。若用 (T) 的 $O(NL^{-A_0})$，这里取固定 $A_0>2$ 足够。

在 (C) 的设置，素数概率换成只在 $\mathcal W$ 中按 $h_r/r$ 归一化的概率，调和质量为 $((b-a)H)^k/k!(1+o(1))$。先设 $k\ge K$ 固定，把 $(a,b)$ 分成 $J$ 个等长区，每个区向内缩去相对 $1/J$ 长度。独立抽样的前 $K$ 个素数全部进入保留区并各居不同区的概率至少 $1-O_K(1/J)+o(1)$。在这件事下坏元组概率仍为 $o_J(1)$。先取 $N\to\infty$ 再取 $J\to\infty$。选 $W_P$ 时另限 $u$ 的每个素因子属于 $\mathcal W$，不必再估大乘子尾。即得 (C)。

## 6　移动边界

给每个独立 $R_i$ 赋坐标 $T_i=(k/B)\log(L/\log R_i)$。对固定 $0\le s<t<\infty$，
\[
 \Pr(T_i\in[s,t])=(t-s)/k+o(1/k).
\]
这是 Mertens 公式，因为下端 $\log R_i=L\exp(-tB/k)=L^{1-o(1)}$，远离 $\mathcal W$，去掉 $r\mid N$ 的影响小于 $o(1)$ 的倒数质量。多项分布给独立 Poisson 增量。由 (B)，实际 $m$ 的这些坐标同样成立。

为了把最大因子的 $\log r$ 换成 $\log m$，不能直接付 $(k/B)\log k$。固定大 $T$，取 $D=L\exp(-TB/k)$。独立样本中 $\log R_i\le D$ 的对数和期望 $\ll (k/B)D=o(D)$，而 $\log R_i>D$ 的个数依概率有界。删除 $\mathcal W$ 内因子后仍有同样的概率上界，由 (B) 回到真样本。被删部分对数最多 $kL^b=o(D)$。存在一个 $\log r>D$ 的概率趋于 $1-e^{-T}$，故在该事件上 $\log m/\log P^+(m)$ 依概率有界。乘以 $k/B\to0$ 后其对数趋零。最后令 $T\to\infty$ 即得
\[
 \frac{k}{B}\log\frac L{\log m}\ \Rightarrow\ \operatorname{Exp}(1).
\]
这一步适用于 $k=o(B)$ 的整个区间。

## 7　空白

* 本文每次将不可用模式的质量归给逐乘子上界。$k=0$ 的点全部不可用，$k=1$ 的点全部不能供应 $K>1$ 的元组。
* (T) 允许网格抽掉的 $K$ 枚素数以外的真值。把权也放在这 $K$ 枚具体素数上时，$\nu$ 恢复不了所选 $A$。仅据 (R) 不能消去这个损失。
* K3 的原文若已有 (A)，则独立应用集中于 (B)、(T)、移动边界及在给定外部整数上的版本。当前前例范围列在 SPARSE-SOURCES.md。


## 8　加强 B，可只擦去恰好 K 枚素数

固定 $K$ 个分离的闭区间 $J_i\subset(a,b)$，用 §2 同一选择的网格。对 (A) 真实样本及独立样本分别做如下观测。

* 在第 $i$ 区网格中，从出现的素因子中均匀取一枚，各区独立。记下每一枚所处微带的编号。
* 保留其余所有素因子的精确值。亦即输出未擦去部分的整数 $u$ 和已擦去的 $K$ 个带号。
* 若有重复因子或某个区没有因子，输出空记号。

两种观测的分布在总变差上相距 $o(1)$。这里 $K$ 固定，不随 $k$ 增长。观测前 $\Omega(m)=k$；成功后准确保留了 $k-K$ 枚素数。

证明时可先在坏元组上也输出空记号。独立模型给坏元组的概率为 $o(1)$，因为条件于各区命中次数，每区被选中的微带概率至多 $O(1/H)$。在调和测度上按平方自由比较有相同结论。在真实样本上用 (U)、(4)、(5) 及 (A) 也有相同结论。对非空观测取任意有界测试 $G(\mathbf b,u)$。$\mathbf b$ 表示一个好的微带元组。在 §3 中把 $D_W$ 改成
\[
 \sum_{\mathbf b\ {\rm good}}
 \ \sum_{\substack{A\mid m\\ A\in\mathcal A(\mathbf b)}}
 \frac{1_{\Omega(m)=k}\,1_{m/A\le N^\alpha}\,
       G(\mathbf b,m/A)}{\prod_{i=1}^K R_i(m)} ,
\]
其中 $R_i(m)$ 是第 $i$ 区网格的不同因子总数。此式在有重复或某区为空时取零，且模至多 1。§3.1 的长长项固定 $\mathbf b$ 后，$R_i(m)=1+R_i(u)$，$u=m/A$。平方自由条件可保留 $u$ 平方自由，遗漏的交叉平方仍落在微带大素数的平方倍数中。所需元组仅 $O(H^K)=L^{o(1)}$ 个。§3.2、§3.3 的证明逐个 $m$，权可任取。于是 (T) 仍成立。其余用 §5 的还原。证明不依赖于 $G$ 的复杂度。

还可以在共同的有限精度下记录 $\log m$。对任意固定 $C>0$，将 $\log m$ 加入分辨率 $L^{-C}$ 的**平滑**格子。具体取非负 $G_0\in C_c^\infty((-2,2))$ 满足 $\sum_{j\in\mathbb Z}G_0(t-j)=1$，整数标签 $j$ 以概率 $G_0(L^C\log m-j)$ 输出。选 (R) 时将高度和精度加大固定量，$K$ 可随 $C$ 增大，结论不变。因为
\[
 \log m=\log(N-ds)-\log q
\]
在长长盒上成立，$q$ 由余商恢复。先 Fourier 展开平滑格子，对高度 $|\xi|\le L^{C+2}$ 的 $\log m$ 相位，把 $q^{-i\xi}$ 放入余商权，$(1-ds/N)^{i\xi} w(ds/N)$ 做 Mellin 分离。支撑远离 1，任意阶导数按固定次多项式增长。Mellin 截在 $L^{C+A_0+40}$，尾部可任意对数节省，范数代价为固定对数幂。格子只有 $O(L^{C+1})$ 个，先固定 $C$ 再选 (R) 即可。短长项仍按 $m$ 固定。此版本没有把硬边界上的质量当成已控制。


## 9　复现

在本目录运行 `python3 -B sparse_probe.py`，结果见 sparse_probe.json。对实际素数地址 $N=130042,317266,640018$，取两个演示用的小素数区，逐个对照 $(t,\mathbf b,u,q)$ 上的有理质量。直接枚举与余商恢复的全部 $135,354,729$ 个原子分别一致。去掉交叉平方检查后多出 $31/2,31,395/6$ 的质量，程序逐项核对其补数确有带素数的平方。另给两组真实素数值组成的合成配对，删去任一坐标后的边际完全相等，全配对总变差为 1。小素数区只是有限代数测试，数值没有验证 (R) 或大数极限。
