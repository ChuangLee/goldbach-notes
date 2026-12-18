# 用一处原点和两批远点保存同一个根

[B] X132 · [推过，依赖普通 Elliott–Halberstam 分布假设]。接 [X131 的 (F3)](../../X131/audit/FRONT.md)。原文定位见 [sources](sources.jsonl)。

## 命题

记 $\mathrm{EH}[\theta]$ 为 [Polymath 8b 命题 2.2](https://arxiv.org/pdf/1407.4897#page=6) 所写的普通素数分布假设。若它在某个
\[
                      1-e^{-2}<\theta<1
\]
成立，则存在无穷正整数集 $B,C$，满足
\[
          B\cup C\cup\{b+c:b\in B,\ c\in C,\ b<c\}
                                   \subset\mathbb P-1 .                \tag{1}
\]
取两列交错递增即可。另可使 $B$ 中每个固定有限前缀连同 $0$ 在一列共同的区间 $(X,2X]$ 内有至少 $X/(\log X)^D$ 个平移全为素，$D$ 可依赖前缀。

[Li–Su 注 13.2](https://arxiv.org/pdf/2610.39637#page=66) 末尾提出了 (1)。他们的定理 13.1 无条件给出 $C$ 及有序和的要求。补上 $B$ 是这里要做的事。[Kra 等猜想 4.3、附录 B](https://arxiv.org/pdf/2311.06197#page=22) 在 Dickson 猜想下能把两列取成同一列，还能规定任意固定项数。这里的假设只估一枚素数在等差数列中的分布。

## 三个事件怎么相互排斥

在普通整数上准备一枚原点 $0$，一列有限块 $H_i$，每块再带一列有限块 $K_{i,j}$，$i,j\ge1$。各块不交，元素正偶。取 $i\to\infty$ 时 $\min H_i\to\infty$，固定 $i$ 取 $j\to\infty$ 时 $\min K_{i,j}\to\infty$。要求
\[
   h+1,\quad k+1,\quad k-h+1\in\mathbb P
                 \qquad(h\in H_i,\ k\in K_{i,j}),\qquad k>h.          \tag{2}
\]
还要求连同 0 的所有位置之并可容许，即对每个素数都漏一个余类。各块所需的大小可预先任意给定，下节给出无条件构造。

令 $F$ 是 $\mathbb P-n$ 在 $n\to+\infty$ 时的一幅逐位极限。称 $a\in F$ 和无穷多个满足 $h>a,\ h\in F,\ h-a+1\in\mathbb P$ 的 $h$ 构成一颗星。若有星，交错取 $b=h-a$ 和 $c=n+a-1$。每次令 $n$ 在逼近列上足够晚，见证先前所有 $h$ 及 $a$。于是得 (1)。反之沿 $c+1$ 取收敛子列即得到以 $0$ 为根的星。

给这些真极限上一份概率或有限正测度 $\mu$，写
\[
 R=\{0\in F\},\qquad U_i=\{H_i\cap F\ne\varnothing\},\qquad
 V_{i,j}=\{K_{i,j}\cap F\ne\varnothing\}.
\]
若几乎处处没有星，由 (2) 和有界收敛，
\[
   \mu(R\cap U_i)\longrightarrow0,\qquad
   \mu((R\cup U_i)\cap V_{i,j})\longrightarrow0
                    \quad(j\to\infty,\ i\text{ 固定}).             \tag{3}
\]
第二式用了 $H_i$ 有限。若每个块的命中质量都至少 $b$，先让 $j$ 走远再让 $i$ 走远，则
\[
                         \mu(R)+2b\le \mu(\text{全体}).             \tag{4}
\]
这正是固定团的大小没有交代的部分。第一步取极限时，整块的根一个都不能换。

## 怎样造无条件的三层位置

按顺序逐个添块，每个 $K_{i,j}$ 都排在对应 $H_i$ 之后。所有位置都越过先前所有点。已在每个 $\ell\le P$ 的素数模上选好漏类 $b_\ell\ne0$。每添一块前，把 $P$ 升到大于本步结束时累计点数与累计 $H$ 块数之和加十。新开的每个素数模上，避开已选点及下述每个旧 $H_i$ 留下的一枚极限余数，再选漏类。设 $W_*=\prod_{\ell\le P}\ell$。

添 $H_i$ 时，先取任意大的有限团 $v_1<\cdots<v_m$，各点均为 $W_*$ 的倍数，间距超过已选位置及 $i$，且每个正差加一都是素数。用 [Green–Tao–Ziegler 线性素式定理](https://arxiv.org/pdf/1607.06625#page=2) 于所有 $1+W_*(x_s-x_r)$，$r<s$。任两式无平行，零输入在所有模上给单位。可先把 $P$ 增到大于 $m$，其中 $m$ 只依赖所需的块长。于是 $(-v_r)_r$ 可容许。用 [Polymath 的筛权](https://arxiv.org/pdf/1407.4897#page=11) 给这份负移位元组，取无条件的 $\mathrm{EH}[2/5]$，让 $n\equiv1\pmod {W_*}$。随 $m$ 大，能在同一批任意大的 $n$ 上保住至少 $|H_i|+1$ 个 $n-v_r$ 同时为素。具体地，下文的单块函数 (7) 缩到 $1/10$，其平均命中数越过 $|H_i|$，固定有限个下标用抽屉原理。$W_*$ 是固定数，最终整除筛权的 $W$。负移位也可把整组同加一个常数再改写中心和余数。

令 $a$ 为这些 $v_r$ 的最小者，其他所留位置减去 $a$ 得 $H_i$。每个 $k=n-a-1$ 都满足 (2) 的后两条且 $k\equiv0\pmod {W_*}$。从这列 $k$ 取一条子列，在每个固定素数模上最终稳定，极限余数记为 $u_{i,\ell}$。这就是以后开新素数时要避的余数。早已开过的素数上它为零。

添 $K_{i,j}$ 时，从第 $i$ 条子列足够远处拿所需数量的点，使它们在已开全部素数模上均取 $u_{i,\ell}$。这样每步都保留全部漏类。小模数、固定点与将来才开的素数模都得到了处理。

## 同一个筛上对每个块单独估价

取 $T<\theta/2$。给定非零实函数 $f$，光滑、支撑紧含于 $[0,T)$，及容差 $\eta>0$。按添加顺序以 $D_r$ 通称各块。只要块长预先取到足够大，便有一份同一的有限正测度，满足
\[
 \mu(\text{全体})=\int f^2,\qquad \mu(R)=\Big(\int f\Big)^2,\qquad
 \mu(D_r\cap F\ne\varnothing)\ge\int_0^T(T-t)f(t)^2\,dt-\eta
                     \quad\text{对所有 }r.                       \tag{5}
\]
特别是 $T$ 可以接近 $\theta/2$。若对整段 $f$ 统一扣掉最右端的支撑，再用剩下的长作二阶矩，这一步就会失去关键的正量。

### 矩的约定

取 $\sigma_r>0$ 满足 $T+\sum_r\sigma_r<\theta/2$。每次先固定前 $L$ 块及原点，坐标数 $d$。在 $(x,2x]$ 取 [Polymath 定理 3.5(i)、3.6(i)](https://arxiv.org/pdf/1407.4897#page=11) 的 $W,B_x=(\varphi(W)/W)\log x$ 及任一相容 $n\equiv b\pmod W$。对光滑一元函数 $u$ 写
\[
     U(s)=\int_s^\infty u(t)\,dt,\qquad
     \lambda_U(m)=\sum_{a\mid m}\mu_{\rm Mob}(a)U(\log a/\log x).
\]
把有限张量 $P=\sum_\gamma\prod_h u_{\gamma,h}(t_h)$ 送到
$A_P(n)=\sum_\gamma\prod_h\lambda_{U_{\gamma,h}}(n+h)$。
用 $[Y]=(B_x^dW/x)\sum_{n\equiv b\bmod W}Y(n)$，求和限于上述区间。写 $M_hP=\int P\,dt_h$，$1_h=1_{n+h\in\mathbb P}$。有
\[
 [A_PA_Q]\to\langle P,Q\rangle,\qquad
 [1_h A_PA_Q]\to\langle M_hP,M_hQ\rangle .                        \tag{6}
\]
第一条需要每对张量各坐标支撑右端之和小于 1。第二条删去坐标 $h$ 后要小于 $\theta$，且 $h$ 处右端小于 1。素数位只剩 $U(0)$，把素数权除以 $\log x$ 后主尺度相同。交叉项去权可用两项平方控制绝对值。下文每个张量的全部支撑右端之和都小于 $\theta/2$，只有补入一维筛权时须重查。

### 每块的张量

对第 $r$ 块，$m=|D_r|$，取 $\|P_r\|_2=1$ 的有限光滑张量和，逐项支撑右端之和小于 $\sigma_r$。记
\[
     m_r=\sum_{h\in D_r}\|M_hP_r\|^2,\qquad
     l_r=\sum_{h\ne k\in D_r}\|M_hM_kP_r\|^2.
\]
在固定 $\sigma_r$ 下，可以使
\[
                         m_r\to\infty,\qquad
                         l_r\le(1+o(1))m_r^2.                       \tag{7}
\]
后一条需要常数趋于 1。取 $A=m(\log m)^{3/2}$，$w(t)=(1+At)^{-1}$ 于 $[0,1]$，$a=\int w^2=1/(1+A)$，$b=\int w=\log(1+A)/A$。将 $\prod w(t_i)$ 截到 $\sum t_i\le1$。独立密度 $w^2/a$ 下坐标和的期望为 $O((\log m)^{-1/2})$。平方范数为 $(1+o(1))a^m$。其余坐标和至多 $1/2$ 时把一枚坐标积到 $1/2$ 即有 $(1-o(1))b$，故单坐标积分的平方范数为 $(1+o(1))a^{m-1}b^2$。双坐标上界 $a^{m-2}b^4$ 直接去掉截断。归一化后缩到 $\sigma_r/2$，单坐标比值乘 $\sigma_r/2$，双坐标比值乘 $(\sigma_r/2)^2$，而 $mb^2/a\to\infty$。用单纯形内部光滑矩形张量作足够准确的 $L^2$ 逼近，再归一化。各积分算子在有界盒上连续，便得 (7)。

### 原点取两份函数

记 $P=\bigotimes_{r\le L}P_r$，$A_u=A_{u\otimes P}$，原点放 $u$。用 $[A_f^2\,\cdot\,]$ 给平移 $\mathbb P-n$ 计质量。总量及原点质量由 (6) 直接得 (5) 前两式。固定一块 $D_r$，记 $Z=\sum_{h\in D_r}1_h$。

选有限多个不交小区间，右端 $t_s<T$。在各区间内取光滑函数 $g_s$，令 $g=\sum_sg_s$。则
\[
   [Z A_f A_g]\to m_r\langle f,g\rangle,\qquad
   \limsup [Z^2 A_g^2]\le
       m_r\|g\|^2+(1+\epsilon)l_r\sum_s{\|g_s\|^2\over T-t_s}.       \tag{8}
\]
为看第二式的非对角，取 $h\ne k$。每个 $s$ 选一元光滑 $w_s$，支撑在 $[0,T-t_s)$，积分为 1，平方范数至多 $(1+\epsilon)/(T-t_s)$。在 $1_h1_k=1$ 时，可把 $A_g$ 恰换成
\[
                    A_{\sum_s g_s\otimes (M_kP)\otimes w_s},
\]
其中 $w_s$ 填回第 $k$ 位。再放掉 $1_k$，平方非负，留 $1_h$ 用 (6)。每项支撑代价不超过 $t_s+T-t_s+\sum_r\sigma_r<\theta/2$。不同 $s$ 的交叉积分在原点正交，遂有 (8)。这一步对每一对单独作上界，主测度保持同一份。

由 Cauchy–Schwarz，
\[
   [1_{Z>0} A_f^2]\ [Z^2 A_g^2]\ge [Z A_f A_g]^2.
\]
取 $g_s$ 逼近区间上 $(T-t_s)f(t)$ 的截断，令区间分割充分细，$\epsilon$ 充分小。由 (7)、(8) 得质量下界逼近
\[
        {\langle f,(T-t)f\rangle^2\over\int (T-t)f^2}
                   =\int (T-t)f^2 .
\]
先选定这批测试函数，再逐块指定保证误差小于 $\eta$ 的有限块长。估计与截到哪一块 $L\ge r$ 无关。让 $x\to\infty$ 再对 $L\to\infty$ 取弱子极限。每个有限坐标事件开闭，极限仍有 (5)，支撑在真平移极限中。

### 共同的定量尺度

可在上述所有选择前，从二进尺度中先取一条子列，使每个有限位置集 $S\subset\mathbb Z$ 及整数 $D\ge1$ 的条件
\[
           \#\{x<n\le2x:n+S\subset\mathbb P\}\ge x/(\log x)^D
\]
最终恒真或恒假。对于固定 $L$，若某个有限柱集在第一重极限中有正质量，则在这条子列上有至少上述规模的整数见证。确实，固定张量 $A_f^4$ 的和至多 $x(\log x)^{O(1)}$，由除数函数的固定次矩界及 Hölder 得到。用 Cauchy–Schwarz 去权，正质量给无穷多次达到某一固定对数幂下界，故最终成立。第二重极限支持点的任一固定窗口在某个第一重极限中有正质量。这给全部有限窗同一条尺度列。再把根 $a$ 平移回零时，常数平移每个区间至多损失 $O_a(1)$ 个端点，增一对数幂即可。

## 最后取一次函数

把 (5) 代入 (4)。若支撑中没有星，每个 $\eta>0$ 都有
\[
                \Big(\int f\Big)^2\le
                    \int_0^T(1-2T+2t)f(t)^2\,dt+2\eta .
\]
右边去掉 $2\eta$ 后，左边与右边之比的上确界为
\[
      \int_0^T{dt\over1-2T+2t}={1\over2}\log {1\over 1-2T}.
\]
Cauchy–Schwarz 取上界，用 $f(t)=1/(1-2T+2t)$ 的光滑截断逼近。取 $1-e^{-2}<2T<\theta$，上确界大于 1。先取一个严格越过的 $f$ 再定足够小的 $\eta$，矛盾。故有同一个根与无穷多个后继。
