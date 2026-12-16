# 一条非负的同层合数相关上界足以推出哥德巴赫下界

[B] [推过，条件证明]。这里仅用 Dirichlet GRH 和一条额外上界 (K)。除数权和小模计数见 [SELBERG](SELBERG.md)，同向两线性式见 [PAIRS](PAIRS.md)。以下给出独立可指定的未知函数，不要求分别证明每个形状箱的估计。

## 1　输入只用一个函数

对 $y,y'\ge2$，若两者均平方自由且素因子数相同，记这个数为 k，两份对数素因子列为 $t_i=\log q_i/\log y$、$t_i'=\log q'_i/\log y'$。对固定 $k_0\ge3$ 定义
$$
  K_{k_0}(y,y')=
    \frac{2^{-k}}{k!}
    \left(\prod_{i=1}^k t_i t_i'\right)
    \sum_{\pi\in S_k}\prod_{i=1}^k
                   \frac1{1-t_i t'_{\pi(i)}/2}\qquad(k\ge k_0).        \tag{1}
$$
在其他一切情形取零。顺序可任取。$0\le K_{k_0}\le1$，只要一个输入是素数、半素数或不平方自由的数，它便为零。定义常数
$$
 C_{k_0}=\sum_{k\ge k_0}\sum_{m\in\mathbb N_0^k}
     2^{-k-|m|}\left(\frac{\prod_i m_i!}{k!(|m|+k-1)!}\right)^2.         \tag{2}
$$
所有系数和常数均由 (1)–(2) 给定，可直接计算。

仍令 N 经过偶数，$I=[1/3,2/3]$，$L=\log N$，$\rho=\varphi(N)/N$，$H=\lceil L^{12}\rceil$。取固定足够小的 $\eta>0$，可统一指定 $\xi=\eta/100$。沿用 SELBERG (1) 的非负权 V 和
$$
          w(y)=\prod_{p\le H,\ p\nmid N}
                            \left(\frac p{p-1}1_{p\nmid y}\right).
$$
$V(b)$ 是支撑到 $N^\xi$ 的显式短除数和的平方，在 $P^-(b)>N^\xi$ 上恒一。A、B 遍历二的幂，$N^{2\eta}\le A\le N^{.34}, N/12\le AB\le 2N/3$。斜率 $a,a'\in[A,2A)$ 是满足以下条件的所有整数
$$
      0<|a-a'|<H,\qquad P^-(aa')>N^\eta,\qquad(aa',N)=1 .
$$
记 $J=[B,2B)\cap NI/a\cap NI/a'$，对整数 $b\in J$ 置 $y=N-ab,\ y'=N-a'b$。取
$$
 \begin{split}
 Q_K(a,a')&=\rho^2\sum_{b\in J,\ (b,N)=1} V(b)
         (\log y)(\log y') K_{k_0}(y,y'),\\
 Q_\circ(a,a')&=\sum_{b\in J,\ (b,N)=1} V(b)w(y)w(y').
 \end{split}                                                        \tag{3}
$$
只要求一条上界
$$
 \boxed{\displaystyle
   \frac1L\sum_{A,B}\frac{L^3}{ABH}
           \sum_{a,a'}[Q_K(a,a')-C_{k_0}Q_\circ(a,a')]_+
         \longrightarrow0.}                                         \tag{K}
$$
取每个固定充分小的 $\eta$，没有其他可供选择的形状参数。$[u]_+=\max(u,0)$。由 SELBERG (6)，已知比较总量在上述归一化下有界。故规定全部正部超额是相应比较总量的 $o(1)$ 倍也足够。两条直线都随 b 递减，两个合数的差至多 $O(N^{1-2\eta}L^{12})$。比较项的 $w$ 只查看小素数整除条件，$Q_K$ 的每个非零项用到至少八枚素因子。两边都是在真实整数配对上计数。

**结论。** 设 Dirichlet GRH 与 (K) 成立。
* $k_0=4$ 时，由 [X89 DIRECT (1)](../X89/DIRECT.md) 有 $\liminf g_N\ge.020415992$。若采用 [X93 PAIRGAIN](../X93/PAIRGAIN.md)，则 $\liminf g_N\ge.899201495316$。
* $k_0=3$ 时，仅用 [X89 DIRECT §§2–3](../X89/DIRECT.md) 已有 $g_N\to1$。

其中 $g_N$ 为 $p+q=N,\ p/N\in I$ 的有序双素数目除以 $|I|N S_N/L^2$，$S_N=\rho^{-1}\prod_{p\nmid N}(1-1/(p-1)^2)$。第一行足以给充分大偶数的二元哥德巴赫命题。

## 2　一个固定函数包含哪些平方

用 $j=(k,m)$ 作指标，$k\ge k_0,m\in\mathbb N_0^k$，$\omega_j=2^{-k-|m|}$。在恰有 k 枚不同素因子的平方自由 y 上定义
$$
           G_j(y)=\frac1{k!}\sum_{\sigma\in S_k}
                          \prod_{i=1}^k t_{\sigma(i)}^{1+m_i}.
$$
其余处取零。每个 $G_j$ 非负，且 $G_j(y)\le\prod_i t_i$。逐个位置用几何级数，两个独立排序只剩相对置换，故
$$
       K_{k_0}(y,y')=\sum_j\omega_j G_j(y)G_j(y').
$$
按 PAIRS (1) 的积分，取 $g_j(t)=(1/k!)\prod_i t_i^{1+m_i}$，得到
$$
          c_j=\frac{\prod_i m_i!}{k!(|m|+k-1)!},
       \qquad C_{k_0}=\sum_j\omega_jc_j^2.                           \tag{4}
$$
每个 k 有 $\sum_m\omega_j=1$，$c_j\le1/(k!(k-1)!)$，故常数绝对收敛。

取一个有限指标集 $\mathcal F$，对每个 $j\in\mathcal F$ 用光滑对称截断 $0\le\chi_\delta\le1$，在 $\min t_i\le\delta$ 处为零，$\min t_i\ge2\delta$ 处为一。把 $G_j$ 换成 $G_{j,\delta}=\chi_\delta G_j$，主常数为 $c_{j,\delta}$。这样得到 PAIRS 所需的紧内函数。令
$$
       e(\mathcal F,\delta)=C_{k_0}-
                      \sum_{j\in\mathcal F}\omega_j c_{j,\delta}^2\ge0 .
$$
有限集耗尽且 $\delta$ 足够小时 e 可任意小。

## 3　先跨指标相加，再用正部上界

对任一固定档、任意实数 $0\le u_a\le1$，只用允许的单个粗行 a。按 H 个整数划分小段 U。将 PAIRS §3 的中心化余项用于 $G_{j,\delta}$，记为 $R_j(a,b)$。置
$$
    X_j(u)=\sum_U\sum_{B\le b<2B} V(b)
                           \left|\sum_{a\in U}u_a R_j(a,b)\right|^2 .
$$
这是非负量。固定所需的 $j_0\in\mathcal F$，
$$
              \omega_{j_0}X_{j_0}(u)
                          \le\sum_{j\in\mathcal F}\omega_j X_j(u).    \tag{5}
$$
右侧对角共 $O_{\mathcal F,\delta}(ABL^2)$，见 SELBERG §2。非对角先按 SELBERG (4)–(5) 替换混合项，保持符号。每个 $a,a'$ 对应的内积之和至多
$$
  Q_K(a,a')-C_{k_0}Q_\circ(a,a')+
        e(\mathcal F,\delta)Q_\circ(a,a')+O_{\mathcal F,\delta}(B L^{-6}).  \tag{6}
$$
原因是所有截断后 $\mathcal G_{j,\delta}(y)\mathcal G_{j,\delta}(y')$ 非负，加起来逐点不超过 (3) 的完整合数项。未保留的形状只需支付参考尾 e。这里不能从总正部上界直接推出每个坐标的正部上界，(5) 在总和形成以后才隔离要用的坐标。

记 (K) 中的单档量为 $E_{A,B}^{K}$。用 $u_a u_{a'}\ge0$ 和 SELBERG (6) 对 (5)–(6) 求和，得
$$
    \frac{L^3\omega_{j_0}}{ABH}X_{j_0}(u)
       \le E_{A,B}^{K}+O_{\eta,\xi}(e(\mathcal F,\delta))
                  +O_{\mathcal F,\delta}(L^{-3}+L^5/H).              \tag{7}
$$
乘在 e 上的常数与指标集及截断无关。带符号的 u 先拆正负两部分再分别应用。

取另一端 $\ell\ge3$ 的任意紧内形状 F，按 PAIRS §4 的最小片分解，可将一枚素因子 a 置于 $a\le N^{.339}$，其余 b 使 $V(b)=1$、$\sum |v_b|^2\ll_F B/L$。对固定的有限分离项先取 $\eta$，它只须小于 F 的支撑下端的三分之一。$G_{j,\delta}$ 的小片门槛不限制这个 $\eta$。单式估计在 $\delta$ 固定时有单独的幂节省。PAIRS (7) 的 Cauchy 和单式主项计算结合 (7) 给
$$
     \limsup_N\big|[F,G_{j_0,\delta}]-c_Fc_{j_0,\delta}\big|
                 \ll_{F,\eta,\xi}\sqrt{e(\mathcal F,\delta)/\omega_{j_0}} .
                                                                    \tag{8}
$$
此式先对固定分离项使用。由 DIRECT (2)，
$[|F|,G_{j_0}-G_{j_0,\delta}]=O_{F,j_0}(\sqrt\delta)$，因为 $G_{j_0}\le\prod t_i$ 在小片上可提出 $O(\sqrt\delta)$，其余每片仍有 $t_i^{1/2}$ 的包络。令指标集合耗尽并令 $\delta\downarrow0$，得到 $[F,G_{j_0}]\to c_F c_{j_0}$。再放开 F 的有限分离逼近。这里没有要求 (K) 对任意可变的 g 成立。

## 4　从这些平方恢复全部高层

对固定 k 的任意光滑紧支撑形状，先在全排列上对称化。把权除以 $\prod t_i$ 后，在单纯形上连续延拓为零。以对称多项式一致逼近，乘回后误差至多 $\epsilon\prod t_i$。所得函数是有限个 $G_j$ 的线性组合，误差由 DIRECT (2) 统一控制。故 (8) 已给所有 $\ell\ge3,k\ge k_0$ 的紧内形状弱收敛。后续正是 PAIRS §4 末段，得到 §1 条件结论。

**可替换处。** 证明只用了 (1) 在分离正函数乘积上的正展开、这些函数的线性张成和 (4) 的可积尾。换成其他这类函数仍可得同一推论。反过来，若某列 N 沿所取归约失去固定的双素比例，则先固定有限个 F 与 j 及足够小的参考尾，在 (7)–(8) 即迫使同一 K 的正部超额沿子列不趋零。未知估计属于非负合数相关的范畴，GRH 在这里提供的只是 PAIRS (3) 的单式标定。

## 5　复演和同一组小模观测下的错位

[数值] 在同目录执行 `python3 -B kernel_check.py`，得到 [kernel_check.json](kernel_check.json)。程序使用 [kernel_check.py](kernel_check.py) 中明确列出的缩小参数。两个 N 均用 $D=z=11$ 以便在一个模 2310 的完整周期上逐项比较。有限样例不按 $L^{12}$ 和 $N^\xi$ 取值。

* (2) 按 $n=|m|$ 分组，用 $[u^n](\sum_{r\ge0}(r!)^2u^r)^k$ 一次给出同总阶的分子和。取 $k\le11,n\le94$。固定 k 时，遗漏项用 $2^{-k-n}{n+k-1\choose k-1}/(k!(k-1)!)^2$ 控制。连续项比从首项以后下降，余层同样可按 $1/(k!(k-1)!)^2$ 的相邻比上界。全程用分数给出
$$
  .0000034425428089369530\le C_4\le.0000034425428089369531,
  \qquad .0010439107146249647308\le C_3\le.0010439107146249647309 .
$$
* 另在两份有理形状上，将四个位置分别截到 $m_i\le4$，逐一计算 $5^4=625$ 个特征的乘积，再与 (1) 中每个几何级数取同一截断比较。两个有理数精确相等。
* 在真实整数上检验 $a'y-ay'=(a'-a)N$，两斜率使用同一个 b。另做错位，将第二端 y' 在相同 $b\bmod2310$ 的组中循环移动一次。两个实际整数集合、各端边际、二者在每行的全部模 2310 标签、$V$ 和 $w$ 都不变。该错位破坏共同 b 的方程，单列为对照。下表先计 $K_4$ 非零的真行数，再计错位后的非零数。$Q_K$ 用浮点对数，非零数与完整周期的模型核查用整数和有理数。

| N | $a,a'$ | 候选 b 数 | 真非零数 | 错位非零数 | 真 $Q_K$ | 错位 $Q_K$ |
|---:|---:|---:|---:|---:|---:|---:|
|1048576|37,41|3469|8|14|.0000981980|.0001566275|
|1048576|37,43|3405|19|16|.0001030000|.0001195774|
|12582912|221,223|1616|5|4|.0000430033|.0000324662|

末例的 $221=13\cdot17$ 是合斜率。每个例子完整周期上直接求得的 $\mathbb E_b1_{(b,N)=1}V(b)w(y)w(y')$，都等于 SELBERG §3 的变形二次型乘 $\rho D_z(h)$。程序还分别按两次除数展开和平方和分解核对同一二次型。该复演检验的是代数相容性与共同自变量的作用，不据此推断 (K) 的真伪。
