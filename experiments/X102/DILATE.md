# X102 · 把一个隐蔽的和放进整群，反例逼出要删的一类边

[B] [推过，用 Dirichlet GRH]。从 [TRACE 内审](TRACE_REVIEW.md) 中每个 b 的全段读数出发。第一版全群条件被整乘反例推翻。下面的版本只问异常乘数的数量。它与 [TRACE](TRACE.md) 的总量条件分开使用。

## 1　给定模数后的实验

用 TRACE 的 $N,L,I,\rho,z,w$。取 $U=(\mathbb Z/N\mathbb Z)^\times$，剩余类的代表 $[a]_N$ 在 $[0,N)$ 中。用一个固定向量同时存入所有紧内字串。先按 $2^{-j}$ 的概率选 $j\ge1$。若 y 平方自由且 $k=\omega(y)\ge4$，写 $t_i=\log q_i/\log y$。以概率 $\prod_i\chi(jt_i)$ 保留此次试验，$\chi$ 是固定光滑开关，在 $[0,1]$ 为零，$[2,\infty)$ 为一，取值在 $[0,1]$。再按 TRACE §1 发送字串。其余情况无输出。第 $\alpha=(j,k,m_1,\ldots,m_k)$ 个坐标记录输出 j 以及串 $(1+m_1,\ldots,1+m_k)$ 的概率
$$
 G_\alpha(y)=2^{-j-(k+|m|)/2}\prod_i\chi(jt_i)
                 \frac1{k!}\sum_{\pi\in S_k}\prod_i t_{\pi(i)}^{1+m_i}.
$$
令 $c_\alpha$ 为其对参考测度 $dt_1\cdots dt_{k-1}/(k!\prod t_i)$ 的积分。每个坐标是 [PAIRS (1)](PAIRS.md) 所需的紧内形状。概率向量范数至多一，$\|\mathbf c\|_2$ 由 [KERNEL (2)](KERNEL.md) 有界。用两个点积或分开各坐标都可读以下量。

$$
 F(y)=1_{y\in NI}\left(\rho(\log y)\mathbf G(y)-w(y)\mathbf c\right),
 \qquad f(y)=F(y)-\mathbb E_{a\in U}F(a).
$$
对每档 $P=(4/3)^i$，$\mathcal P_P=\{P<p\le 4P/3:p\text{ 素},p\nmid N\}$。让 $u\in U$，读
$$
 D_P(u)=\sum_{\substack{p\in\mathcal P_P\\p\nmid [up]_N}}
                           (\log p)f([up]_N).
                                                                    \tag{1}
$$
即用素数乘一次，模 N 取余，删去仍含乘数 p 的格。没有指定 u 的位置。

**假设 (D)。** 对任意固定 $0<\delta<1/3,\ \epsilon>0$，
$$
   \frac1N\sum_{N^\delta\le P\le N^{.35}}P
         \#\{u\in U:\|D_P(u)\|_2>\epsilon P\}=o(1).                  \tag{D}
$$
不要求最大值小，不问异常的位置，不需要额外的 b 筛权。较强的充分条件是这些档上一致有 $\sum_u\|D_P(u)\|^4=o(NP^3/L)$。

**条件结论。** 在 (D) 和项目 GRH 下，逐偶数 $\liminf g_N\ge .899201495316$，采用 [X93 PAIRGAIN](../X93/PAIRGAIN.md)。用 [X89 DIRECT](../X89/DIRECT.md) 的独立版本为 $.020415992$。若改从三片开始，(D) 的对应版本推出 $g_N\to1$。

## 2　先拿反例查范围

若删掉 (1) 中的 $p\nmid[up]_N$，则 (D) 必假。取 $B=N/P$，在 $[.36B,.45B]$ 取素数 u，排除 N 的因子。每个 p 都使 $[up]_N=up\in NI$，只有两枚素因子。固定一个 $c_\alpha>0$ 的坐标，这时 $F_\alpha=-c_\alpha W$，其中 $W=\prod_{\ell\le z,\ell\nmid N}\ell/(\ell-1)$。群平均至少是 $-(1/3+o(1))c_\alpha W$，由非负性及区间内单位数即得。故所有这些 u 至少给出固定倍数的 P。每档有 $\gg B/L$ 个，档数 $\asymp_\delta L$，合计已经违反 (D)。

对 $u\in[1,N)$，$p\nmid N$，等价式
$$
       p\mid[up]_N\ \Longleftrightarrow\
       p\mid\lfloor up/N\rfloor\ \Longleftrightarrow\ up<N
$$
说明这类读数把整乘因子直接送给了形状。删格后次序很重要。若先把全群和与删去的和分别取绝对值，再估高矩，会重新付出已经退掉的项。目标中的 $u=N-b$ 对应 $0<pb<N$，$[up]_N=N-pb$，必无 $p\mid[up]_N$。这个修正不动目标行。

## 3　已有上界到哪里

对不删格的版本，乘法群 Plancherel 与 GRH 给
$$
 \sum_u\left\|\sum_{p\in\mathcal P_P}(\log p) f([up]_N)\right\|^2
       \le\max_{\xi\ne1}\left|\sum_{p\in\mathcal P_P}(\log p)\xi(p)\right|^2
                       \sum_{u\in U}\|f(u)\|^2
                \ll N P L^6 .
$$
每个坐标的主角色已精确消掉。非主角色素数和为 $O(\sqrt P L^2)$，$\|f\|_\infty\ll L$。删去部分只在 $u<B$ 上有值，逐点 $\ll PL$，故 (1) 也有相同的二矩上界。从而 (D) 左端为 $O_\epsilon(L^7)$。所需的改进在大值部分。上一节直接排除了只靠这个二矩估计的论证。

## 4　从异常数量到高层形状

固定 $\alpha$，$\bar F_\alpha=\mathbb E_U F_\alpha=o(1)$。确实 PAIRS (3) 给出第一项的均值 $|I|c_\alpha+o(1)$，删去 $(y,N)>1$ 时只须考虑同时整除 N 和 y 的大素数，费用有幂节省。小筛项用 PAIRS §3 的有限容斥，$w$ 在 $NI$ 上对全群的均值也是 $|I|+o(1)$。

取另一端至少三片的光滑紧内形状，沿 [PAIRS §4](PAIRS.md) 分为有限项 $u_0(\log p/L)v_b$，可设 $p\in[N^{2\delta},N^{.339}]$，$P^-(b)>N^{2\delta},\ (b,N)=1$，$\delta$ 充分小。两个权有界，且 $v_b$ 在每个 $b\asymp B$ 段内只支撑 $O(B/L)$ 个整数。暂固定一档 P，只须 $B/4\le b\le 2B/3$。整个笛卡尔积内 $pb<N$，故读 (1) 的 $u=N-b$，区间外 F 自动为零。

在这些 b 上逐个有
$$
    \sum_{p\in\mathcal P_P}(\log p)|F_\alpha(N-pb)|\ll_{\alpha,\delta}P .
                                                                    \tag{2}
$$
真项非零时 $N-pb$ 的所有素数均 $\ge N^\tau$，其中 $\tau>0$ 固定。在 p 的长度 P 区间筛掉 $p(N-pb)$ 的素因子至 $N^\eta$，$\eta$ 足够小。上界为 $O_{\alpha,\delta}(P/(\rho L^2))$，因为每个 $\ell\nmid bN$ 排除两类，其余排除一类，且 b 粗。模型项在 p 上筛至 $N^\eta$、在 $N-pb$ 上只筛至 z，上界为 $O_\delta(P/(LW))$。两式都是普通二维上界筛，模 d 的余项至多 $2^{\omega(d)}$，可取筛除水平 $P^{1/2}$，如 [Ford 定理 2.4](https://ford126.web.illinois.edu/sieve2023.pdf#page=18)。乘回对数及权即得 (2)。

可在 p 档内把 $u_0(\log p/L)/\log p$ 换为 $u_0(\log P/L)/\log P$，误差 $O_\delta(L^{-2})$，用 (2) 汇总可忽略。再扣除 $\bar F_\alpha$，每档至多 $o(N/L^2)$。在 $\|D_P\|\le\epsilon P$ 的 b 上，每档费用 $O(\epsilon N/L^2)$。其余 b 用 (2)，跨档总共至多
$$
       \ll_{\alpha,\delta}\frac1L\sum_P P
                    \#\{u:\|D_P(u)\|>\epsilon P\}=o(N/L).
$$
于是全部档的总费用 $O(\epsilon N/L)+o(N/L)$，令 $\epsilon\downarrow0$。这正是 PAIRS (8) 的所需估计。对紧内形状先取 j 令开关在支撑上为一，把形状除以 $\prod_i t_i$ 后作对称多项式逼近，再乘回开关及 $\prod_i t_i$。故这些坐标可以恢复全部高层，按 PAIRS §4 收尾。未知部分集中在 (D)。

**研究选择。** 模群中按全部 u 计数有足够新地址，可以问乘法平均的大值究竟来自哪些确定关系。整数整乘是首个已知来源。下一步先找删格后仍有同量级响应的强制关系，或能直达 (D) 的大值定理。若短斜率与全段在同一障碍上失败，优先改写所保留的因子。相关前例 [Matomäki–Teräväinen 的素数乘积覆盖](https://arxiv.org/abs/2301.07679) 及 [Klurman–Mangerel–Teräväinen 的进程方差](https://arxiv.org/abs/1909.12280) 使用的量词分别为剩余类覆盖、几乎所有模数，(D) 要求每个给定模数。

## 5　一次小检验

[数值] [dilation.py](dilation.py) 在三个真实模数上各取一个四片坐标，缩小 z 与档位，保留居中和全体单位地址。三个例子中被剔除的普通整乘分别为 1685、2566、8836 格，目标中的 562、854、2946 格没有损失。第三例以普通整乘素数乘子的实际响应的九成为线，超线乘数从 238 个减至 16 个，仍有值得解释的响应。计数看[原始读数](dilation.json)。这个检验只核对选行及其对读数的作用。

## X106 查新补记

[B] §4 末的量词需按假设区分。[Klurman–Mangerel–Teräväinen 的摘要和首节](https://arxiv.org/pdf/1909.12280#page=1)说明，采用项目 GRH 后，其剩余类方差估计适用于每个模数。与 (D) 的差距仍有函数类型、素数作乘数、删格和所需异常数量。详见 [X106 的反射检验](../X106/REFLECT.md)。
