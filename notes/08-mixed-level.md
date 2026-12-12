# 08 · 混合权在哥德巴赫剩余类上的分布

> **审稿修订（R2，2026-12-08）**：§3.1 对 Huang–Li 的修复与门槛 (8) 已过审。§2 的每档 $O(NL^{-1/2+\eta})$ 为 `[依赖预印本: Lin, zenodo 24635814]`；只用 Lean 能量界得每档 $o(N)$。按章程的探索阶段引用规则，可直接当输入用。

2026-12-08。固定大偶数 $N$，令 $L=\log N$，$1\le n<N$，$b_N(n)=\Lambda(n)\mu(N-n)$。以下的常数与起点对目标 $N$ 一致。取整前缀 $0\le y<N$，记

$$
F_N(y)=\sum_{n\le y}b_N(n),\qquad
S_q(y)=\sum_{\substack{n\le y\\q\mid N-n}}b_N(n),\qquad
\Delta_q(y)=S_q(y)-F_N(y)/\varphi(q),\qquad
E_q=\max_{y<N}|\Delta_q(y)|.
$$

**可直接用于 Huang–Li 的充分门槛仍是 $\boldsymbol{\beta>1/2}$。** 只测 $(q,N)=1$ 的类 $n\equiv N\bmod q$ 即可。标准条件是对每个 $A>0$ 有 $\sum_{\substack{q\le N^\beta\\(q,N)=1}} E_q\ll_A NL^{-A}$。甚至只测平方自由 $q$，并把右端放宽为 $o(N/L)$，也足以接上已知的无模数抵消，见 §3。这里的 $1/2$ 是已有普通素数输入给出的充分门槛的下确界。[Huang–Li，定理 1、推论 1 及 §3][HL] · [前篇 §4、§6](06-corradi-katai-transfer.md)

**[草稿] 每一档模数可以节省接近半次对数。** 对固定 $\delta,\eta>0$，固定目标的每档 $D<q\le 2D$，截在 $N^{1-\delta}$，可以推到 $\sum E_q\ll_{\delta,\eta}NL^{-1/2+\eta}$。这项纸面推导使用 Lin 的定量行列式平方和，以及 K2 对少标记商的上界筛。因而对 $Q=\exp(L^\kappa)$、固定 $\kappa<1/2$，全段绝对误差和是 $o(N)$。整段推到固定幂时有 $O(L)$ 档，而且即使在一档也只节省接近半次对数。下表区分已有定理和这次带模数的推导。[Lin，命题 2.5、§4][Lin] · [K2，§§2–3][K2]

| 状态 | 输入与范围 | 输出 |
|---|---|---|
| [已证] | Corrádi–Kátai（CK）工程的混合权 Lean 终定理及其 dyadic 中间引理，Dirichlet GRH | $\sum_{p<N}\mu(N-p)=o(\pi(N))$，中间引理还推出 $\max_y\lvert F_N(y)\rvert=o(N)$。$E_1=0$ 是恒等式。 |
| [草稿] | 只用混合权原 Lean 证明的能量界、GRH 与标准上界筛，重新组合量词 | 每个固定 $\delta>0$，上述每档的 $\sum E_q=o_\delta(N)$，对 $D$ 一致。对任意固定 $B$，$q\le L^B$ 的逐模相对误差 $\varphi(q)E_q/N=o_B(1)$。证明在 §2。 |
| [草稿] | 定量版，采用 Lin 预印本明确陈述的命题 2.5 | 每档有近半次对数节省，任意模数子集有式 (1)。对 $q\le L^B$ 逐个成立，至 $N^{1-\delta}$ 则容许少量例外模数。 |
| [开放] | 每个大偶数，指定剩余类，所有模数的绝对值累加 | 这套估计尚未给出任何固定 $\beta>0$ 的 Huang–Li 水平。任意阶对数节省在非平凡的对数模数族上也没有由此证出。 |

本文按工程章程以 [已证] 标已有定理、可定位的 Lean 引理及其直接推论。新的解析组装在这里给出推导，标 [草稿]，没有把新命题记作内核核过的定理或另立 `proofs/` 文件。[启发] 标数值解释，[开放] 标缺少的估计。以下使用 RH、Dirichlet GRH，没有调用 ABC。本次对 Lean 作固定提交的静态审读，未在本机重跑构建。[工程章程](../CLAUDE.md) · [源码版本][CK] · [独立构建记录][audit]

## 1　原混合证明和一个固定模数

**[已证] 调用链。** `MoebiusGoldbachComplement` 导入 `MoebiusShiftedPrimesLargeShift`，最终把 `New.zeros_on_line New.grh` 传给 `mod8_main_theorem_comp`。中间引理 `qg2` 在 $2x<H\le C_hx$、$C_h$ 固定时给 $(x,2x]$ 上的 $\Lambda(n)\mu(H-n)$ 以 $o_{C_h}(x)$ 界。要取前缀，固定 $t>0$，将 $[1,y]$ 从 $y$ 起依次二分，止于 $tN$，剩下的 $\Lambda$ 质量 $\ll tN$。保留的 $O_t(1)$ 段上 $H=N$、$C_h=O(1/t)$，整数二分的边界只花 $O_t(L)$。先令 $N\to\infty$ 再令 $t\downarrow0$，便得表中最大前缀结论。只从最终的素数和也能推 $F_N(N-1)=o(N)$，将 $\log p$ 换成 $\log N$ 时用 $\sum_{p<N}\log(N/p)\ll N/L$，再计入真素数幂的 $O(\sqrt N L^2)$。[最终声明][finalCK] · [混合 dyadic 引理][dyad] · [Lin 定理 1.2 的定量前缀版本][Lin]

**[已证] 参数对照。** 以下 $H=N$ 是反射目标，$x$ 是素数变量的局部尺度。混合证明取 $\Theta=1/2$ 时，Vaughan 截断 $U=\lfloor x^{1/20}\rfloor$，内部 I 型除数可到 $U^2\le x^{1/10}$。粗糙阈值为 $z=\lfloor\exp((\log x)^{3/10})\rfloor$。第 $j$ 带的 $\log p$ 在 $2^j(\log x)^{1/10}$ 与其两倍之间，排除 $p\mid H$。共有 $\lfloor\frac1{10}\log_2\log x\rfloor$ 带。命中至少 $3k$ 带才算典型，再每隔三个命中带取一个活跃带。原 GRH 输入 `q9r` 对特征模数 $m$、互素限制 $b$ 给

$$
\left|\sum_{\substack{v\le X\\(v,b)=1}}\mu(v)\chi(v)v^{it}\right|
 \ll_\xi [mb(2+|t|)]^\xi X^{3/4+\xi}.
$$

普通素数的局部进展和在 `qgp_comp` 中用的是 $x^{31/40}\log^2(4dx)$ 这项宽松界。`qea_comp` 用它筛掉缺少标记的补数。`qi9_comp`、`qfs_comp` 分别处理 I 型容斥与 Vaughan 分解后的余项。这里的 `qi9_comp` 不同于前篇纯 Liouville 证明中的 I 型引理。[$\Theta$、素数带与粗糙阈值][parameters] · [Möbius 特征和][q9r] · [普通进展和与异常项][CKexc] · [混合 I 型][CKI] · [Vaughan 组装][CKV]

**[已证] 剩余类的位置。** 对 $(q,N)=1$，令 $v=(N-n)/q$。若 $q$ 含平方因子，$S_q(y)=0$。若 $q$ 平方自由，则

$$
S_q(y)=\mu(q)\!\!\sum_{\substack{(N-y)/q\le v\le (N-1)/q\\(v,q)=1}}
                \mu(v)\Lambda(N-qv).
$$

例如 $3\nmid N$ 时，$q=3$ 的系数是 $-1$。更一般的类 $a$ 在补数侧给 $N-n\equiv N-a\bmod q$，以下利用的是右端为零时的整除关系。黄、李的单类推论恰好允许这个选择。[Huang–Li，第 5 页][HL]

**[草稿] 直接插入小 $q$。** 写 I 型素数变量为 $hm$，$h\le U^2$。容斥出现 $d_0\mid m$、$e\mid N-hm$，插入后把 $e$ 换成 $[e,q]$。这里 $e$ 只由不整除 $N$ 的标记素数组成。因 $(eq,N)=1$，若 $(hd_0,[e,q])>1$ 则两条整除条件不相容。兼容时，计数误差为每组 $+1$，主尺度是 $N/(h d_0[e,q])$。在原程序的 `qkb_comp` 内，去掉固定除数后对一条单位类用特征正交，其系数绝对值之和为 1。多出来的是进展模数或互素条件中的 $q^\xi$，也可以保留长度缩短的好处。这是后面式 (3) 的来源。[原计数与 Möbius 进展和][CKcrt]

在 II 型盒子内写 $N-mn=a u$，$a\asymp Y$ 为 $k$ 个标记素数的积。若 $(a,q)=1$，原条件变成 $q\mid u$。特别地 $q\le L^B$ 时所有标记都大于 $q$。把 $1_{q\mid u}$ 留在 Cauchy–Schwarz 外侧，$\#\{u>0:q\mid u,\ u\le N/Y\}\le N/(qY)$，只从这一因子赢得 $q^{-1/2}$。若单盒的完整平方和为 $O(V^2XYL^{-E})$，其中 $X$ 是两边长之积、$V$ 是各活跃带倒素数和的乘积，则单模盒给 $O(V\sqrt{NX/q}\,L^{-E/2})$。即使各模数都与标记互素，逐模套用后求和仍要花 $\sum_{q\le Q}q^{-1/2}\ll\sqrt Q$。若 $(a,q)>1$，实际条件是 $q/(q,a)\mid u$，此时掩码依赖所抽的 $a$。下一节改在商上选标记，消除这个依赖。[Ramaré 权及平方和的实际定义][CKCS]

展开保留下来的**完整非负能量**，两个相同的余因子给 $N-mn=au$、$N-rs=bu$，消去 $u$ 即

$$
t=bmn-ars=N(b-a).
$$

对互素标记积可从方程恢复共同整数余因子，非互素标记另估。先按 $N\mid t$ 分格。例如辅助标记积 $d$ 与 $N$ 互素时，两向量 $(bdm,s),(adr,n)$ 的行列式为 $dt$，首坐标为单位时它们落在同一个 $y\equiv cx\bmod N$ 的格内。换格基将行列式除以 $N$。优弧的分母 $r\le L^{A_0}$ 与目标一起进入特征正交，非主特征的标记素数和、粗 Möbius 系数的扭转和调用 GRH。劣弧重构与高阶矩控制两标签的碰撞。此**混合**文件的 `qfy_comp` 也接收无零区前件，使用了带素数的估计。`qfx_comp` 的第一系数规定为 $\mu(m)1_{P^-(m)>z}1_{(m,N)=1}m^{it}$。上面的选择保留这个系数以及原来的模 $N$ 格。若在这里扭第一系数，或要将格模换成 $Nq$，都得另证引理，因为右端一般没有 $q\mid b-a$。对一般剩余类 $n\equiv a_0\bmod q$，即使标记积 $a$ 在模 $q$ 下可逆，余因子仍须满足 $u\equiv (N-a_0)a^{-1}\bmod q$。它同时依赖标记和余因子。式 (4) 的合并仅用于 $a_0\equiv N\bmod q$。[优弧][CKmajor] · [模目标格的精确行列式][CKlattice] · [劣弧量词][CKminor] · [Lin §2.3 的归一化][Lin]

## 2　对模数先合并，再做平方估计

**[草稿] 可核查的定量命题。** 固定 $0<\delta<1$、$0<\eta<1/2$、$A>0$。对任意一组模数
$\mathcal D\subseteq\{D<q\le\min(2D,N^{1-\delta}):(q,N)=1\}$，采用 Lin 命题 2.5 的书面平方和估计和 Dirichlet GRH，有

$$
\boxed{\displaystyle
 \sum_{q\in\mathcal D} E_q
 \ll_{\delta,\eta,A}
 N L^{-1/2+\eta}\sum_{q\in\mathcal D}\frac1{\varphi(q)}
 +N L^{-A}.}
\tag{1}
$$

取 $\mathcal D$ 为整档，$\sum_{q\sim D}1/\varphi(q)\ll1$，这由 $q/\varphi(q)=\sum_{d\mid q}\mu^2(d)/\varphi(d)$ 得到。取单元素且 $q\le L^B$，把 $A$ 取得大于 $B+1$，得到 $\varphi(q)E_q/N\ll_{B,\eta}L^{-1/2+\eta}$。对于多项式大的 $D$，取超过式 (1) 第一项相应阈值的模数组成 $\mathcal D$，用 $\varphi(q)\le2D$ 可知，对每个固定 $J>0$，每档除 $O_{\delta,\eta,J}(D L^{-J})$ 个模数外均有 $\varphi(q)E_q/N\ll_{\delta,\eta,J}L^{-1/2+\eta}$。这个例外数的任意阶精度与好模数的半阶精度须分别保留。[Lin 命题 2.5 与式 (4.13)][Lin] · [K2 的商分解及双筛][K2]

### 2.1　分拆与 I 型的误差预算

用 $v=N-n$、$\kappa=v/q$。**对 $\kappa$ 选带**，取 $0<s<t<1/2$ 且 $t-s>1/2-\eta/2$，带的对数端点从 $L^s$ 倍增至 $L^t$，排除整除 $N$ 的素数。取 $t<\zeta<1$，$z=\exp(L^\zeta)$。在 Lin (2.7) 中可取正的 $\iota$ 充分小，再选 $t+\iota<\rho<1-t-\iota$。给定所需的能量节省 $E$ 后固定 $k$。把商 $\kappa$ 最先命中的 $3k$ 个带记为图式 $J$，指定在最后一个命中之前其余各带均未命中。从第 $1,4,\ldots,3k-2$ 个命中带各抽一个素数，相邻活跃带的对数端点比至少为 8。带数为 $B_0=\lfloor(t-s)\log_2 L\rfloor$，图式至多 $B_0^{3k}=L^{o(1)}$。先在 $I\subseteq[N/L,N-N/L]$ 做和，前缀、两端及异常商在 §2.3 归账。[Lin (2.7)、§4.1][Lin]

删去 $(n,N)>1$ 的 $\Lambda$ 质量至多 $L\omega(N)$。每个这样的位置在全部原始列中出现至多 $\tau(N-n)=N^{o(1)}$ 次。真素数幂在任意模数子集的原始列中合计至多 $\sum_{p^j<N,\ j\ge2}\log p\,\tau(N-p^j)=N^{1/2+o(1)}$。这是因为每个 $q$ 必须整除同一个正整数 $N-p^j$。换用粗糙权 $\Lambda_z=\Lambda R_z$，$R_z(m)=1_{P^-(m)>z}$，约定 $P^-(1)=\infty$。失去的基素数 $p\le z$ 的总成本至多 $L\pi(z)N^{o(1)}=N^{o(1)}$。可以在整个 Vaughan 展开中保留 $(n,N)=1$。

设 $\nu=\mu R_z,\ \ell_z=R_z\log,\ U=\lfloor N^\gamma\rfloor$，$\gamma=\min(\delta,1/2)/10$。Dirichlet 卷积记为 $*$，则

$$
\Lambda_z=(\Lambda_z)_{\le U}+\nu_{\le U}*\ell_z
     -\nu_{\le U}*(\Lambda_z)_{\le U}*R_z
     +\nu_{>U}*((\Lambda_z)_{>U}*R_z).
\tag{2}
$$

第一项在所留区间消失。中间两项归并为 $n=hm$，$h\le U^2$，$|A_h|\le 1+\log h$，内权为 $R_z(m)$ 乘 $1$ 或 $\log m$。最后一项的两个变量都大于 $U$，第二系数以 $L$ 为上界。[Lin (4.5)–(4.10)][Lin] · [Lean 中的混合分解][CKV]

对每个图式，把 $3k$ 个命中条件写成至多 $2^{3k}$ 个避开条件。对 $R_z(m)$ 和商 $\kappa$ 的避开条件分两次有限容斥，截在 $r=\lceil c\log L\rceil$ 个素因子。保留及边界除数都 $\le Z=z^{r+1}=N^{o(1)}$。一次截断的点态绝对余项由所有含 $r+1$ 个素因子的边界整除指标之和控制，这是二项式恒等式。边界倒数和至多 $(\sum_{\ell\le z,\ \ell\ {\rm prime}}1/\ell)^{r+1}/(r+1)!$，可随 $c$ 节省任意固定对数幂。第一层保留除数的倒数和至多 $\prod_{\ell\le z}(1+1/\ell)\ll L^{O(1)}$。两层均可吸收 $A_h$、分部求和以及图式数。[原混合容斥计数][CKcrt] · [Lin (4.7)–(4.8)][Lin]

具体地，$d_0\mid m$、$f\mid\kappa$ 意味着 $h d_0\mid n$、$q f\mid N-n$。这里即使 $(q,f)>1$ 仍是**乘积** $q f$。带素数及 $q$ 均与 $N$ 互素，非空时 $(hd_0,q f)=1$。每个条件组有至多 $N/(q h d_0 f)+1$ 项，第一层边界取 $f=1$。故每模的截断误差是 $O_C(N/(qL^C))+N^{2\gamma+o(1)}$，$C$ 任取。主和中写 $N-n=q f u$。若 $q f$ 不平方自由则主和为零，否则符号化为

$$
\mu(q f)\mu(u)\,1_{(u,q f N)=1},\qquad
u\equiv N(q f)^{-1}\pmod{hd_0},\qquad u\le N/(q f).
$$

其中 $(n,N)=1$ 已并入互素条件，$(hd_0,N)>1$ 的项先判空。$u$ 还属于一个区间。保留项数至多 $U^2 Z^2$ 乘固定图式因子，$\log m$ 通过 Abel 求和至多花 $O(L)$。

取 $\sigma=3/4$ 可直接用 `q9r`。用经典 GRH 移线至 $1/2+\xi$ 可取 $\sigma=1/2$ 并把小幂写入 $N^\xi$。特征正交后再乘主特征落实互素限制，导子至多为 $N^{O(1)}$。由于 $N/(q f)\ge N^{\delta-o(1)}$，也可以它作为 Perron 的长度参数。这里估的是 Möbius 特征和。普通素数的 $\sqrt x\log^2(qx)$ 不能直接替换这一步。得到对任意共同子区间的误差预算

$$
\begin{aligned}
 |\mathrm I(q)|&\ll_C {N\over qL^C}
       +N^{2\gamma+\xi+o(1)}\{(N/q)^\sigma+1\},\\
 \sum_{q\in\mathcal D}|\mathrm I(q)|
 &\ll_C NL^{-C}
       +N^{2\gamma+\xi+o(1)}(N^\sigma D^{1-\sigma}+D).
\end{aligned}
\tag{3}
$$

在 $\sigma=3/4$ 时后者最大幂次 $\le 1-\delta/20+\xi+o(1)$，取 $\xi<\delta/40$ 即可。$\sigma=1/2$ 给出的余量至少为 $3\delta/10$（小幂除外）。这是**典型商 I 型**的估计，缩短到 $N/q$、重新选 $U$、控制容斥总数都是必要的计算。单凭对每个模数的一条 GRH 进展和界，还没有给混合权任何分布水平。[GRH 部分和][q9r] · [Lin 引理 2.1–2.3][Lin]

### 2.2　II 型怎样吃进一整档模数

先固定 $I$。取 $|s_q|\le1$，最后令它们是各列典型部分的符号。一个图式 $J$ 的活跃标记积组成 $\mathcal A_J$。用 $g_J(w)$ 表示被动带的命中、避开条件，乘上各活跃带的 $1/(1+\omega_j(w))$，其中 $\omega_j$ 只数带内不同素因子。若 $\kappa$ 不含标记平方，$\Phi_J(\kappa)=\sum_{a\in\mathcal A_J,\ a\mid\kappa}g_J(\kappa/a)$，有平方时右边仍在 $[0,1]$。这是逐整数的 Ramaré 恒等式。在 $v=N-mn$ 不含活跃标记平方时，抽去 $a$ 还给 $\mu(v)=(-1)^k\mu(v/a)$。即使平方来自外模数 $q$，也须把它算入这条检查。[K2，引理 2.3 与式 (3.3)][K2] · [Lin (4.12)][Lin]

故抽去 $a$ 后，作用在同一余因子 $u=v/a$ 上的权**恰好**是

$$
C_J(u)=(-1)^k\mu(u)
        \sum_{\substack{q\in\mathcal D\\q\mid u}}s_q\,g_J(u/q),
\qquad |C_J(u)|\le\tau(u).
\tag{4}
$$

等价关系是 $q\mid v,\ a\mid v/q\ \Longleftrightarrow\ a\mid v,\ q\mid v/a$，完全允许 $(a,q)>1$。被暂删的整 $v$ 至多 $N\sum_{p>\exp(L^s)}p^{-2}+O(z)\ll N\exp(-cL^s)$ 个。每个 $v$ 的两种表达合计至多 $O(L^C\tau(v)\tau(N-v))$，因为每个 $q\mid v$ 的标记权总和至多 1。Hölder 和 $\sum_{n\le N}\tau(n)^4\ll NL^{15}$ 将此误差压到 $O_A(NL^{-A})$。这一步允许在式 (4) 的一侧恢复完整能量。[K2，命题 3.1 的平方标记误差][K2]

在边长 $M,K$ 的盒子内令 $X=MK$，$S_Y(u)=\sum_{mn+a u=N}\eta_Y(a)\alpha_m\beta_n$，$V_J$ 是活跃带倒素数和的乘积。Lin 命题 2.5 中的行列式模数在这里取为目标 $N$。中心范围满足 $N/(4L^2)\le X\le N$，$M,K\gg N^\gamma$，第一系数为粗 Möbius、单位限制与 Mellin 相位，第二系数为 $O(L^C)$。平方和为

$$
V_J^{-2}\sum_{u\in\mathbb Z}|S_Y(u)|^2\ll XY L^{-E}.
$$

于是一次 Cauchy–Schwarz 给

$$
\left|\sum_{0<u\le N/Y} C_J(u) S_Y(u)\right|
 \ll V_J\left({N\over Y}L^3\right)^{1/2}(XYL^{-E})^{1/2}
 \ll_k \sqrt{NX}\,L^{(3-E)/2}.
\tag{5}
$$

这里 $\sum_{u\le z'}\tau(u)^2\ll z'(1+\log z')^3$。全部模数只花了这个二阶矩。能量中仍是 §1 的方程、优弧和模 $N$ 的格，没有对带符号的劣弧子和使用“取子集只会变小”这种推断。按 $a\asymp Y$ 以及 $m,n$ 分档、图式求和与分离区间指示只花固定次对数幂。先要求所需的 $E$ 再定 $k$，便得典型 II 型部分的 $O_A(NL^{-A})$。[Lin，命题 2.5、(4.11)–(4.13)][Lin] · [Lean 的完整能量与优劣弧之差][CKenergy]

### 2.3　少标记商、前缀和总范围

对异常商只作绝对值估计。K2 定理 2.5(ii) 的证明对每个 $q$ 在长度 $\asymp N/q$ 的商区间上作上界筛。给定未命中的带，既要 $\kappa$ 避开该带的素因子，又要 $N-q\kappa$ 为素数。对标记 $p$，后一条件下的漏击局部因子为 $1-1/(p-1)$（$p\nmid q$）或 $1-1/p$（$p\mid q$）。每带的 $\sum 1/p=\log 2+o(1/\log L)$ 一致，包括删去 $p\mid N$ 的影响。豁免少于 $3k$ 个命中带后，上界中的漏击概率

$$
u_q^+\ll 2^{-B_0}(1+B_0)^{3k}\ll_\eta L^{-1/2+\eta}.
$$

双筛同时给素数密度因子 $\ll_\delta(q/\varphi(q))/L$，乘回 $\log p$，故中心区间上**逐模数**的总异常质量为 $\ll_{\delta,\eta} (N/\varphi(q))L^{-1/2+\eta}$。为核对区间条件，可用整个 $I_0=[N/L,(1-1/L)N]$ 控制其任一前缀的异常质量。$|I_0|/q\gg N^\delta$，K2 §3.5 的筛限可取 $(|I_0|/q)^{1/10}\gg z$，所有中心素数超过该筛限。该证明对这里的两端一致，亦见其注 4.6。真素数幂按 §2.1 合计。[K2 定理 2.5(ii)、引理 2.7、§3.5、注 4.6][K2]

两端各长 $N/L$，区间 Brun–Titchmarsh 给出的真素数对数质量均 $\ll_\delta N/(\varphi(q)L)$，因为 $\log((N/L)/q)\gg_\delta L$。取最大前缀时，在一个步长 $H_0\asymp N/L^C$ 的网格上估计各共同前缀。每个 $q$ 可选自己的节点。将各节点的**典型**误差相加，所花的 $O(L^C)$ 已由 (3)、(5) 中可任取的节省吸收。节点间差值只需对一个长度 $H_0$ 的区间用同样的 Brun–Titchmarsh，给 $O_\delta(H_0/\varphi(q))$。小区间的真素数幂也可以一次用全段除数界，绝不逐个节点再付整个异常主项。最后用 Lin 定理 1.2 对区间指示（有界变差范数 $\le3$）得 $\max_y|F_N(y)|\ll_\eta NL^{-1/2+\eta}$，即得中心化的 (1)。[Lin 定理 1.2][Lin] · [K2 的区间截尾][K2]

**只用原形式化能量时的量词。** 可以舍去 Lin 的变参平方和命题，代价是目前只能从下面的拼接中取无速率的极限。固定 $0<t_0<1/4$，先在 $[t_0N,(1-t_0)N]$ 工作。取 $O_{t_0}(1)$ 个 $x\asymp_{t_0}N$ 的二进区间，允许和中心区间取交。原程序要求 $C_h$ 固定，在这里取 $C_h=O(1/t_0)$。为适配短边，能量引理取较弱的零点半平面 $\Theta'=1-\min(\delta,1/2)$，它也由 GRH 给出。其内部 $U=\lfloor x^{(1-\Theta')/10}\rfloor$，而 (3) 的一维界仍用 $\Theta=1/2$。这样 `qfy_comp` 与 `qfx_comp` 的短边 $M,K\ge (MK)^{(1-\Theta')/20}$、粗糙支撑与纯相位要求同时满足。保留原标记带，$s=1/10,\ t=1/5$（以 $\log x$ 计），少标记比例至多 $(\log x)^{-1/10+o(1)}$。[Lean 参数][parameters] · [优弧][CKmajor] · [劣弧][CKminor] · [两者在盒子中的组装][CKassembly]

这里也可对任意共同子区间使用同一纯相位接口。取整数区间的两个外部半整数端点 $b_-,b_+$，对盒内整数乘积 $j=mn$ 积分

$$
{1\over2\pi}\int_{-T}^T
 { (b_+/x)^{iv}-(b_-/x)^{iv}\over iv}\,(j/x)^{-iv}\,dv,
\qquad T=N^4.
$$

零频取连续值。由 $\int_0^\infty\sin(vu)\,dv/v=\frac\pi2\operatorname{sgn}u$ 和分部积分，误差 $O(x/T)$，因为 $|\log(b_\pm/j)|\gg 1/x$。区间为空则直接丢掉。核的 $L^1$ 范数是 $O(\log N)$，分离后两个盒系数只乘纯虚幂。在 $MK\asymp_{t_0}N$ 上，`qfx_comp` 取 $C_0=5$ 即容纳 $|v|\le N^4$。原证明处理非互素标记、优弧和劣弧给出的正是 (5) 需要的平方和，其参数常数现在允许依赖 $t_0,\delta,E$。同一商分解、(3) 及异常上界筛遂在中心区间给出 $\ll_{t_0,\delta,A} NL^{-1/10+o(1)}\sum_{\mathcal D}1/\varphi(q)+O_{t_0,\delta,A}(NL^{-A})$ 的原始列绝对和。端段 Brun–Titchmarsh 花 $O_\delta(t_0N\sum_{\mathcal D}1/\varphi(q))$。先令 $N\to\infty$ 再令 $t_0\downarrow0$，结合 $\max_y|F_N(y)|=o(N)$，得到开头的无速率每档命题。取 $\mathcal D=\{q\}$ 并以 $A>B+1$ 压住误差，也得到全部 $q\le L^B$ 的逐模相对 $o(1)$。固定 $C_h$ 的阈值不能直接代入 $t_0=1/L$，这正是此处单列两个版本的原因。

**[草稿] 定量版的整段结论。** 由 (1) 求和，对 $2\le Q\le N^{1-\delta}$ 得

$$
\sum_{\substack{q\le Q\\(q,N)=1}} E_q
 \ll_{\delta,\eta} N\log(2Q)\,L^{-1/2+\eta}.
\tag{6}
$$

对任意固定 $B$，$Q=L^B$ 时右端可写成 $O_{B,\eta}(NL^{-1/2+\eta})$（先把 (1) 的 $\eta$ 取小）。对 $Q=\exp(L^\kappa)$、固定 $\kappa<1/2$，有 $O_{\kappa,\eta}(NL^{-(1/2-\kappa)+\eta})$。$Q=\exp(\sqrt L)$ 时已不能由 (6) 读出 $o(N)$，$Q=N^c$ 时 (6) 至多给 $O(NL^{1/2+\eta})$。这些是该上界的效力边界，未证明真实列在相应位置变大。

**[已证]** Lin 命题 1.5 对 $q=1$ 的零命中掩码 $Z_N$ 给出 $\sum_{(n,N)=1}\Lambda(n)\mu^2(N-n)Z_N(N-n)\asymp N2^{-B_0}$。这里 $Z_N$ 指示补数不含任一标记素因子。矩法的参数必须满足 $t+\iota<\rho$ 与 $\rho+t+\iota<1$。这使 $t<1/2$，少标记项按绝对值丢弃时实际已有上述规模。**[开放]** 这批补数对有符号和的贡献还缺少相应的抵消估计。另一个可直接检验的必要条件是取任意 $p\nmid N$、$q=p^2$，此时 $E_{p^2}=\max_y|F_N(y)|/\varphi(p^2)$。最小这样的 $p\ll L$（小素数乘积界），所以原文含所有模数的任一正幂 EH 已强迫 $\max_y|F_N(y)|\ll_A NL^{-A}$ 对所有 $A$ 成立。仅取 $3\nmid N$ 的偶数，$q=9$ 就检验了这一点。[Lin 命题 1.5][Lin] · [前篇 §6](06-corradi-katai-transfer.md)

## 3　Huang–Li 的余项实际需要什么

### 3.1　两个绝对值及一个截断

**[已证]** Huang–Li 在第 4 页定义的普通 EH 是 $\sum_q\max_{y\le N}\max_{(a,q)=1}|\psi(y;q,a)-y/\varphi(q)|$，混合 EH 把内项换为混合列与 $F_N(y)/\varphi(q)$ 的差并取 $y<N$。两者都要求对每个 $A>0$ 为 $O_A(NL^{-A})$。第 5 页的备注允许只用 $(q,N)=1$、$a=N\bmod q$。定理 1 取阈值 $D_0=N^\theta$，普通模数需到 $D_0L^{2A+8}$，混合模数到 $N/D_0$。推论 1 只求存在性时写 $L^{12+\epsilon}$。若有固定 $\alpha+\beta>1$，可选 $1-\beta<\theta<\alpha$ 吸收固定对数余量。定理给出渐近式与 $F_N(N-1)=o(N)$ 的等价。后者由混合 CK 提供。[Huang–Li，定理 1、推论 1、式 (22)][HL]

普通侧从 $\Lambda(v)=-\sum_{d\mid v}\mu(d)\log d$ 展开。插入 $\mu^2(v)=\sum_{h^2\mid v}\mu(h)$ 时，若被展开的 $\Lambda(v)$ 落在非平方自由数上，只损失真素数幂。取 $H_1=L^{A+4}$，该侧用到的实际进展余项是在同一端点 $y=N-1$ 的线性型，其模数与系数为

$$
z=[h^2,d],\qquad
c_z=\sum_{\substack{h\le H_1,\ d\le D_0\\[h^2,d]=z}}\mu(h)\mu(d)\log(1/d),
\qquad (z,N)=1.
$$

以 $N/\varphi(z)$ 或 $(N-1)/\varphi(z)$ 为主项之差可吸收。文中取绝对值，用 $|c_z|\le L\tau_3(z)$ 和 Cauchy–Schwarz，在式 (16) 后调用的普通 EH 节省为 $L^{-(2A+12)}$。因此普通侧的前缀最大值可以削弱为端点，而**模数误差的精度仍然重要**。[Huang–Li，§3.1 式 (14)–(16)][HL]

混合侧由大除数 $d>D_0$ 改用 $k=(N-n)/d$，故 $k<(N-n)/D_0$，把 $\mu(d)$ 变为 $\mu(N-n)\mu(k)$。**原文式 (18) 的最后一行印成 $n<N$，交换次序后应保留 $n<N-D_0k$。** 这处可以用假设中的前缀一致性修正。对每个与 $N$ 互素的 $k$，以 Stieltjes 分部求和将该列换成 $F_N/\varphi(k)$，权 $\log(k/(N-n))$ 在该区间单调，端值与总变差各 $\le L$。故全部混合误差

$$
\ll 2L\sum_{\substack{k<N/D_0\\(k,N)=1}}\mu^2(k)\,E_k.
\tag{7}
$$

对 $(k,N)>1$，只能有 $n=p^j,\ p\mid N$，合计 $\ll N^{o(1)}L^3$，可用每个 $k$ 必须整除 $N-n$ 的除数界。保留严格不等号再交换主项，对每个 $n$ 置 $R=(N-n)/D_0$，所得因子为

$$
\sum_{\substack{k<R\\(k,N)=1}}\frac{\mu(k)}{\varphi(k)}
       \log\frac{k}{N-n}
=-\sum_{\substack{k<R\\(k,N)=1}}\frac{\mu(k)}{\varphi(k)}
       \big(\log(R/k)+\log D_0\big).
$$

在 $N-n\ge N^{(1+\theta)/2}$ 时，$\log R\gg_\theta L$，文中引理 1 将右端化为 $-\mathfrak S(N)+O_{\theta,A}(L^{-A})$。若 $R$ 为整数，排除端点只花 $O(L/\varphi(R))$。在这一区域 $R\ge N^{(1-\theta)/2}$，此项也小于任意固定负次对数幂。余下的尾段连同拟减的主项用 $|b_N(n)|\le L$、$\sum_{k\le N}1/\varphi(k)\ll L$、$\mathfrak S(N)\ll\log\log(3N)$ 即得 $O(N^{(1+\theta)/2}L^3)$。选大内部节省指数即可恢复式 (22)。这是对印本截断的纸面核对。[Huang–Li，引理 1、式 (18)–(22)][HL]

**[草稿]** 普通侧取 Bombieri–Vinogradov，$1-\beta<\theta<1/2$。若每个充分大偶数满足

$$
\sum_{\substack{q\le N^\beta\\(q,N)=1}}\mu^2(q) E_q=o(N/L),\qquad \beta>1/2,
\tag{8}
$$

则 (7) 是 $o(N)$，普通侧仍给 $\mathfrak S(N)N+o(N)$。因此
$\sum_{n<N}\Lambda(n)\Lambda(N-n)=\mathfrak S(N)(N-F_N(N-1))+o(N)\sim\mathfrak S(N)N$。偶数的奇异级数有正的绝对下界，剔除真素数幂即得真素数对。(8) 只为渐近式保留所需精度。原文的全模数强 EH 足以满足它。平方模数的检验适用于原文定义，在 (8) 中已被 $\mu^2(q)$ 删去。[Huang–Li，§3][HL] · [CK 终点][finalCK]

### 3.2　可分解权与普通素数水平

**[已证]** 模上绝对值之和等价于允许任意 $|s_q|\le1$ 的符号选择。对良好可分解权的结果限定了 $s_q$。即使回到取绝对值**之前**的普通线性型，系数 $c_z$ 在大素模数上的支撑仍与良好可分解权不同。对任一素数 $p\le D_0,\ p\nmid N$，只有 $h=1,d=p$ 能给 $z=p$，所以 $c_p=\log p$。若权在水平 $Z=D_0 H_1^2$ 良好可分解，取 $Z_1=Z_2=\sqrt Z$，则其 Dirichlet 卷积在每个 $p>\sqrt Z$ 上都为零。若干同水平此类权相加也一样。$D_0$ 是固定幂时区间 $(\sqrt Z,D_0]$ 有这样的素数。混合侧 (7) 之前的 $\mu(k)$ 在大素模数上也不消失。要用分散法，必须为这些剩余模数另给估计，或改变恒等式。[Lichtman，定义 1.3–1.4][Licht] · [Huang–Li，§3.1–3.2][HL]

| 普通素数结果 | 剩余类、模数权与指数 | 对本题的作用 |
|---|---|---|
| Bombieri–Vinogradov，或直接用 Dirichlet GRH | 全部既约剩余类、全部模数的绝对和，任意固定 $\alpha<1/2$。GRH 给逐模 $O(\sqrt N\log^2(qN))$，求和给 $O(Q\sqrt N\log^2 N)$。 | 足以取 (8) 中的严格门槛。 |
| Bombieri–Friedlander–Iwaniec，Maynard | 固定非零 $a$，前者对良好可分解权到 $4/7-\epsilon$，后者对三重良好可分解权到 $3/5-\epsilon$。Maynard 的统一剩余类结果另要求模数有合适大小的因子。 | 权或模数族受限。[BFI][BFI] · [Maynard II][May] · [Maynard III][May3] |
| Lichtman 定理 1.7 | 三重良好可分解权，小 $\lvert a\rvert<x^\epsilon$ 到 $66/107-\epsilon$，$\lvert a\rvert<x^{1+\epsilon}$ 到 $(5-7/32)/8-\epsilon=153/256-\epsilon$。 | 后者在 $x=N$ 时确实覆盖 $a=N$。其 Goldbach 应用给表示数上界。[定理 1.7 与式 (1.7)][Licht] |
| Pascadi 定理 1.3 | 固定 $a$，三重良好可分解权到 $5/8-\epsilon$，指定上界线性筛权到 $3/5-\epsilon$，常数依赖 $a$。 | 文中另解释了大 $a$ 对 Ramanujan–Petersson 界的依赖。Dirichlet GRH 没有补上此谱输入，也不能任意指定模数权。[定理 1.3 及大剩余类备注][Pasc] |

例如 $1-153/256=103/256$ 只是一项不同范数的形式减法。它没有给 (8) 一个新的充分门槛。两个模数范围通过 $d k=N-n$ 的切分互补。证明估计的是两个不同的余项，并未要求两个集合的例外模数恰好相交或独立。[Huang–Li，式 (11)–(18)][HL]

### 3.3　K2 的例外能吸收，精度仍不够

**[已证] 文献中的条件陈述。** 记 $X_q=\#\{p<N:q\mid N-p\}$，$M_q=\pi(N)/\varphi(q)$。Karalis–Cleveland K2 的假设 1.4 要求有统一的 $\beta_*<1$ 使所有 Dirichlet $L$ 函数在 $\Re s>\beta_*$ 无零点，工程的 GRH 供应此前件。以下按任务指定的第一版编号。给定 $0<\epsilon<1/2$、$J>0$，对每个充分大的整数 $N$ 及每个 $1\le D\le N^{1-\epsilon}$，考察 $D<q\le2D,\ (q,N)=1$。

- 定理 1.5(a) 给每个**预先固定**的 $\rho>0$ 以 $|X_q-M_q|\le\rho M_q$，例外 $O_{\epsilon,\rho,J,\beta_*}(DL^{-J})$ 个。(b) 对任意子集 $\mathcal D$ 给 $\sum_{\mathcal D}|X_q-M_q|\le \rho\sum_{\mathcal D}M_q+NL^{-J}$。
- 定理 1.6(a) 将相对误差量化为 $O_{\epsilon,J,\beta_*}(L^{-1/2+\epsilon})$，同样至多 $O_{\epsilon,J,\beta_*}(DL^{-J})$ 个例外。(b) 对任意 $\mathcal D$ 给 $\sum_{\mathcal D}|X_q-M_q|\ll_{\epsilon,J,\beta_*}L^{-1/2+\epsilon}\sum_{\mathcal D}M_q+NL^{-J}$。被数的是普通素数，定理表述取端点 $N$。[K2 第一版第 2–3 页][K2]

1.5 使用 K1 推论 2.8。1.6 第一版还在命题 4.5 中核对了适用于端部附近的延拓。12 月 6 日的 K2 第二版保留目标类的 1.5、1.6，增加固定移位、$\operatorname{rad}(N)$ 很小的无条件情形及除数和应用。K1 新版的命题 10.3 收录了所需延拓。两份预印本未作为 CK 的 Lean 声明计入。即使完全接受 1.6，以下误差差距仍在。[K2 第二版][K2v2] · [K1 新版 §10][K1]

**[已证] 例外模数的贡献。** 设 $\mathcal B$ 为坏模数。一档内 $q/\varphi(q)\ll\log L$，故 $\sum_{\mathcal B}1/\varphi(q)\ll L^{-J}\log L$。带上 Huang–Li 真实出现的 $L\tau_3(q)$ 也可吸收。对真素数用 Brun–Titchmarsh，列的对数质量 $\ll_\epsilon N/\varphi(q)$。用 $\sum_{q\sim D}\tau_3(q)^2\ll D L^8$ 和 Cauchy–Schwarz，坏模数一档给 $O_\epsilon(N L^{5-J/2}\log L)$。真素数幂对全体 $q$ 也只给 $N^{1/2+o(1)}$，因为 $\sum_{q\mid v}\tau_3(q)=\tau_4(v)$。调大 $J$ 即可涵盖所有二进档。这个计算确实排除了“例外模数权重太大”这一解释。

好模数上的相对误差却只能取 $L^{-1/2+\epsilon}$。由 1.6(b)，一档普通素数**对数权**的总绝对误差给到 $O_\epsilon(NL^{-1/2+\epsilon})$，全段直加为 $O_\epsilon(NL^{1/2+\epsilon})$，尚未乘 (16) 的系数。换对数权可以直接用 K2 (4.11)，也可以把 $p<N/L$ 用 Brun–Titchmarsh 吸收，余部有 $\log p=L+O(\log L)$，并用 $L\pi(N)=N+O(N/L)$。普通侧 (16) 只用端点，因而丢失前缀不是这一步的首要断点。以 $\eta(N)$ 代入定理 1.5 的固定 $\rho$ 也得不到任意节省。[K2，§1.5 及 (4.11)][K2] · [Huang–Li，式 (16)][HL]

还有一个只检验**不等式能推出什么**的例子。取 $N=2^m$，固定 $1/2<\theta<1$，以普通素数对数权的归一化给素模数 $N^{1/2}<p\le N^\theta$ 赋形式误差 $e_p=NL^{-1/2}/\varphi(p)$，其余置零。这组数满足上述 K2 尺度的好模数及任意子集上界，例外为空。前节真实系数却给 $\sum c_p e_p\asymp(\theta-1/2)N\sqrt L$，因为 $\sum_{p\le x}\log p/(p-1)=\log x+O(1)$。这个例子没有假设此误差向量由素数实现。它说明 K2 给出的模长信息允许有害的符号整齐排列。因此今天可直接引用的条件蕴含仍是 **全部大偶数的 Goldbach 渐近式 $\Leftarrow$ 指定类的 Huang–Li 混合绝对分布，$\beta>1/2$**。若使用 (7)，还可取平方自由模数上的 (8)。现有输入也没有给出无额外对数余量的端点 $\beta=1/2$。最优必要指数未知。

## 4　Droll 稀释权的逐列检验

**[已证]** §10 的精确版本给同一个 $w_N$ 以 $0\le w_N\le2\Lambda_1$、$(w_N*w_N)(N)=0$（此节 $*$ 为加法卷积）、前缀偏差 $\le7L$，以及每个指定特征或 Fourier 网格测试的 $26\sqrt{y+1}\,L$ 界。$\Lambda_1(p)=\log p$，其余处为零。单靠这些测试的声明不能将 $\mu(N-n)$ 并入测试函数。查看**构造**可以逐点确定其支撑。在 $1\le n<N$ 内，$g(n)=w_N(n)-\Lambda_1(n)$ 的支撑包含于真正的素数对端点 $\{n:n,\ N-n\text{ 都是素数}\}$。区块端点是两对真素数的四个端点，另行删去的是未配对区块的真伴侣以及可能为素数的 $N/2$。由此有 $\mu(N-n)g(n)=-g(n)$。[Droll §10 工程文本](../refs/droll-exceptional-0129.txt) · [精确定理][Droll] · [端点及删除集合][edges] · [权的定义与边外取值][weight]

所以混合总前缀的改变量 $\le7L$。当 $q>1$ 时，若 $g(n)\ne0$ 且 $q\mid N-n$，则 $N-n$ 是素数，只可能 $q=N-n$。每列至多改一个位置，改变量 $\le L$。普通素数列也有同一性质。对 $q=1$ 两种中心化差均恒零。换回 $\Lambda$ 的真素数幂时，原始列按 $\tau(N-p^j)$ 合计，中心化项另按 $\sum_{q\le Q}1/\varphi(q)\ll\log(2Q)$ 合计。上标表示第一因子的取法，有

$$
\sum_{\substack{q\le Q\\(q,N)=1}}\max_{y<N}
    |\Delta_q^{\,w}(y)-\Delta_q^{\,\Lambda}(y)|
 \ll QL+N^{1/2+o(1)}\qquad (Q\le N).
\tag{9}
$$

对每个固定 $\delta>0$ 以及所有 $Q\le N^{1-\delta}$，右端节省任意固定对数幂。故 §2 的弱估计同样适用于这个 $w_N$。如果真 $\Lambda$ 有更强的特类 EH，(9) 连这个假设也转移。这里并没有证明任一方的强 EH。

**Huang–Li 用到的额外输入在第二因子。** 只把外侧 $\Lambda(n)$ 换为 $w_N(n)$，他们展开的仍是 $\Lambda(N-n)=-\sum_{d\mid N-n}\mu(d)\log d$。相应结论数的是 $(w_N*\Lambda)(N)$。事实上 $\sum_n g(n)\Lambda_1(N-n)=\sum_n g(n)\log(N-n)=O(L^2)$，由 $g$ 的支撑、$7L$ 前缀界及单调权的 Abel 求和立即得到。若要结论改成 $(w_N*w_N)(N)$，就需要同一除数恒等式对第二个 $w_N$ 也成立。它唯一规定了真实 $\Lambda$ 的系数，在真素数幂上已与 $w_N$ 不同。故不能凭 $(w_N*w_N)(N)=0$ 倒推 $w_N$ 违反普通或混合的某个特类 EH。单类测试本身看不出这次稀释，区分力由补数侧的精确算术恒等式提供。[Huang–Li，(10)–(12)][HL] · [Droll 的实际构造][weight]

## 5　六个固定偶数的实测

**[启发]** 对每个 $N$ 遍历 $1\le q\le\lfloor N^{3/5}\rfloor$ 的**全部**列。记 $U_q=\sum_{p<N,\ q\mid N-p}\mu(N-p)$。下表的分位数取最后一档 $N^{0.55}<q\le N^{0.6}$、$(q,N)=1$ 且 $q$ 平方自由，统计 $|U_q|/(\pi(N)/\varphi(q))$。最后两列则取**所有**与 $N$ 互素的 $q\le N^{0.6}$，使用含真素数幂的 $\Lambda$，前缀最大值遍及每个整数 $y<N$。非平方自由 $q$ 的 $U_q$ 恒零，但它的中心化误差仍须计入。[实验说明与复跑方法](../experiments/T5-mixed/RESULTS.md) · [分位数](../experiments/T5-mixed/bands.csv) · [绝对和](../experiments/T5-mixed/levels.csv)

| $N$ | $Q$ | $U_1$ | 中位数 | 95% 分位 | $\sum_q\lvert\Delta_q(N-1)\rvert/N$ | $\sum_q E_q/N$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1,000,000 | 3,981 | 20 | 0.1277 | 0.3819 | 0.15335 | 0.19242 |
| 1,048,576 | 4,096 | 258 | 0.1024 | 0.2902 | 0.13025 | 0.18646 |
| 9,699,690 | 15,561 | −6,285 | 0.9023 | 1.0679 | 0.48833 | 0.49013 |
| 10,000,000 | 15,848 | −309 | 0.0835 | 0.2612 | 0.09857 | 0.12749 |
| 99,999,982 | 63,095 | 1,958 | 0.0420 | 0.1254 | 0.05880 | 0.08800 |
| 100,000,000 | 63,095 | 873 | 0.0555 | 0.1666 | 0.06329 | 0.08413 |

在 $N=10^8$，$Q=10^4$ 时 $\sum E_q/N=0.03064$，扩大到 $63\,095$ 后为 $0.08413$。相对比最大的列为 $q=53\,277=3\cdot7\cdot43\cdot59$，209 个素数中 110 个符号非零，$U_q=-64$，$|U_q|\varphi(q)/\pi(N)=0.32472$。另一类行为出现在 $N=9\,699\,690=2\cdot3\cdot5\cdot7\cdot11\cdot13\cdot17\cdot19$。取素数 $q=14\,629$，56 项全部为 $+1$，相对比为 $1.2680$。在这一列 $\kappa=(N-p)/q\le663$。除 $p\mid N$ 的候选外，$\kappa$ 与上述八个素数都互素，合数只可能是 $23^2$，而 $\kappa=1$ 给出 $41\mid N-q$。$\kappa=23^2$ 时也有 $71\mid N-529q$。这 56 项的商遂都是与 $q$ 不同的素数。此时 $\mu(q\kappa)=+1$ 由有限因子范围决定。相对比的分母是模型给出的素数数目，因而允许超过 1。[异常列](../experiments/T5-mixed/outliers.csv) · [独立复核](../experiments/T5-mixed/validation.txt)

**筛权的实际线性型。** 取 $R=\lfloor\sqrt{\lfloor N^\theta\rfloor}\rfloor$，

$$
\lambda_d=1_{d\le R,\,(d,N)=1}\mu(d)\frac{\log(R/d)}{\log R},
\quad c_q^{(R)}=\sum_{[d,e]=q}\lambda_d\lambda_e,\quad
\sum_{q\mid v}c_q^{(R)}=\Big(\sum_{d\mid v}\lambda_d\Big)^2.
$$

这是 Selberg 型平方除数权，支持在 $q\le R^2$。在 $N=10^8,\ R=251$，未加 $\log p$ 的原始线性型 $\sum c_q^{(R)}U_q=-3342.521$，中心化后为 $-3587.442$，对应的非负筛后素数总质量为 $1\,616\,279.384$，中心化比值为 $-0.002220$。用 $\Lambda$ 时中心化和是 $-65\,381.016$，绝对值逐模累加的 $\sum|c_q^{(R)}\Delta_q(N-1)|=271\,621.714$。同一 $R$ 的线性型容许模数间抵消。样本中最高实测指数为 $0.6$，没有从这些有限值拟合渐近分布指数，更没有由筛权线性型恢复 EH。质数部分用整数计算，对数权用双精度。[五个筛限的全表](../experiments/T5-mixed/sieve.csv) · [随指数的变化](../experiments/T5-mixed/levels.png)

**Rosser 线性筛上下权。** 另取 $D=\lfloor N^\theta\rfloor$、$z=D^{1/3}$，只筛 $p<z,\ p\nmid N$。对平方自由 $d=p_1\cdots p_r$ 以降序排素因子。上权在每个奇数 $j\le r$ 满足 $p_1\cdots p_{j-1}p_j^3<D$ 时取 $\mu(d)$，下权检验偶数 $j$，其余权为零，且 $\lambda^\pm_1=1$。这一组权正负不定，所谓上下界用于不带 $\mu$ 的筛指示。$N=10^8,\ D=63\,095$ 时，素数混合和的中心化线性型分别为 $-4\,423.36$ 与 $-3\,838.19$，相应逐模绝对包络为 $13\,174.75$ 与 $12\,557.95$。两权在本例各有 94、77 个非零系数，最大支撑模数仅为 3,441、6,699。由这些线性型的大小无法判断 $q$ 接近 63,095 时的逐模误差。[所有 Rosser 上下权及 $\Lambda$ 版本](../experiments/T5-mixed/rosser.csv) · [Pascadi，§5 的权定义](https://arxiv.org/pdf/2505.00653#page=23)

## 6　还缺的那一项

**[开放]** 在 RH、Dirichlet GRH 及已有普通素数分布结果上，一条精确的充分条件是 (8)。在中心区间 $[N/L,N-N/L]$，式 (5) 对典型商、任意模数符号和共同子区间给出任意阶对数节省。式 (3) 的 GRH 项与取整误差还有幂次余量，容斥边界只给任意阶对数节省。主要缺口是少标记商的**带符号**估计及其中心化。若以 (8) 为目标，§2.3 两个端段的 Brun–Titchmarsh 上界每档仍是 $O(N/L)$，全和 $F_N/\varphi(q)$ 也只用了半次对数节省。两项都须进一步控制，或连同异常商在三角截断的有符号总和中一并处理。若继续按模数先取绝对值，并给每个二进档均匀分配预算，那么每档 $O(N L^{-2-\epsilon})$ 可在 $O(L)$ 档后满足 (8)，再由 (7) 吸收一个 $\log N$。当前 (1) 每档至多给 $NL^{-1/2+\eta}$，在这个分配下差约 $3/2$ 次对数幂。原文完整 EH 要求对每个固定 $A$ 都节省 $L^A$，缺口更大。这个预算是充分的，没有必要性断言。

下一步可从 $q\sim D$、$D$ 在平方根附近的平方自由模数着手。取 $D_0=N^\theta$、$\theta<1/2$，(7) 取绝对值之前的目标是

$$
\mathcal R_2=
\sum_{\substack{q<N/D_0\\(q,N)=1}}\mu(q)
\sum_{n<N-D_0q} b_N(n)
 \left(1_{q\mid N-n}-\frac1{\varphi(q)}\right)
 \log\frac{q}{N-n}=o(N).
\tag{10}
$$

配合普通侧和已知终点，(10) 本身就足够。对实际命中列的 $n$ 置 $\kappa=(N-n)/q$，则 $\kappa>D_0$，而 $\mu(q)\mu(q\kappa)=\mu^2(q)\mu(\kappa)1_{(q,\kappa)=1}$。外面的 $\mu(q)$ 在这一项中消去了模数的符号，剩下的具体问题是少标记的大商的 $\mu(\kappa)\log\kappa$ 怎样与减去的均值共同抵消。零命中时仍有真实素数补数，Droll 的检验又表明只加强外侧线性测试无法识别自卷积。这正是需要补入新算术信息的位置。固定移位的孪生素数也有少标记的真素数端点，本报告的行列式格使用了反射目标 $N$。数值和格计数都没有消除这一奇偶性障碍。[障碍地图 §3](01-landscape.md) · [Lin 命题 1.5][Lin] · [Huang–Li §3.2][HL]

## 文献版本

- Jing-Jing Huang、Huixi Li，arXiv:2005.03811v2，2022-08-28。本文的式号对照采用这一版。[论文全文][HL]
- 混合权 Lean 声明按 Goldbach-Proofs 的提交 `1ebcaf9077dd` 审读。Droll 稀释权的支撑和前缀界按提交 `b9a1090c9961` 审读。[混合权源码][CK] · [CK 构建记录][audit] · [Droll 定理及依赖][Droll]
- KenRui Lin 的定量预印本登记于 2026-11-29。Karalis–Cleveland 的 K2 第一、二版分别登记于 12 月 5、6 日，本文分别用到标记商的上界筛和普通素数的定理陈述。K1 的延拓见第 4 版。[Lin][Lin] · [K2 v1][K2] · [K2 v2][K2v2] · [K1 v4][K1]
- 普通素数越过平方根的权与剩余类限制按各原文核对。[Bombieri–Friedlander–Iwaniec][BFI] · [Maynard II][May] · [Maynard III][May3] · [Lichtman][Licht] · [Pascadi][Pasc]

[HL]: https://arxiv.org/pdf/2005.03811
[Lin]: https://zenodo.org/records/24635814/files/QuantitativeReflectedChowla_RoughPrimeParity.pdf?download=1
[K2]: https://zenodo.org/records/24866937/files/One-residue-class-for-almost-all-moduli.pdf?download=1
[K2v2]: https://zenodo.org/records/24891561/files/One-residue-class-for-almost-all-moduli.pdf?download=1
[K1]: https://zenodo.org/records/24915629/files/A-bilinear-estimate-at-a-Goldbach-target.pdf?download=1
[Licht]: https://arxiv.org/pdf/2309.08522#page=4
[Pasc]: https://arxiv.org/pdf/2505.00653#page=2
[BFI]: https://doi.org/10.1007/BF02399204
[May]: https://arxiv.org/abs/2006.07088
[May3]: https://arxiv.org/abs/2006.08250
[CK]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/tree/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3
[audit]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/discussions/3
[finalCK]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L17614-L17626
[dyad]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L17062-L17077
[parameters]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusShiftedPrimesLargeShift.lean#L1885-L1893
[q9r]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusShiftedPrimesLargeShift.lean#L1136-L1147
[CKexc]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L54-L146
[CKcrt]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L407-L480
[CKI]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L614-L632
[CKV]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L1257-L1393
[CKCS]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L1476-L1503
[CKenergy]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L2318-L2354
[CKlattice]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L4359-L4375
[CKmajor]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L3300-L3310
[CKminor]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L15778-L15793
[CKassembly]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L16846-L16875
[Droll]: https://github.com/2batsloverandomartifactromps-dotcom/goldbach-frontier/blob/b9a1090c996159da138958e0939535a836e49d63/lean/Goldbach/Barrier2.lean#L9-L17
[edges]: https://github.com/2batsloverandomartifactromps-dotcom/goldbach-frontier/blob/b9a1090c996159da138958e0939535a836e49d63/lean/Goldbach/Barrier2Blocks.lean#L53-L211
[weight]: https://github.com/2batsloverandomartifactromps-dotcom/goldbach-frontier/blob/b9a1090c996159da138958e0939535a836e49d63/lean/Goldbach/Barrier2Weight.lean#L20-L95
