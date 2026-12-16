# X93 同余乘积中的一条任意列与两个分离的模因子

[B] 独立复核。[推过] 由 [Lichtman 1.8](https://arxiv.org/pdf/2309.08522#page=4) (1.8)–(1.9) 得到的参数域。$X$ 表示总规模，$x$ 只表示模长指数。下文把每个 $r,q$ 的联合权与分离权分开。先看任意 $|a|\le C X$ 的非零整数。

## 1　结论及基线

记
$$
 T=X^t,\qquad M=X^{1-t},\qquad R=X^d,\qquad Q=X^{x-d}.
$$
$0<d<t<x<1$，$x>1/2$。变量在对应二倍盒上，允许长度相差固定常数。$\psi$ 为固定紧支撑的光滑函数，三列 $\alpha_m,b_r,c_q$ 任意，逐项为 $X^{o(1)}$。置
$$
 E(a)=
 \sum_{\substack{r\sim R,\ q\sim Q\\ (a,rq)=1}}
 b_r c_q
 \sum_{\substack{m\sim M\\(m,rq)=1}}\alpha_m
 \left(\sum_{n:\ mn\equiv a\bmod rq}\psi(n/T)
             -{T\over rq}\widehat\psi(0)\right).
$$
设 $\theta=7/32$。在下列条件下存在固定 $\rho>0$ 使 $E(a)\ll X^{1-\rho}$，对 $a$ 一致。
$$
             d<t,\qquad
             4x-3d<1+t-\theta,\qquad
             4x-d-t<2.                                           \tag{P1}
$$
只须一个给定的模数分解。$m$ 可来自三份光滑整数的乘积，把每个乘积上的系数合并即得。结论对逐模任意的联合权 $b_{r,q}$ 另有界，见本节末。若要用标准的 $1/\varphi(rq)$ 与 $n$ 互素均值，按 $rq$ 的约数作一次容斥，单项的均值误差为 $O(\tau(rq)/\varphi(rq))$，总损失 $X^{1-t+o(1)}$。

参数举例，$t=.41,\ d=.405,\ x=.60$ 时三条余量分别为 $.005,.00625,.415$。$x=.51,\ d=.25,\ t=.4$ 时第二条差 $.10875$，本式未覆盖。若能让 $d$ 从下接近 $t$，可取
$$
             x<\min\{t+(1-\theta)/4,\ (1+t)/2\}.
$$
在 $t=.4$ 可到 $.5953125$ 以下。到 $3/5$ 要 $t>.4046875$ 并有靠近 $t$ 的模因子。对给定 $x,t$ 要寻找的模因子满足
$$
       \max\{0,(4x-1-t+\theta)/3,\ 4x-2-t\}< d<t.
$$

[推过] **联合权基线。** X89 的 LONGPAIR (L3) 取 $(u,\alpha,\beta)=(d,x-d,1-t)$。前两式化为 $d<t,\ 6x-d<2+2t$。第三式 $2x<3t$ 自动成立，因为 $3<6x<2+3t$ 使 $t>1/3$，再用 $2x<2/3+t$。该文 §4 先固定第一枚模因子 $r$，再在 $m$ 上用 Cauchy，$q$ 上的系数可依赖该固定的 $r$。因此同一段证明支持联合权 $b_{r,q}$。直接对本式作一次 Poisson 得到同一倒数相位。对 $x=.51,d=.25,t=.40$，$6x-d=2.81>2.80$，对调两枚模因子则恰等号。若 $d$ 可调，旧法极限为 $(2+3t)/6$，新法第一条上界超过它当 $t>1/6+\theta/2$。

## 2　化成两个光滑变量的倒数和

以下 $\epsilon>0$ 可任意缩小。对 $n$ 作 Poisson 并扣零频，$|h|\le H=X^\epsilon RQ/T$，更高频任意省幂。用 Mellin 反演或对三个归一化长度作光滑 Fourier 分离，吸收 $T/(rq)$ 及 $\widehat\psi(hT/(rq))$。分成二倍盒，分离系数总质量损失 $X^{O(\epsilon)}$。因而只需证明
$$
 B=\sum_{m,r}\alpha_m b_r
       \sum_{\substack{q,h\\(m,rq)=1}} c_q v_h
                 e(a h\bar m/(rq))
       \ll X^{-\rho'} MRQ,                                       \tag{P2}
$$
其中 $e(y)=\exp(2\pi iy)$，$h$ 的正负可分开，$|v_h|\le1$。$(a,rq)=1$ 是两个独立限制，已经吸收进 $b_r,c_q$。

为逐字符符合 Lichtman 的 $S\ge1,\ s\in(S,2S]$，令 $p$ 为一枚不整除 $rq$ 的小素数。偶中心可一律取 $p=2$。一般中心先取前 $k=O(\log X/\log\log X)$ 枚素数使其积大于所有 $rq$，按第一枚不整除 $rq$ 的 $p$ 分组。每枚更早的素数分成“整除 $r$”和“不整除 $r$ 且整除 $q$”两种，至多 $k2^k=X^{o(1)}$ 个分离限制。$p\le X^{o(1)}$。在 $c_q$ 保留 $p\nmid q$，在 $r$ 的外和保留 $p\nmid r$。

对 $m,r$ 联合 Cauchy，第一因子平方为 $O(MR X^{o(1)})$。第二因子平方用非负光滑包络延长 $m,r$，只保留 $p\nmid r$ 及和内 $(m,rq)=1$。展开后令
$$
              b=q_1q_2,\qquad n=h_1q_2-h_2q_1.
$$
$n=0$ 的组数 $\ll HQ X^{o(1)}$，因相同的正整数积仅有除数个分法。贡献 $\ll MRHQ X^{o(1)}=o(MRQ^2)$ 有固定幂节省，由 $H/Q=X^{d-t+\epsilon}$。非零项按 $n$ 正负及 $b,n$ 的二倍段分组。倒数互反给
$$
 e\!\left({an\bar m\over rb}\right)
   =e\!\left(-{an\overline{rb}\over m}\right)
      e\!\left({an\over mrb}\right)
   =e\!\left(-{pan\overline{rb}\over pm}\right)
      e\!\left({an\over mrb}\right).
$$
第二步用 $(rb,pm)=1$。最后的光滑相位满足 $|an|/(mrb)\ll X^\epsilon$，因为 $|a|\ll X$，$|n|\ll HQ$，$b\asymp Q^2$。它满足 (1.8) 所需的归一化导数界，也可先 Mellin 分离掉。

将 $c_{q_1}\overline{c_{q_2}}v_{h_1}\overline{v_{h_2}}$ 按 $(n,b)$ 合并为 $B_{n,b}$。用 (1.8) 的变量依次为
$$
 (c_{\rm DI},d_{\rm DI},n_{\rm DI},r_{\rm DI},s_{\rm DI})=(m,r,|n|,b,p),
 \qquad q_0=1,\quad a_{\rm DI}=p|a|.
$$
相位符号可通过共轭调整。取 $C\asymp M,D\asymp R,N'\ll HQ,R'\asymp Q^2,S\asymp p$，$s$ 的列只在 $p$ 非零。所有 $p^{O(1)}$ 都并入 $X^{o(1)}$。特别地，外侧互素限制正是 $(rb,pm)=1$，没有引入 $r$ 与 $q_i$ 互素或者 $q_1$ 与 $q_2$ 互素的假设。

## 3　系数的约数切片

对整数 $z\ge1$ 有
$$
            \sum_{b,n\ne0:\ z\mid n}|B_{n,b}|^2
                     \ll X^{o(1)}{H^2Q^2\over z}.                  \tag{P3}
$$
证明时先按 $g=(q_1,q_2)\sim G$ 分块，记 $q_i=g u_i$。给定 $b$ 有 $X^{o(1)}$ 个有序因子对。固定其中一对及非零 $n$，方程 $h_1u_2-h_2u_1=n/g$ 在 $h_i$ 盒内至多 $O(1+HG/Q)$ 个解，因为 $(u_1,u_2)=1$。对给定 $g$，非零 $n/g$ 且 $z\mid n$ 的取值数至多 $O(HQ(g,z)/(gz))$。每个取值先定 $h_2,u_1$，再按 $h_1u_2=n/g+h_2u_1$ 用除数界。右侧为零时因 $h_1\ne0$ 无解。故每个取值贡献 $\ll X^{o(1)}HQ/g$ 组。乘上重数并用 $\sum_{g\sim G}(g,z)\ll G\tau(z)$，得
$$
 X^{o(1)} {H^2Q^2\over z}\left({1\over G}+{H\over Q}\right).
$$
对 $G$ 作二倍求和及 Cauchy 即得 (P3)。所需的 $z$ 为 $p|a|$ 的素因子生成的数，
$$
 \sum_{z\mid(p|a|)^\infty} z^{\theta-1}
      =\prod_{\ell\mid p|a|}(1-\ell^{\theta-1})^{-1}=X^{o(1)}.
$$
最后一步因单个因子有固定上界且不同素因子数 $O(\log X/\log\log X)$。

## 4　逐项验算

把 [定理 1.8 式 (1.8)–(1.9)](https://arxiv.org/pdf/2309.08522#page=5) 在 $q_0=1$ 的形式写出。用 $A=p|a|$，$C,D,N',R',S\ge1$。列 $u_{j,k,\ell}$ 支持于 $0<j\le N'$，$R'<k\le 2R'$，$S<\ell\le 2S$，记 $U_z^2=\sum_{k,\ell}\sum_{z\mid j}|u_{j,k,\ell}|^2$。权 $g(c,d,j,k,\ell)$ 光滑紧支撑，前两维落入 $(C,2C]\times(D,2D]$，对 $w=(c,d,j,k,\ell)$ 满足 $|\partial^\nu g|\ll_\nu\prod w_i^{-\nu_i(1-\epsilon_0)}$。则
$$
 \left|\sum_{j,k,\ell}u_{j,k,\ell}
     \sum_{c,d:(kd,\ell c)=1}g(c,d,j,k,\ell)
     e\left(\frac{Aj\overline{kd}}{\ell c}\right)\right|^2
 \ll (ACDN'R'S)^{O(\epsilon+\epsilon_0)}J^2,
$$
$$
\begin{aligned}
J^2={}&\sum_{\substack{z\mid A^\infty\\ z\le 2N'}}
   (Az)^\theta[CS(N'/z+R'S)(C+DR')+AN'R'S]U_z^2\\
 &+[CS(CD\sqrt{R'})^{2\theta}(N'+R'S)^{1-\theta}
          (C+DR')^{1-2\theta}+D^2N'R']U_1^2 .
\end{aligned}
$$
条件 $(k,\ell)=1$ 包含在内和互素条件里。互反后的光滑相位仅依赖 $m,r,j,k$，在正幂增长的维度上取 $\epsilon$ 足够小于 $\epsilon_0$ 即满足导数界。在 $j$ 可能很小的段，$|\partial_j e(an/(mrb))|\ll X^\epsilon/(HQ)$，同样适用。用有限多个稍错位的二倍盒构造 $m,r$ 的光滑包络，另三维加在列支撑上恒为 1 的光滑截断。取 $S=p/2$。代入上节的 $U_z$ 估计，除去 $X^{O(\epsilon+\epsilon_0)+o(1)}$，得非对角部分绝对值的平方上界
$$
 H^2Q^2\left[
   X^\theta\{M(HQ+Q^2)(M+RQ^2)+XHQ^3\}
   +M(MR Q)^{2\theta}(HQ+Q^2)^{1-\theta}(M+RQ^2)^{1-2\theta}
   +R^2HQ^3
 \right].                                                        \tag{P4}
$$
这里对第一大项用 (P3) 处理 $z$，并把 $N'/z$ 放大到 $HQ$。对其余项用 $z=1$。目标是比 $(MRQ^2)^2$ 省幂。去掉外面的 $H^2Q^2$ 后，目标为 $(MRQ/H)^2=X^{2-2\epsilon}$。

因 $d<t$，有 $H\ll Q$。因 $2x-d-(1-t)=(2x-1)+(t-d)>0$，有 $M<RQ^2$。记 $q=x-d$，忽略 $O(\epsilon)$，四项的指数分别为

| 项 | 指数 |
|---|---|
| $X^\theta M Q^2 RQ^2$ | $e_1=\theta+1-t+4x-3d$ |
| $X^{1+\theta}H Q^3$ | $e_1$ |
| $M(MRQ)^{2\theta}(Q^2)^{1-\theta}(RQ^2)^{1-2\theta}$ | $e_2=e_1-\theta(2t+4q-1)$ |
| $R^2HQ^3$ | $e_3=4x-d-t$ |

$2t+4q-1>0$，因 $q=x-d>1/2-t$ 且 $t\ge1/2$ 时直接成立。因此 (P1) 使四项均严格小于 2。若 $\mu=\min(t-d,\,2-e_1,\,2-e_3)$，可以先把全部 $O(\epsilon+\epsilon_0)$ 取到小于 $\mu/20$，再取 $X$ 大，最后的 $\rho$ 例如可取 $\mu/8$。这证明 (P2)，从而得 (P1)。

## 5　短核与公因子

[推过] 在同样的 $m,n,r,q$ 盒内改为
$$
                    Bmn\equiv a\pmod{rqs},\qquad B,s\le X^\eta,
                    \qquad (rq,a)=1.                              \tag{P5}
$$
此处 (P5) 允许 $|a|\ll BX$，$X=MT$。$B,s$ 是短模数或若干短模数的乘积。每个 $(B,s)$ 的大因子权仍按 $m,r,q$ 分离。置 $c=(Bm,s)$ 分组，仅看 $m$ 列。若 $c\nmid a$ 直接无解。否则令
$$
                 h=(a/c,s/c),\qquad m'=Bm/c .
$$
由 $(m',s/c)=1$ 及原式可知 $h\mid n$，置 $n=hn'$。有精确等价
$$
  m'n'\equiv a'\pmod{r' q},\qquad
       a'=a/(ch),\quad r'=rs/(ch),\quad (a',r'q)=1.
$$
若 $(m',rq)>1$ 无解，已由新式的互素限制吸收。因 $(m',s/c)=1$，原式有解时 $(Bm,rqs)=c$。这个值即原本单个 $n$ 的零频密度分子，新式的主项为
$$
           {T/h\over r'q}\widehat\psi(0)={Tc\over rqs}\widehat\psi(0).
$$
新 $m',r'$ 仍只需任意系数，放入新二倍盒，其他位置取零。$M'=BM/c,T'=T/h,X'=M'T'=BX/(ch)$，$|a'|\ll X'$。新指数按 $X'$ 计算。$X'/X$ 在 $[X^{-\eta},X^\eta]$ 内，$R'/R=s/(ch)$ 在 $[1,X^\eta]$ 内，各指数变化小于 $3\eta$。取
$$
 0<\eta<\frac1{200}\min\{\mu,d,t,x-t,x-1/2,1-x\},
$$
所有余量至少保留一半。每项可取 $\rho'\ge\mu/16$。即使按 $B,s$ 各花 $X^\eta$、按 $c$ 花 $X^{o(1)}$，乘回 $X'\le X^{1+\eta}$ 后仍省固定幂。更一般的短核展开只须保证合并后的每对 $(B,s)$ 系数为 $X^{o(1)}$，或按相同原则再缩 $\eta$。

若 $r,q$ 各来自若干枚固定正幂以上的素因子，实际求和本来包括其中整除 $a$ 的标记，需在 (P5) 前处理。对反射问题的原始内窗，任一此类标记 $p\mid a$ 强制 $p\mid Bmn$，故真实行至多 $\ll BX/p$，每行权为 $X^{o(1)}$，而 $a$ 只有 $O(1)$ 枚这样的素因子。若另需删除相应的形式主项，利用
$$
 \sum_{m\sim M}\frac{(Bm,rqs)}{rqs}\,1_{(Bm,rqs)\mid a}
 \ \le\ \frac1{rqs}\sum_{e\mid(a,rqs)}e\#\{m\sim M:e\mid Bm\}
 \ \ll\ \frac{MB\,\tau(a)}{rqs}.
$$
最后一步因正倍数个数至多 $2M(e,B)/e$。在 $p\mid r$ 或 $p\mid q$ 上求和损失至多 $X^{o(1)}/p$，短模数总长可按最小标记指数再缩。此处要求原始受数为非零内窗整数，排除 $Bmn=a$ 造成除数个数无界的情形。

在双端反射内窗中，用 [复核 §1](AUDIT.md) 的分离逼近及 (A1) 归一主项。

## 6　有限核对

[数值] 同目录运行 `python3 -B pair_check.py`，[输出](pair_checks.json)。逐条用分数比较 (P4) 与 (P1)，并将旧法边界同列。三个过线参数 $(x,d,t)$ 为 $(.600,.405,.410),(.601,.409,.412),(.594,.399,.400)$。第一例四个余量 $t-d,2-e_1,2-e_2,2-e_3$ 为 $1/200,1/160,11/80,83/200$。把第一例的 $x$ 改为 $.602$，第二个余量降到 $-7/4000$。

在 90000 组小整数上，直接按 $(Bm,rqs)$ 求出原式所有解构成的等差数列，再与 $c,h$ 两次约化得到的等差数列比较，空集 36888 组，$c>1,h>1$ 同时出现 8733 组。额外在 318672 个 $n$ 值上比较两边命中与否，另有 9808 个互反相位按整数同余逐项核对，含 2928 个 $(q_1,q_2)>1$ 的例子。

## 7　与前例的分界

[推过] 最接近的固定余数做法是 [BFI 1986](https://link.springer.com/article/10.1007/BF02399204) §12，具体按 [2611.29075 命题 8.9](https://arxiv.org/pdf/2611.29075#page=18) 及 [2608.13299 引理 4.1](https://arxiv.org/pdf/2608.13299#page=22) 的重述和证明核对。后者同样经过 Cauchy、$e=a(h_1q_2-h_2q_1)$、按 $(q_1,q_2)$ 分组、二阶重数估计和多线性谱界。其估计常数依赖 $a$。经典 Deshouillers–Iwaniec 定理 12 末项的修正版见 [BFI 2019 引理 2.1](https://arxiv.org/pdf/1903.01371#page=1)，采用 $D^2NR$。本稿需要 (P3) 逐个 $z\mid (p|a|)^\infty$ 切片，再用大余数的五线性界。方法主干已有前例。

**$a^\theta$ 不能从例外谱项单独删去。** [Lichtman 第 7 页](https://arxiv.org/pdf/2309.08522#page=7) 与[第 42 页引理 9.6](https://arxiv.org/pdf/2309.08522#page=42) 明确指出，处理 $\rho_{j,1/s}(an)$ 时有限处 Hecke 特征值引入 $(az)^{\theta/2}$。平方才是 (P4) 第一项的代价。Pascadi [命题 3.7 式 (3.6)](https://arxiv.org/pdf/2505.00653#page=12) 对相位 $n\overline{rd}/(sc)$ 的例外谱因子可以很小。直接把 $a$ 合入频率会把 $N'$ 放大到 $|a|HQ$，使 $RS+N'$ 失去 (P4) 的长度。当 $|a|\asymp X$ 时即便把该例外谱因子置为 1，这一步仍留下 $M(M+RQ^2)XHQ$，其指数为 $2+4x-2d-2t>2$。Pascadi [命题 4.5](https://arxiv.org/pdf/2505.00653#page=22) 的 $5/8$ 是固定 $a$、三重良分解权、短端粗数支持并具 Siegel–Walfisz 性质。新 [2611.34917 定理 4.7](https://arxiv.org/pdf/2611.34917#page=41) 对 (P2) 不分解 $rq$ 时有 $|a|H^2$ 项，单此一项要 $3(x-t)<x-t$ 才够。[定理 5.2](https://arxiv.org/pdf/2611.34917#page=48) 的末个模长限制在 $|a|\asymp X$ 同样不足。

[灵感] 若把 (P4) 首项中的有限处指数换成 $\theta_f$，保留后面的 $\theta=7/32$，则 $(.51,.25,.40)$ 要 $\theta_f<.11$，换成 $d=.26$ 要 $\theta_f<.14$。当 $t=.4$ 允许把 $d$ 选到足够接近 $.4$ 时，过 $.60$ 需要 $\theta_f<.20$。这些点的 $e_2,e_3$ 在现有 $\theta$ 下已有余量。可检验的加强是只对本稿的 $B_{n,b}$ 估计带大整数 $a$ 的有限处系数二阶矩，按 $q_1q_2$ 的层级合计，再与把 $a$ 单独取最大值的 (P4) 比较。

**其他输入。** [Lichtman 定理 1.7](https://arxiv.org/pdf/2309.08522#page=4) 对大余数给出的 $153/256$ 对象是素数和三重良分解权。[Maynard II 命题 5.1](https://arxiv.org/pdf/2006.07088#page=7) 的 $3/5$ 也用三重良分解权。[Maynard III 命题 5.1–5.4](https://arxiv.org/pdf/2006.08250#page=8) 允许每个模数分别选剩余类，但 5.1 的短模因子至多 $X^{1/10-3(x-1/2)}$，5.2 需要三段，5.4 允许三个光滑变量加一列长度 $<\min(RX^{-4(x-1/2)},\sqrt Q X^{-2(x-1/2)})$ 的任意系数，结论为省任意对数幂。若 $m$ 确实有足够短的一枚，其余三枚均光滑，5.4 可给相应的对数版。[Polymath 定理 2.8](https://arxiv.org/pdf/1402.0811#page=11) 与 [Stadlmann §2.1.1](https://arxiv.org/pdf/2309.00425#page=7) 用稠密可分或光滑模数。两枚指定模因子并不保证有这些细分。完整题录、可读范围和误命中见 [前例记录](../../x/kg/surveys/X93-price.json)。
