# [B] M57 · 脱离固定反模型，回到真实的合数行

[推过] [A] 的 bus 248、249 把「给余因子任意权」和「移去标记」分开。这里先在零标记处固定一个有界权。它消去整个层号空间的一类偏差，且在所有层上共用同一串系数。

## 三个待取的真实输入

沿用 [M50](../../x/kg/research-minimum.md) 的 $N/4<p\le N/3$、$n=N-p$、每行质量 $\log p\log n/(\mathfrak S(N)N/12)$。$C_{N,k}(u)$ 数平方自由、恰 $k$ 枚因子且每枚 $>N^{1/u}$ 的行，$A_k(u)$ 为普通参考。取 $m_{N,k}=C_{N,k}(2k)/A_k(2k)$，$k\ge2$。记 $\mu_{N,k}$ 为行测度，坐标取 $\log q/\log N$，$\nu_k$ 为 M50 的参考测度。所有 $N$ 的极限沿偶数。

1. **合并后的最小门槛误差**。先跨层相加再取绝对值，要求
$$
 \mathcal E(H)=\limsup_N\sum_{u=3}^H
      \left|\sum_{2\le k<u}\{C_{N,k}(u)-m_{N,k}A_k(u)\}\right|
       \le H^{o(1)} . \tag{E}
$$
固定任意 $\epsilon>0$ 允许 $O_\epsilon(H^\epsilon)$。M50 的 (D) 在绝对值内只有一层，且要求 $\log(1+D)=o(\sqrt{\log H})$。M50 的临界族通过 (E)。
2. **一个有界的行权**。每个充分大的整数 $h$ 规定
$$
 U=2^{\lfloor h/1024\rfloor},\quad X=\log U,\quad
 M=\lceil256X\rceil,\quad J=(1/(2h),1/h].
$$
使用[本轮式 (5)](RESULTS.md) 的系数，固定 $s=1/512$，$\beta_s>0.6012$。将第 $j+1$ 小坐标写成 $t_{(j+1)}$。定义
$$
 W_h(t)= {\bf1}_{3\le k\le M,\ \min t_i>1/U}
      \frac{e^{\beta_s X}}{\sqrt M}
      \sum_{j=1}^{k-1} q(j){\bf1}_{t_{(j+1)}\in J}.
$$
由平方和界 $|W_h|\le1$。它直接跳过最小因子、素数和半素数。要求
$$
 \limsup_N\left|\sum_{k=3}^M\int W_h\,d(\mu_{N,k}-m_{N,k}\nu_k)\right|
 \ll U^{3/5}. \tag{R}
$$
允许把 $3/5$ 换成任意固定 $\beta<b_*$，同时预选更小的固定 $s$ 使 $\beta_s>\beta$。参数在观测前固定。只要对各个 $j$ 的区间指示给出同一上界也够，因为系数的绝对值之和至多 1。
3. **奇层锚点**。沿用 M50 的 $\liminf_N m_{N,3}>0$，记为 (H)。

**输出**。(E)、(R) 使每个固定层都满足 $m_{N,k}=1+(-1)^k(1-G_N)+o(1)$，$G_N$ 为相同权下的素数补数质量。再加 (H) 给 $\liminf_N G_N>0$，所以每个充分大偶数在该区间有正比例的哥德巴赫表示。三项全部只读合数补数。纯奇偶表 $m_{2i}=2,\ m_{2i+1}=0,\ \mu_k=m_k\nu_k$ 在合数层通过前两项，第三项将它排除。

## 用一个孤立奇点包住所有标记阶

取任一对角极限，记 $m_1=G$，
$$
 T(u)=G+\sum_{k\ge2}C_k(u),\qquad Q(u)=\sum_{k\ge1}m_k A_k(u),\qquad E(u)=T(u)-Q(u).
$$
由粗筛有 $T(u)=\alpha u+O(u e^{-cu})$，$\alpha=e^{-\gamma_{\rm Euler}}$。故 $\sum_{u\le H}|Q(u)-\alpha u|\ll_\epsilon H^\epsilon$。沿 [M50 的离散插值与换元](../../x/kg/research-minimum.md)，原先使用 $D$ 的地方都只需要这一个标量和。具体地，$m_k\ll k^2$，$|Q''(u)|\ll\log^2(u)/u$，积分误差也为 $O_\epsilon(H^\epsilon)$。令
$$
 R_0(z)=\sum_{k\ge1}m_k z^k/k!-e^z-c_0.
$$
同一换元 $z=E_1(t)$ 给某个 $c_0$ 使 $R_0(x)=O_\epsilon(e^{-(1-\epsilon)x})$ 对所有 $\epsilon>0$ 成立。于是
$$
 B(\zeta)=\sum_{k\ge0}R_0^{(k)}(0)\zeta^{-k-1}
         =\int_0^\infty R_0(x)e^{-\zeta x}\,dx
$$
两式各在 $|\zeta|>1$ 和 $\Re\zeta>-1$ 有效，并在交集粘合。唯一剩余奇点是 $-1$。

在 [M53](../../x/kg/research-escape.md) 的 $r+1$ 个标记下，标记和 $z_0$，$v=U(1-z_0)$，余下 $l\ge1$ 枚。令 $K_0(v-1)$ 为 PD$(0,1)$ 中大于 $1/(v-1)$ 的片数。直接在小圆 $|\zeta+1|=\xi$ 上取留数，
$$
 \begin{aligned}
 \sum_{l\ge1}(m_{l+r+1}-1)A_l(v)
 &=\frac1{2\pi i}\oint B(\zeta)\zeta^{r+2}
        \sum_{l\ge1}A_l(v)\zeta^{l-1}\,d\zeta\\
 &=\frac1{2\pi i}\oint B(\zeta)\zeta^{r+2}
       \mathbb E[(1+\zeta)^{K_0(v-1)}]\,d\zeta .
 \end{aligned} \tag{9}
$$
第一步由无穷远的 Laurent 系数将大圆缩到小圆。第二步用 [M50 阶乘矩](../M50/shadow.md)。$v\ge U/2$ 时模至多 $O_\xi((1+\xi)^r U^{-1+\xi})$，因 $\mathbb E\xi^{K_0(v-1)}\le(v-1)^{\xi-1}$。至此完全消去了固定 Laguerre 族的参数 $a$。常数可以依赖已固定的极限表。

## 窄处的标记与大层

每个 $h$ 先对 $N$ 取极限，有序标记和至多 $(M+1)/h<1/4$。按 M53 的标记筛界，普通参考与实际行的标记差为 $O(1/U)$ 乘标记测度。结合 (9) 与[本轮式 (3)–(4)](RESULTS.md)，同样得到 $|\Phi|\ll_s e^{-c_s X}$，$c_s>0$。坐标排序在有限整数上先做，平方自由行上因子互异。对每一固定参数的实区间，筛与参考只用先固定小盒再细分的估计。

这里单独给大层尾界，免用逐盒容量。设 $r=\lfloor k/4\rfloor$，$k>M$。一行中最小 $r$ 枚的和至多 $1/4$。不再要求它们是最小的，对所有满足此和界的无序标记积分，得到
$$
 C_k(U)\ll U X^r/r!,\qquad
 \sum_{k>M} k2^k C_k(U)\ll
 U\sum_{r\ge64X-1}(r+1)(16X)^r/r!\ll e^{-c X}.
$$
因为 $1+64\log(e/4)<0$。参考侧 $m_k\ll k^2$，直接用 $A_k(U)\le X^{k-1}/(k-1)!$。对每个固定 $U$，$k<U$ 使求和有限。

## 把标量误差从次幂压回可求和

最小坐标落在 $J$ 的净质量恰为 $E(2h)-E(h)$。这是所有层合并后的一项。素数补数落在区间外，第二层不能在 $J$ 内贡献正秩。因此
$$
 |S|\cdot |E(2h)-E(h)|
 \le O_s(e^{-c_s X})+\sqrt M\,e^{-\beta_s X}\,O(U^{3/5}) .
$$
这里 (R) 只用了一次，$S\to1$。因 $X\asymp h$，右侧对 $h$ 指数下降。另一方面 $E(h)\to0$。取 $Q(u)-\alpha u$ 在 $|u-h|\le h^{1/4}$ 内的对称整数平均，绝对值由 (E) 控制为 $O_\epsilon(h^{-1/4+\epsilon})$，与中心值之差由二阶导数控制为 $O(h^{-1/2}\log^2 h)$。沿 $h,2h,4h,\ldots$ 相加即得 $E(h)=O(e^{-c' h})$。所以 $\sum_{u\ge3}|Q(u)-\alpha u|<\infty$。代入 [M50 的零增长率结论](../../x/kg/research-minimum.md) 得奇偶倍率。任意子列的对角极限都满足该式，输出成立。

## 核对 [A] 给出的标记出口

[Hughes 定理 12](https://arxiv.org/pdf/2612.15815#page=5) 在固定非零移位下对余因子求绝对值之和，允许乘有界余因子权。[Lü–Wang–Wu 备注 3](https://arxiv.org/pdf/2610.20242#page=3) 讲到与主尺度同阶的移位，带 Dirichlet $L$ 函数的 Quasi-RH 假设，细节留待补足。若行先除去一串标记，$W_h$ 可以直接读商。要得到 (R) 还要从带标记的商走回同一 $N$ 的零标记行，并与 $m_{N,k}$ 校准值比较。

[灵感] 下一次只迁移 $W_h$ 一个有界函数。对 $W_h$ 的余因子版本与零标记版本做差，先保留每层参考项。测它们在奇偶世界和固定 $a$ 世界中能否给出不同的有符号偏差。

## 进一步放宽 (E) 到固定幂次

[推过] 上述路线还有余量。把 (E) 换成 $\mathcal E(H)=O(H^\sigma)$，把 (R) 的右侧换成 $O(U^\beta)$。以下同一行的参数可以配套使用
$$
 0<s\le1/4,\quad
 0<\sigma<\delta_s=1-\frac1{1+s}-(1-2s)s
             =\frac{s^2(1+2s)}{1+s},\qquad \beta<\beta_s.
$$

| $s$ | 可取的 $\sigma$ | 可取的 $\beta$ |
|---|---:|---:|
| $1/512$ | $2^{-20}$ | $3/5$ |
| $1/16$ | $1/256$ | $1/2$ |
| $1/4$ | $1/14$ | $27/100$ |

这次 $B$ 的可能奇点集中在 $|\zeta|\le1,\ \Re\zeta\le-1+\sigma$。因为积分误差 $O(H^\sigma)$ 经 M50 换元给 $R_0(x)=O(e^{(-1+\sigma)x})$。取 $\epsilon>0$ 充分小，用 $|\zeta|\le1+\epsilon,\ \Re\zeta\le-1+\sigma+\epsilon$ 的边界替换 (9) 的小圆。整个轮廓上
$$
 |1+\zeta|^2\le2\sigma+4\epsilon+\epsilon^2<1.
$$
若过早在指数内取绝对值，会把 $\sigma$ 放大到 $\sqrt{2\sigma}$。保留复相位，令 $P_\zeta(t)=\mathbb E[(1+\zeta)^{K_0(t)}]$。由 M50 的阶乘矩递推有
$$
 |P_\zeta(t)|\le1,\quad tP'_\zeta(t)=\zeta P_\zeta(t-1)\quad(t>1).
$$
这属于 [Hildebrand–Tenenbaum 式 (1.1)](https://tenenb.perso.math.cnrs.fr/PPP/Diff-diff_eqns.pdf#page=1) 的方程族。由导数界，$t\ge3$ 时 $|P_\zeta(t-1)-P_\zeta(t)|\ll 1/t$。将
$$
 (t^{-\zeta}P_\zeta(t))'=
 \zeta t^{-\zeta-1}\big(P_\zeta(t-1)-P_\zeta(t)\big)
$$
从 3 积分到 $t$，用 $(t/u)^{\Re\zeta}\le(t/u)^{-1+\sigma+\epsilon}$，得一致界 $O_{\sigma,\epsilon}(t^{-1+\sigma+\epsilon})$ 对 $P_\zeta(t)$ 成立。于是 (9) 至多 $O((1+\epsilon)^r U^{-1+\sigma+\epsilon})$。代入 (4) 的计算，指数变为 $-\delta_s+\sigma+\epsilon(1+1/(1+s))<0$。其余步骤相同，对称整数平均只需 $\sigma<1/4$。最后仍回到可求和误差，故取奇偶倍率的结论不变。

[重放](probe.py) 生成三套参数的精确余量和 $W_h$。由于参考对称，积分时可用 $\sum t_i=1$ 消去最后一个分母。独立取 $k-1$ 枚对数均匀坐标，最后一枚为补足到 1 的余量并保留相同门槛，乘 $X^{k-1}/(k-1)!$ 就给 $\nu_k$ 积分。程序用这项恒等式给出参考采样入口。`Probe.integral_row(N, primes)` 对已分解的平方自由补数按整数幂比较两个端点，按计数相减查 `prefix` 表。取 `--inv 16` 得到条件树使用的 $s=1/16$。`probe.json` 的抽样只检查普通参考侧。
