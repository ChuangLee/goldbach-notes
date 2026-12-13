# X19 · 端点与层数的两个估计

[B] [推过 · 待复核]。符号见[主稿](research-even.md)。建议分别核查 C 的移动折点和 T 的三种支撑计数。两者只复用 X18 的普通 BV、整数二次矩和除数区间计数，不用 SHmid、SHcorner 的结论。

$$
 \begin{aligned}
 & A_*=\sum_{p\in I}\log p\,\mu^2(n)B(n)=(1+o(1))SX, \tag{C}\\
 & \frac1{SX}\sum_{\substack{p\in I,\ n\ {\rm sf}\\
       \omega(n)\ge K,\ 2\mid\omega(n)}}\log p\,|B(n)|\ \ll 2^{-K/100}\qquad(K\ge4). \tag{T}
 \end{aligned}
$$

T 对 $K$ 一致。下面保留一个额外收获。在 T 左边再限 $P^-(n)\le N^\delta$，右边可多乘 $\delta^{1/200}$，$0<\delta<1$。

### 共用的三个部件

1. **两个线性式**。按 $e^j<P\le e^{j+1}$ 剥出最大素因子 $P$，$j\ge1$ 为整数，写 $n=Pqu$，$q=1$ 或另一个素因子，$U=N/(qe^j)$，$u\asymp U$。记 $W(a)=a/\varphi(a)$。对固定 $q,u$，原行有 $(N,qu)=1$。使 $P,N-quP$ 同为素数、$N-quP\in I$ 的 $P$ 个数
$$
 \ll S W(u)\, e^j/j^2 . \tag{1}
$$
用 [Brun 上界筛](https://ford126.web.illinois.edu/sieve2023.pdf) 至 $e^{j/100}$。奇素数通常去两类，在 $Nqu$ 上只去一类。$W(q)\le2,W(N)\ll S$。具体分组、模数及舍入见 [X18 M4](research-middle.md)，固定的有界 $j$ 调整常数。

2. **整数二次矩**。设 $h\ge1$，在 $\log b$ 上的光滑权 $f$ 支撑长 $O(h)$，$b\le D$，$|f^{(i)}|\ll a h^{-i}$，$0\le i\le2$。允许在有界区间平移或反转，取共同外包 $D$。当 $D^2/U\ll e^{-h}$，
$$
 U^{-1}\sum_{u\asymp U}\sup_s
 \left|\sum_{b\mid u}\mu(b) f(\pm\log b+s)\right|^2\ll a^2/h. \tag{2}
$$
$s$ 在一个长度有界的固定区间，中心可随档变化。固定 $s$ 展开平方，舍入 $O(a^2D^2/U)$。主项用 $(b,c)=\sum_{l\mid b,c}\varphi(l)$ 对角化，为
$$
 \sum_{l\ {\rm sf}}\frac{\varphi(l)}{l^2}
 \left|\sum_{(m,l)=1}\frac{\mu(m)}m F(\log l+\log m)\right|^2
$$
的常数倍，$F$ 是平移反转后的权。由素数定理与剔去 $l$ 的素因子，$\sum_{m\le x,(m,l)=1}\mu(m)/m\ll C(l)(1+\log x)^{-4}$，其中 $C(l)=\prod_{p\mid l}(1+C_0/\sqrt p)$。若 $w$ 是对数支撑左端，分部求和给内和 $\ll (a/h) C(l)(1+(w-\log l)_+)^{-2}$。每单位对数段 $\sum C(l)^2/l\ll1$，故得 (2)。平移导数也可同样估计，一维 $\sup |g|^2\ll\int(|g|^2+|g'|^2)$ 消去平移。详见 [X18 M2 第一式](research-middle.md)及[光滑筛权的矩](https://arxiv.org/abs/1606.06781)。

还需一个粗版本。若支撑长 $O(h)$，$f$ 连续分段光滑、$|f|+\operatorname{Var}f\ll h$，弱导数的上确界和总变差 $O(1)$，$D^2\ll U$，则 (2) 右边可换成 $O(h^3)$。在刚才的分部求和中将导数积分换成总变差，内和的 $a/h$ 换为 $O(h)$，平方后付 $O(h)$ 个单位段。对平移导数也这样做，允许跳跃。特别是 $h=1$ 时连续折点代价有界。

3. **支撑质量**。令 $r=L/2-j$，$T_0=\max(1,r/h)$。设 $\log U\gg L$，平方自由的 $u\asymp U$ 无素因子小于 $e^{a/8}$，$1\le a\le h$。要求 $P^+(u)\le e^{j+1}$，且有因子 $b\mid u$ 满足 $|\log b-r|\le8h,\ \log(u/b)\ge L/4$。若还要求 $\omega(u)\ge K-2$，则 $M=U^{-1}\sum W(u)^2$ 同时满足
$$
 M\ll a^{-1}\min\left\{(h/a) T_0^{-3/50},\
 e^{-c L/j},\ (L/a)2^{-K}\right\}. \tag{3}
$$
$a$ 在本稿最多是 $O(L)$。前两界复用 [X18 M3](research-middle.md) 的计数，第三界和前两界共用下面的正权平均。对平方自由支撑、非负积性、素数值一致有界的 $g$，有 $\sum_{n\le V}g(n)\ll V(\log V)^{-1}\prod_{p\le V}(1+g(p)/p)$。可先用 $\log n=\sum_{p\mid n}\log p$ 和 Chebyshev 界估 $\sum g(n)\log n$，$n\le\sqrt V$ 另付 $\sqrt V\sum g(n)/n$。

- 第一界对应[除数落入短区间](https://arxiv.org/abs/0905.0163)。$r<32h$ 用粗数基线。其余情形按 $(e^h,e^{r/4}]$ 内的因子数 $J$ 是否超过 $1.5\log T_0$ 分。多者乘 $1.5^J$，少者枚举 $u=bc$ 并乘 $0.75^J$，两边各得 $T_0^{-1/4}$。按 $O(h)$ 个单位段枚举 $\log b$。除去所乘权后两个指数分别为 $1/2-1.5\log(1.5)$ 与 $-1/2-1.5\log(0.75)$，都小于 $-3/50$。
- 第二界用 $u^{1/(j+1)}$，只准素因子 $\le e^{j+1}$，乘积只多常数。再除以 $U^{1/(j+1)}$。
- 第三界乘 $2^{\omega(u)}$，对 $p\ge e^{a/8}$ 用 $2W(p)^2=2+O(1/p)$，故平均 $\ll L^{-1}(L/a)^2$。除以 $2^{K-2}$ 即得。$W^2$ 在三个乘积中都只改变绝对常数。

### C　只在很窄的一段碰平方根

令 $H=A\log L$，$A$ 是充分大的固定数。取 $\chi(t)$ 在 $t\le1$ 为零，$t\ge2$ 为一，中间光滑。$t=\log(\sqrt N/d)$，$\ell=\log(N/n)$。普通部分取权 $(t-\ell/2)\chi((t-\ell/2)/H)$。[X18 普通侧](research-short.md) 的 BV 论证适用。开关随素数位置移动，支撑仍在 $d\le\sqrt N e^{-H}$。分部求和所需的权及变差为 $O(L)$。主项中平移开关只改动远处过渡段，由 X18 的级数部分和界一致吸收。具体地，$\mu^2$ 开平方因子到 $L^{40}$，模数 $[d,r_0^2]\le\sqrt N L^{80-A}$，选 $A$ 覆盖[最大端点 BV](https://arxiv.org/pdf/math/0412220#page=13) 所需的对数损失。主项级数 $\prod_{l\nmid N,\ l\ {\rm prime}}(1-1/(l(l-1))-l^{-1-s})$ 在零点的值为零、导数为 $S$。故普通部分为 $SX+o(X)$。

余项为 $(t-\ell/2)_+(1-\chi((t-\ell/2)/H))$。若 $P\le e^{16H}$，平方自由光滑整数计数由上述指数权给 $\ll N\exp(-cL/H)$。每行绝对代价 $\ll L^2\tau(n)$，用 $\sum_{n\le N}\tau(n)^2\ll NL^3$ 即可。

其余令 $q=1$，$u=n/P$。$P\mid d$ 时写 $d=Pb$，$P\nmid d$ 时写 $d=u/b$。设 $w=\log(\sqrt{u/P}/b)$，这两项的 $t-\ell/2$ 分别为 $w,-w$，符号为 $-\mu(b),\mu(u)\mu(b)$。两项余权恰为 $(\pm w)_+ (1-\chi(\pm w/H))$。

此时 $w=r-\log b+(\log(u/U)-(\log P-j))/2$。平移有界，$|\log b-r|\le 2H+2$，$D=\exp(r+2H+2)$ 给 $D^2/U\ll e^{4H-j}$，$j\ge16H-1$。有项时 $\log U\ge L/3,\ \log(u/b)\ge L/4$。故用 (2) 粗版本 $h=H$，以及 (3) 前两项的几何平均 $a=1$。对 $u$ 作 Cauchy，先用 (1) 计 $P$，乘回 $\log p$，每档代价
$$
 \ll S N L\, j^{-2} H^{7/4} T_0^{-3/200}e^{-c'L/j}.
$$
通用求和式为
$$
 \sum_{1\le j\le L/2+8h}j^{-2}
 T_0^{-3/200}e^{-c'L/j}\ll L^{-1}(h/L)^{3/200},
 \qquad 1\le h\le L . \tag{4}
$$
$j\le L/4$ 提出 $(h/L)^{3/200}$，剩下由指数截断。其余用 $j^{-2}\ll L^{-2}$，对 $r$ 的可积幂求和。C 的余项相对代价 $\ll H^{7/4}(H/L)^{3/200}=o(1)$。

### T　大素因子自动留下二次矩空间

用[主稿 (D)](research-even.md)写 $n=Pv$，$k\ge4$ 为偶数。只关心 $P<\sqrt n$，此时 $j<L/2$。令 $t=\log(\sqrt{v/P}/b)$，$b\mid v$。把 $t_+$ 展成一个连续折点 $t_+(1-\chi(t))$ 和 $h=1,2,4,\ldots$ 的光滑块 $f_h(t)=t(\chi(t/h)-\chi(t/(2h)))$。每块支撑在 $h\le t\le4h$，取 $h\le L$ 足够。

若 $P^-(v)\le e^{h/8}$，取 $q=P^-(v),a=\log q$，否则 $q=1,a=h$。写 $v=qu$。第一种情况将含 $q$ 和不含 $q$ 的项配对，所得权 $f_h(t)-f_h(t-\log q)$ 的 $i$ 阶导数 $\ll_i a h^{-i}$。第二种情况直接用 $f_h$。此处 $t$ 仍按 $v$ 计算，配对后的 $b\mid u$。剩下的连续折点用 $q=a=h=1$ 单独处理。

- 在 $q>1$ 时 $q\le n^{1/4}$。始终 $t=r-\log b+(\log(u/U)-(\log P-j))/2$，平移非正且有界。故光滑块 $D=e^{r-h}$，$D^2/U=q e^{-j-2h}\ll e^{-h}$。折点 $D=e^r$ 也有 $D^2\le U$。用 (2) 得均方 $\ll a^2/h$。这里允许 $P$ 本身很小。
- 支撑满足 $|\log b-r|\le8h$，$\log U\gg L$。对光滑块 $u/b\ge \sqrt n\,e^h/q$，用 $q\le e^{h/8}$ 便有 $\log(u/b)\ge L/4$。折点 $q=1$ 时 $u/b\ge\sqrt n$。$u$ 的因子数至少 $K-2$，且 $P^+(u)\le e^{j+1}$。对 (3) 取三种上界的加权几何平均，幂依次为 $1/2,12/25,1/50$。

对 $u$ 作 Cauchy，乘 (1) 与 $\log p$。每个 $q,j,h$ 的费用
$$
 \ll\frac{S N L}{q j^2}
 (a/h)^{6/25}(L/h)^{1/100}\,
 T_0^{-3/200} e^{-c''L/j}\, 2^{-K/100}. \tag{5}
$$
先按 (4) 对 $j$ 求和，$3/200-1/100=1/200$。再用
$\sum_{q\le e^{h/8},\ q\ {\rm prime}}q^{-1}(\log q/h)^{6/25}\ll1$，$q=1$ 另计。最后的 $(h/L)^{1/200}$ 可按倍增尺度求和，得 T。若还限 $P^-(n)\le N^\delta$，素数 $q$ 的和多得 $\min(1,\delta L/h)^{6/25}$，$q=1$ 档要求 $h<8\delta L$。折点有项时 $\delta L\ge\log 3$。分 $h\le 8\delta L$ 和更大两段求和得额外因子 $\delta^{1/200}$。

**复核入口**。用 `python3 x/rev/gen/X19/layers.py` 检查形式标签上的对折、梯形、指数与常数。优先挑错点为 (2) 的移动折点、(3) 的加权支撑和 (5) 对小 $P$ 的一致性。
