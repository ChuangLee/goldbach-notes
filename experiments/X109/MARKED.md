# X109 · 已标记小因子层的主项与漏层

[B] [推过，Dirichlet GRH 加独立的反射标记假设]。取 $L=\log N,\ H=\log L,\ z=N^\beta,\ 1/3<\beta<1/2$，$I=[1/3,2/3]$，$m=N-p$。记 $\omega_z$ 为不超过 $z$ 的不同素因子数。以
$$
 \mathfrak S_N=2\prod_{\ell>2}(1-(\ell-1)^{-2})
                      \prod_{2<\ell\mid N}\frac{\ell-1}{\ell-2},
 \qquad G_N=|I|\mathfrak S_N N/L^2
$$
为中心哥德巴赫参考数。只取固定整数 $j\ge1$，先送 $N$ 趋于无穷。

## 1　经济的条件与结论

取 $w=\exp(H^2)$，$W(n)=\prod_{\ell\le w}\frac{\ell}{\ell-1}1_{\ell\nmid n}$。照 [Hughes §2](https://arxiv.org/pdf/2612.15815#page=7) 取 $c\ge2,\ 0<\vartheta<1/2,\ 0<\kappa<\min(\vartheta,(1-2\vartheta)/3)$。小带 $P_i=(e^{u_i},e^{cu_i}]$ 只含素数，$u_1=L^\kappa,\ u_{i+1}=8cu_i,\ cu_i\le L^\vartheta$。记 $\varpi(m)$ 为被 $m$ 命中的不同小带数，$\gamma=(\vartheta-\kappa)\log c/\log(8c)$。

只额外索取以下输入。**某个固定 $K$**，每个 $K$ 元小带集 $T$，令 $\mathcal A_T$ 为每带各取一枚素数的乘积集，要求
$$
 \sum_h\left|\sum_{\substack{a\in\mathcal A_T\\ah\in NI}}
       (\Lambda-W)(N-ah)\right|\ll N L^{-2}.                             \tag{R}
$$
把绝对值平均进一步换成下文指定的一个余因子权，也足够。则
$$
 \#\{p\in NI:\omega_z(N-p)=j,\ \varpi(N-p)\ge K\}
  =G_N\frac{H^j}{j!}\big(C_\beta B_{j,K}(\gamma)+o(1)\big),
\quad C_\beta=1+\log\frac{1-\beta}{\beta},
\quad B_{j,K}(\gamma)=\Pr\{\mathrm{Bin}(j,\gamma)\ge K\}.                   \tag{1}
$$
$j<K$ 时左边恒零。若改用 $K$ 个互不交叠的大带，每带由若干小带组成，要求各命中至少一次，其倒数质量为 $\gamma_iH+o(H)$，就把 $B$ 换成
$\sum_{S\subseteq[K]}(-1)^{|S|}(1-\sum_{i\in S}\gamma_i)^j$。
若能在整段 $a\le\log\log q/H\le b$ 上取一个标记，$0<a<b<1/2$，才直接给题设的 $1-(1-b+a)^j$。固定 Hughes 带组在该段内的倒数质量折扣为 $\log c/\log(8c)$。若 (R) 只在某一固定带组上成立，就沿用其实际质量。

**复用。** 按 [Hughes 引理 14](https://arxiv.org/pdf/2612.15815#page=7) 取首先命中的 $K$ 个小带，给余因子 $h$ 权
$$
 1_{\omega_z(h)=j-K}
 \prod_{i\in T}\frac1{1+\omega_{P_i}(h)}
 \prod_{i<\max T,\ i\notin T}1_{\omega_{P_i}(h)=0}.
$$
同一行的标记选择总权恰为一。只要标中素数不再整除 h，部分 $\omega$ 就减去 $K$。平方例外由 $N L^{O(K)}\sum_{q>e^{L^\kappa}}q^{-2}$ 消掉。大带全命中时每个大带只需相应的倒数重数，枚举每带选中哪个小带。合计 $O(H^K)$ 个 (R)，误差 $o(N/L)$。去掉素数幂并把 $\log p$ 换成 $L$ 即可。

**漏标部分的真行。** 即使未得单标记估计，(R) 仍给
$$
 \limsup_{2\mid N}\left|
 \frac{\#\{p\in NI:\omega_z(N-p)=j\}}{G_N C_\beta H^j/j!}-1
 \right| \ \ll\ 1-B_{j,K}(\gamma).
$$
右侧常数可独立于 $j$。对固定 $K,\gamma$，随 $j$ 增长是 $O_{K,\gamma}(j^{K-1}(1-\gamma)^{j-K+1})$。此处没有把固定 j 的渐近外推到任意 $j=j(N)$。

## 2　模型主项为何为这个常数

分解 $m=dh$，d 为全部 $\le z$ 的素数幂之积，$P^-(h)>z$。先限 $d\le N^\tau$，$\tau>0$ 充分小。令 $t=\log d/L$，$h$ 只可能是一枚素数或两枚素数的积。对 $\Lambda$ 的模型 $W(N-dh)$，两类计数合为
$$
 \frac{|I|N}{dL}\,S_w(d)\left(
 \frac1{1-t}+\int_\beta^{(1-t)/2}\frac{dv}{v(1-t-v)}+o(1)\right).             \tag{2}
$$
先取 $\tau<1-2\beta$。积分以较小的大素数为变量，等根或根号边缘误差可丢。若 $(d,N,\prod_{\ell\le w}\ell)>1$，$S_w(d)=0$。其余
$$
 S_w(d)=\prod_{\ell\le w,\ell\mid Nd}\frac{\ell}{\ell-1}
          \prod_{\ell\le w,\ell\nmid Nd}\frac{\ell(\ell-2)}{(\ell-1)^2}.
$$
式 (2) 只需对最后一枚大素数用进程素数定理。小筛取相邻的 $O_A(H)$ 阶容斥，模数和项数 $N^{o(1)}$，余项按 $(O(\log H))^k/k!$ 界。末素数至少 $N^\beta$，GRH 足够。大素数都超过 w，每个 $\ell\nmid Nd$ 在 $\ell-1$ 个单位中排除一类。令 $\tau\downarrow0$，括号趋 $C_\beta$。

$S_w(1)=\mathfrak S_N(1+o(1))$ 一致于偶数 N。按 d 的每个不同素数 q 求和，含所有幂的倒数质量为 $1/q+O(1/q^2)$，因局部修正至多 $(q-1)/(q-2)$，2 已排除。禁用 $q\mid N$ 的总损失 $O(\log H)=o(H)$。全体可用小素数质量 $H+o(H)$，小带并为 $\gamma H+o(H)$，单个小带 $O_c(1)$。固定 j 可先放回抽样，再除 $j!$，同素或两素同带只损 $O_{j,c}(H^{j-1})$。这给 (1) 的概率项。

**大 d 尾及漏层上界。** 若 $d>N^\tau$，有 $q^e\Vert m$、$q\le z$、$q^e>N^{\tau/j}$。$e\ge2$ 按倍数计有幂节省。$e=1$ 写 $m=qr$，固定 r，$q\asymp N/r$。对真行用[两线性式上界筛](https://ford126.web.illinois.edu/sieve2023.pdf#page=18)于 $q,N-rq$，对模型用同一小筛及 q 素数定理，得到按 $\log p$ 加权或按 W 的总量至多
$$
 \ll_{\tau,j} \frac{\mathfrak S_N N}{rL}
       \prod_{\ell\mid r,\ell>2}(1+1/(\ell-2)).
$$
r 有 $j-1$ 种小素数，大素数至多两枚且倒数和有界，故总计 $O_{\tau,j}(\mathfrak S_N N H^{j-1}/L)$。倒数质量中撤掉 $d\le N^\tau$ 也只损同阶。估漏层时单独固定 $\tau=.05$，对小 d 的 h 筛 $h(N-dh)$ 至一个足够小的固定幂，用 $P^-(h)>z$ 得同式以 d 代 r，常数独立于 j。再限定少于 K 个小带求和，给 §1 的上界。

## 3　反面检验

[推过] 取 $Z=\exp(\sqrt L),\ Y=N^{1/H^2}$，$J=(Y,Y^3]$ 内的素数。记 $r(m)=\omega_Z(m)$，$\pi_0=\prod_{q\in J}(1-1/q)\sim 1/3$，定义
$$
 g(m)=\frac{1_{\omega_J(m)=0}-\pi_0}{1-\pi_0},\qquad
 A_\pm(m)=W(N-m)\left(1\pm\lambda(m)1_{r(m)<K}g(m)\right).
$$
两行非负，高度不超过模型的二倍。正号行无素数，负号行素数加倍。所有命中至少 K 个小带的原件均逐行等于 W，所以可让任意余因子权通过。

* 对任意固定 $\epsilon,A>0$，在 $d\le N^{1-\epsilon}$，普通除数读数之差逐模为 $O_{\epsilon,A}((N/d)L^{-A})$。再乘 $\mu(m)$ 或 $\lambda(m)$ 时，对所有不含 J 中素因子的 d 也成立，特别对全部 $d\le Y$。区间可任取 $NI$ 的子区间。
* 在 $m=dv$ 上将 $r<K$ 写成指定少于 K 枚新增素数并排除其余。与 W、J 的局部限制一起用 [Aquila 引理 7.1](https://hexagonmath.org/pdf/2612.00985v1#page=21) 的截断容斥。深度 $O_A(H)$，项数和模数 $N^{o(1)}$，首个略去项由阶乘界任意省对数。普通差保留 $\lambda(dv)$，进程内的 Liouville 和由 GRH 省幂。乘 $\lambda$ 后只余普通计数，J 与其余条件互素，局部均值由 g 精确消掉。乘 $\mu$ 时另有 $\mu^2(dv)$，平方因子展开截到 $L^{O_A(1)}$，若 d 不是平方自由左侧已为零。另需 $(v,d)=1$ 的筛除，删 $d$ 中超过 $L^{O_A(1)}$ 的素数按倒数和可忽略。
* 对 $|s|=\rho\le1$，记 $\Omega_z$ 计入小素因子的重数。两行在 $s^{\omega_z}$ 或 $s^{\Omega_z}$ 的生成函数上，差至多 $NL^{-1+\rho/2+o(1)}$。在 $r<K$ 用 $H^{K-1-r}$ 作上界，$W\ll H^2$。非负乘法权 $F=\rho^{\omega_z}H^{-r}$ 的素数倒数和至多 $\rho H/2+O(1)$。用 $\log m=\sum_{q^e\Vert m}e\log q$、先对素数幂求和，得 $\sum_{m\in NI}F(m)\ll(N/L)\exp(\sum_{q\le N}F(q)/q)$。对 $\Omega_z$ 一样。故绝对误差即使达到 [Hughes 定理 7](https://arxiv.org/pdf/2612.15815#page=3) 的正半径尺度也未必分开两世界。

而在 $\omega_z=j$ 上，用 $L G_N H^j/j!$ 归一，$A_\pm$ 相对 W 的改变量为
$$
 \pm(-1)^j\left(\log\frac{1-\beta}{\beta}-1\right)
       \Pr\{\mathrm{Bin}(j,1/2)<K\}+o(1).
$$
确实 J 的素数倒数质量为 $O(1)$，重幂也只损一次 H，主项上 $g=1$。式 (2) 的单素和双素分别带相反的 Liouville 符号。若只看至少一枚落在完整 $[a,b]\subset(0,1/2)$，把概率换成 j 次独立抽样中“落在前半区不足 K 枚、且至少一次落在 $[a,b]$”的联合概率。$K\ge2$ 时严格为正。因 $\beta>1/3$，前面的两项不相消。此例针对既定 $K$，并不同时满足任取 $K=1$ 的标记估计。

## 4　已有之处与未证输入

[R19](../../x/il/R19.il) 记录任意余因子权的消去，[R22](../../x/il/R22.il) 记录漏标份额的启发。直接外文前例是 [Hughes 定理 12](https://arxiv.org/pdf/2612.15815#page=5)、[引理 14](https://arxiv.org/pdf/2612.15815#page=7) 及[推论 11 的证明](https://arxiv.org/pdf/2612.15815#page=18)。最后一处已把有标记的 $\Omega(p+2)=k$ 系数逐项提取。其未标记也能处理的全层渐近要求 $(k-1)/H$ 落在 $(0,3)$ 的紧子集。其[备注 44](https://arxiv.org/pdf/2612.15815#page=44) 明列不覆盖增长的平移，定理 36 只移动带起点。[Lü–Wang–Wu 备注 3](https://arxiv.org/pdf/2610.20242#page=3) 留下同阶平移的推广。对 $N-ah$ 的反向斜率和任意余因子权仍须独立的 (R)。[Aquila 定理 B](https://hexagonmath.org/pdf/2611.00959v1#page=30) 明列 RE 输入，给特定带中 $N=p+ah$ 且 h 为素数。[Ford 定理 1、2](https://www.ford126.web.illinois.edu/wwwpapers/Kubiliusshift.pdf#page=3) 的固定平移 Poisson 逼近，在 $z=N^\beta$ 时其 $u=\log N/\log z$ 固定，不能判定本题小概率层。

反例的根在 [Aquila §6 末、§7](https://hexagonmath.org/pdf/2612.00985v1#page=21) 的无标记符号扰动和 [定理 B](https://hexagonmath.org/pdf/2612.00985v1#page=3) 的有帽模型。[Hughes 命题 4](https://arxiv.org/pdf/2612.15815#page=2) 还给固定平移、任意有界乘法函数上的 $x\log\log x/\log x$ 下界。这里把少于 K 标记的缺口、额外一段的中心化、部分筛后固定 j 的差额放在一起。以上反面均为允许权模型，没有改写真实素数的取值。
