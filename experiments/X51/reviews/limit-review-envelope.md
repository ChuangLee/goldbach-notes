# [B] X51 · 一条整函数给出整个 Airy 过渡、最优原子及精确尾部

[推过] 本稿接 [limit-review.md](limit-review.md)。主机提出的 Airy 测度极限还能全部压到同一条有界实整函数。下文的公式同时给出左右平台交点、右侧每个 $t$ 的唯一解和所有最优原子的尾。第 8 节独立说明整数实验。参数归一化与前稿一致。

## 1　定理

定义自反 Airy 变换
$$
 (\mathcal A g)(d)=\int_\mathbb R \operatorname{Ai}(y+d)g(y)\,dy,
 \qquad
 \mathcal B=\big\{g\in L^\infty(\mathbb R,\mathbb R):
       \operatorname{supp}(\mathcal A g)\subset[0,\infty)\big\}.
$$
变换通过 Schwartz 对偶解释。$\mathcal B$ 中每个元素都有唯一实整函数代表。前稿定义的 $F(t)$ 是下列测度问题的值，
$$
 \min\|\mu\|_{\mathrm{TV}},\qquad
 \int_{[0,\infty)}\operatorname{Ai}(u-x)\,d\mu(x)=\operatorname{Ai}(u)
      \quad(u\ge t).
$$

**结论。** 存在唯一 $h\in\mathcal B$，满足 $\|h\|_\infty=1$ 且对所有 $t>\beta$，
$$
 F(t)=h(t).
$$
这里 $\{F=1\}=(-\infty,\beta]$。更精确地，

1. $F(t)=\max_{g\in\mathcal B,\,\|g\|_\infty\le1}|g(t)|$。当 $t>\beta$，指定正号后极值函数唯一，且不依赖 $t$。
2. $h'$ 的所有复零点都是实单根，恰为
   $$
    \beta=a_0>a_1>a_2>\cdots\to-\infty,\qquad h(a_j)=(-1)^j .
   $$
   $h''(\beta)<0$，故 $1-F(\beta+s)=|h''(\beta)|s^2/2+O(s^3)$ 对 $s\downarrow0$ 成立。注意本稿 $a_j$ 是新函数的极值点，和 $\operatorname{Ai}$ 的零点分别记。
3. 对每个 $g\in\mathcal B$，有精确插值
   $$
   \boxed{\displaystyle
    \frac{g(z)}{h'(z)}
        =\sum_{j\ge0}\frac{g(a_j)}{(z-a_j)h''(a_j)}.} \tag{1}
   $$
   级数在避开节点的紧集上绝对一致收敛。
4. 对每个 $t$，最优测度唯一。$t\le\beta$ 时为 $\delta_0$。$t>\beta$ 时为
   $$
   \boxed{\displaystyle
   \mu_t=\sum_{j\ge0}\frac{h'(t)}{(t-a_j)h''(a_j)}\,\delta_{t-a_j}.} \tag{2}
   $$
   每项非零，符号依次为 $+,-,+,\ldots$。对每个固定 $t>\beta$，
   $$
   |\mu_t|([X,\infty))\sim\frac{2}{\pi}|h'(t)|X^{-1/2}. \tag{3}
   $$
   所以非负阶 $p$ 的绝对矩有限当且仅当 $p<1/2$。
5. $h$ 的零点也全为实单根，每两个相邻 $a_j$ 之间恰有一个，其余无根。$h$ 是 Laguerre–Pólya 类整函数。负轴到 $-X$ 为止的根数和极值点个数均渐近于 $2X^{3/2}/(3\pi)$。按 Vinberg 的临界值分类，这是临界值向左无限交替为 $\pm1$、右端渐近值为 0 的函数，正实方向上的 $\log h(t)=-\tfrac23 t^{3/2}+O(1)$ 固定剩下的平移和伸缩。

## 2　有界谱类与前稿的测度对偶

$\mathcal A$ 是前稿 $V$ 与自变量反射的复合。因 Airy 的 Fourier 乘子为 $e^{i\xi^3/3}$，可知 $\mathcal A$ 在 $L^2$ 上自伴酉，在 Schwartz 空间及温和分布上均满足 $\mathcal A^2=I$。并有
$$
 \mathcal A(yg)=(\partial_d^2-d)\mathcal A g,\qquad
 \mathcal A g'=-\partial_d\mathcal A g . \tag{4}
$$
这些式子的符号由 $\operatorname{Ai}''(y+d)=(y+d)\operatorname{Ai}(y+d)$ 及分部积分直接确认。

### 2.1　局部积分表示

任意温和分布 $g$，只要 $\sigma=\mathcal A g$ 支于 $[0,\infty)$，就可取
$$
 g(z)=\langle \sigma(d),\ \rho(d)\operatorname{Ai}(z+d)\rangle, \tag{5}
$$
其中 $\rho$ 固定光滑，$d\le-1$ 时为 0，$d\ge-1/2$ 时为 1。右侧是整函数。对紧集中的 $z$，配对的第二项及任意阶 $z$ 导数在 Schwartz 空间一致有界，由前稿 (5) 的正平移轮廓可见。对实轴紧支撑光滑函数积分即可验证它代表原分布。

若 $g\in\mathcal B$，(5) 是对 $g$ 和 $L^1$ 核的配对。故单位球中的点值对 $L^\infty$ 弱星连续，单位球又弱星闭，点值上确界必取到。对正实 $y$，$g$ 及各阶导数均为 $O_{a,g,d}(e^{-ay})$，$a>0$ 任取。对实数 $y<0$，各阶导数至多多项式增长。确实，在前稿 (5) 的轮廓取 $a=(1+|y|)^{-1}$，振幅的 $d$ 方向受 $e^{-ad}$ 控制，虚方向受 $e^{-av^2}$ 控制，任一固定 Schwartz 半范数只损失 $(1+|y|)$ 的固定次幂。对复 $z$ 取 $a=(1+|z|)^{1/2}$，用
$$
 \operatorname{Re}\big((a+iv)^3/3-(a+iv)(z+d)\big)
 \le a^3/3+a|z|-ad-av^2/2+|\operatorname{Im}z|^2/(2a)
$$
得 $|g(z)|\ll_g\exp(C_g(1+|z|)^{3/2})$。因此阶数至多 $3/2$。

### 2.2　所有有界函数都可被同一测度精确插值

对任意 $g\in\mathcal B$，写 $f(x)=g(t-x)$，则 $Vf(u)=(\mathcal A g)(u-t)$ 的支撑在 $[t,\infty)$。若 $\mu$ 在 $t$ 可行，我们主张
$$
 g(t)=\int g(t-x)\,d\mu(x). \tag{6}
$$
关键在于允许测度没有高阶矩，而且两个谱支撑在 $t$ 处可以接触。

固定 $\eta>0$，取 $G_\epsilon=V(e^{-\epsilon x}f)$，这是 Schwartz 函数。由前稿 (6) 的热核，$G_\epsilon(u)=\langle Vf,W_\epsilon(u,\cdot)\rangle$。由于 $f$ 有界，前稿 (23) 可直接使用。对 $\sigma_\eta$ 取支于 $v\ge t-\eta/4$、在 $v\ge t-\eta/8$ 恒为一的光滑函数，则 $\sigma_\eta Vf=Vf$。用前稿 (24) 的高斯间隙估计，得
$$
 \int_{u\le t-\eta/2}|G_\epsilon(u)|\,du\ll_{\eta,t,g}e^{-c_\eta/\epsilon}.
$$
取光滑函数 $\chi$，在 $u\le t-\eta$ 为零，在 $u\ge t-\eta/2$ 为一，令
$$
 f_{\epsilon,\eta}=V^*(\chi G_\epsilon),\qquad
 g_{\epsilon,\eta}(y)=f_{\epsilon,\eta}(t-\eta-y).
$$
则 $g_{\epsilon,\eta}\in\mathcal B\cap\mathcal S$，并且
$$
 g_{\epsilon,\eta}(y)
  =e^{-\epsilon(t-\eta-y)}g(y+\eta)+O_{\eta,t,g}(e^{-c_\eta/\epsilon})
$$
在实轴上一致。它是 $\operatorname{Ai}(y+d),\ d\ge0$ 的可积系数叠加，故按原始约束满足 (6)。在 $y\le t$ 上先令 $\epsilon\downarrow0$ 再令 $\eta\downarrow0$，由支配收敛得 (6)。此外 $\limsup_{\epsilon\downarrow0}\|g_{\epsilon,\eta}\|_\infty\le\|g\|_\infty$。当 $y>t-\eta$，阻尼改为放大，此时用 $g$ 在正向的指数衰减即可。由此即使把类缩到 $\mathcal B\cap\mathcal S$，全实轴单位球的点评估上确界也不变。

### 2.3　半轴范数自动变成全轴范数

由 (6) 有 $|g(t)|\le F(t)\sup_{y\le t}|g(y)|$。反过来，前稿 (20) 的对偶在本坐标中取 $g(y)=\sum c_i\operatorname{Ai}(y+d_i)$，$d_i\ge0$，这些函数都在 $\mathcal B$。故
$$
 F(t)=\sup_{0\ne g\in\mathcal B}
        \frac{|g(t)|}{\sup_{y\le t}|g(y)|}. \tag{7}
$$
若 $t\ge\beta$，不可能存在 $s>t$ 使 $|g(s)|$ 超过 $y\le t$ 的上确界。否则在 $[t,s]$ 上新产生一个绝对值记录点 $r>t$，由 (7) 得 $F(r)=1$，矛盾。故 (7) 的分母就是全轴范数。$t<\beta$ 时取 $\beta$ 的极值函数向左平移 $\beta-t$，支撑条件仍保持，便在 $t$ 取到 1。结合第 2.1 节紧性，得到第 1 项的最大值公式。

## 3　两个除法所需的闭性

**导数增长。** 若 $g\in\mathcal B$，则 $|g'(y)|\ll_g1+|y|$。只需证 $y\le0$。设 $R=1+|y|$，在 (5) 求导后将 $\rho$ 换成 $\rho(d/R)$，称配对的第二项为 $\psi(d)=\rho(d/R)\operatorname{Ai}'(y+d)$。由 (4)、酉性和以 $1+(x-y)^2$ 加权的 Cauchy，
$$
 \|\mathcal A\psi\|_1
  \ll\|\psi\|_2+\|(\partial_d^2-d-y)\psi\|_2 .
$$
在 $-R\le d\le -y$ 上，$\operatorname{Ai}$ 有界，$|\operatorname{Ai}'(y+d)|\ll\sqrt R$。后者由 $\operatorname{Ai}''(s)=s\operatorname{Ai}(s)$ 和长度 $R^{-1/2}$ 的一阶差商即可。$d>-y$ 后各项指数衰减。故 $\|\psi\|_2\ll R$。第二项在没有切换导数时为 $\rho(d/R)\operatorname{Ai}(y+d)$；其余两项分别为 $O(R^{-1})\operatorname{Ai}''(y+d)$、$O(R^{-2})\operatorname{Ai}'(y+d)$，都只在切换区出现。因此第二个二范数为 $O(\sqrt R)$。对 $g$ 与该核配对得结论。

**除去零点。** 设 $g$ 是带支撑条件 $\operatorname{supp}(\mathcal A g)\subset[0,\infty)$ 的温和分布，取 (5) 的整函数代表。若 $g(z)=0$，则 $q(y)=g(y)/(y-z)$ 仍有同一谱支撑。此命题允许复系数，配对全部取双线性。

先取 $z$ 非实。令 $\phi$ 为支于 $(-\infty,0)$ 的光滑紧支撑函数，置
$$
 \psi=\mathcal A\big[(\mathcal A\phi)(y)/(y-z)\big]\in\mathcal S.
$$
由 (4)，$\psi''-(d+z)\psi=\phi$。在 $d\ge0$ 以及它左边一个小邻域上，$\psi$ 必为 $c(z)\operatorname{Ai}(d+z)$，因为与该解的 Wronskian 在正无穷为零。故
$$
 \langle\mathcal A(g/(y-z)),\phi\rangle
   =\langle\mathcal A g,\psi\rangle=c(z)g(z). \tag{8}
$$
这里的等式对所有非实 $z$ 成立，未用它是零点。若 $z$ 为实零点，令 $z+i\epsilon$ 代入 (8)。选定 $d_0\ge0$ 使 $\operatorname{Ai}(d_0+z)\ne0$，由 $\psi(d_0)$ 的定义积分，
$|c(z+i\epsilon)|\ll_{\phi,z}1+|\log\epsilon|$。右端因 $g(z+i\epsilon)=O(\epsilon)$ 趋零。左侧将 $g(y)$ 写成 $(y-z)q(y)$，因 $q$ 在实轴至多多项式增长且 $|(y-z)/(y-z-i\epsilon)|\le1$，由支配收敛得结论。

两条闭性合用，$g'$ 除掉任一非空有限串零点后的商都在有界谱类内，零点按重数计算。若商是复函数，其实部和虚部分别可用 (6)。

## 4　从一个参数恢复全部参数

固定一个 $t>\beta$，取任一最优 $\mu_t$ 和任一 $h\in\mathcal B$ 满足 $\|h\|_\infty=1$、$h(t)=F(t)>0$。将 $\mu_t$ 由 $x\mapsto y=t-x$ 推前，得 $\omega$，支于 $y\le t$。由 (6) 及 $\|\omega\|=F(t)$ 知
$$
 \omega\text{ 的支撑上有 }|h(y)|=1,\qquad
 d\omega(y)=h(y)\,d|\omega|(y).
$$
$h$ 整且正向趋零，非恒定。接触点只在 $y\le\beta$ 出现，且无有限聚点。故 $\omega$ 为离散测度。支撑不能有限，否则原始 Airy 测度约束是有限个整函数的等式，从半轴延拓到整个实轴，Airy 变换的可逆性迫 $\mu_t=\delta_0$，与 $F(t)<1$ 矛盾。记支撑为 $a_0>a_1>\cdots\to-\infty$，质量为 $w_j\ne0$。于是
$$
 g(t)=\sum_j w_jg(a_j)\quad(g\in\mathcal B),\qquad
 h'(a_j)=0,\qquad \operatorname{sgn}(w_j)=h(a_j). \tag{9}
$$

若 $h'(t)=0$，在 $h'$ 上除尽 $(y-t)^m$ 的重根，所得有界谱函数在全部 $a_j$ 为零、在 $t$ 非零，违背 (9)。所以 $h'(t)\ne0$。若 $h'$ 有任何别的零点 $z$，除去 $y-z$ 后同样在全部 $a_j$ 为零、在 $t$ 非零，仍矛盾。若 $a_j$ 为重零点，除去一重也产生相同矛盾。故 $h'$ 所有零点正是 $a_j$，全为实单根。取 $g(y)=h'(y)/(y-a_j)$ 于 (9)，即得
$$
 w_j=\frac{h'(t)}{(t-a_j)h''(a_j)} . \tag{10}
$$

现在取任意实 $s>\beta$、$s\ne t$ 及 $g\in\mathcal B$。因分子在 $s$ 处为零，
$$
 q(y)=\frac{g(y)-g(s)h'(y)/h'(s)}{y-s}
$$
由第 3 节在 $\mathcal B$ 中。将 $q$ 代入 (9)，消去 $g(t)$ 后得
$$
 g(s)=\frac{h'(s)}{h'(t)}
          \sum_j w_j\frac{t-a_j}{s-a_j}g(a_j). \tag{11}
$$
所有附加的倍率都为正，因为 $h'$ 在 $(\beta,\infty)$ 无零点。取 $g=h$，各项均非负，故 $h(s)$ 同时是单位球在 $s$ 的点评估上界和可达值。即 $F(s)=h(s)$ 对所有 $s>\beta$ 成立。由连续性 $h(\beta)=1$，故 $h'(\beta)=0$，于是 $a_0=\beta$。每个相邻接触点之间无别的临界点，$h(a_j)$ 交替取 $(-1)^j$。单根与极大性给 $h''(\beta)<0$。所有固定 $t$ 的论证只用 $t>\beta$，所以 (10) 在整个右区间给出唯一的 (2)。

将 (10) 代入 (11) 即得插值 (1)。因 $\sum|w_j|<\infty$，且 $(t-a_j)/(z-a_j)$ 在任意避开节点的紧集上一致有界，级数绝对局部一致收敛。由恒等定理延拓到全复平面去掉节点的域。任一同号归一化的极值函数都必须在每个 $a_j$ 给出 $h(a_j)$，由插值式即相同。

最后当 $t\le\beta$ 时，取平移 $h_t(y)=h(y+\beta-t)$。任一最优测度仍须集中于其平移接触点。试验函数 $h_t'(y)/(y-t)$ 在 $t$ 非零、在其余接触点为零。由 (6)，零格的质量必须为 1，因总变差为 1，唯一解为 $\delta_0$。

## 5　Stieltjes 变换和唯一测度的尾

因 $h(a_j)=(-1)^j$ 且 $h''(a_j)$ 与 $h(a_j)$ 异号，在 (1) 取 $g=h$ 得
$$
 \frac{h(z)}{-h'(z)}=\sum_j\frac{b_j}{z-a_j},\qquad
 b_j=\frac1{|h''(a_j)|}>0. \tag{12}
$$
非实 $z$ 时右端虚部非零。这排除 $h$ 的非实零点；实轴上每对相邻临界点之间单调穿过零一次。置 $r_j=\beta-a_j$，$S(y)=\sum b_j/(y+r_j)$。对 $y>0$，$1/S(y)=-(\log h(\beta+y))'$ 单调递增。由前稿 (3)，
$$
 -\log h(\beta+y)=\tfrac23(\beta+y)^{3/2}+O(1)
             \sim\tfrac23 y^{3/2}.
$$
用 $[(1-\epsilon)y,y]$ 与 $[y,(1+\epsilon)y]$ 上的平均斜率夹住导数，先令 $y\to\infty$ 再令 $\epsilon\downarrow0$，得 $S(y)\sim y^{-1/2}$。

说明用到的反演。若非负局部有限测度 $\theta$ 支于 $[0,\infty)$ 且
$$
 \int\frac{d\theta(r)}{y+r}\sim y^{-1/2},
$$
取 $\theta_X(E)=X^{-1/2}\theta(XE)$。则 $(1+x)^{-1}d\theta_X(x)$ 在紧化半轴上的弱极限为
$$
 \frac{dx}{\pi\sqrt x(1+x)} .
$$
确实，其总量趋 1，而对每个 $s>0$，测试 $(1+x)/(s+x)$ 的积分趋 $s^{-1/2}$，由换元 $x=s u^2$ 验证所示极限有同一值。写 $q=(1+x)^{-1}\in[0,1]$，测试函数为 $1/(1+(s-1)q)$，在 $s=1$ 附近展开给出所有 $q$ 矩，故极限唯一。由此得
$$
 \theta([0,X])\sim(2/\pi)\sqrt X,\qquad
 \int_{y+r\ge X}\frac{d\theta(r)}{y+r}\sim\frac{2}{\pi\sqrt X}
       \quad(\text{固定 }y>0). \tag{13}
$$
第二式在缩放后测试 $1_{x\ge1-y/X}(1+x)/(x+y/X)$，极限无边界原子，故可取极限。

对 $\theta=\sum b_j\delta_{r_j}$ 用 (13)，再在 (2) 取 $y=t-\beta$，即得精确尾 (3)。半阶处对数发散，其下有限、其上发散。

## 6　临界值分类与根的分布

由第 2.1 节阶数至多 $3/2$，且 $h$ 所有零点实，Hadamard 乘积以 $\beta$ 为中心写成
$$
 h(\beta+z)=\prod_j(1+z/s_j)e^{-z/s_j},
$$
其中 $\beta-s_j$ 为各零点，$s_j>0$。归一化常数和一次指数由 $h(\beta)=1,\ h'(\beta)=0$ 消失。故 $h$ 属于 Laguerre–Pólya 类。取对数导数，有
$$
 \sum_j\frac{s_j^{-1}}{y+s_j}
   =\frac1{yS(y)}\sim y^{-1/2}.
$$
对 $\sum s_j^{-1}\delta_{s_j}$ 用上节反演，并在缩放后乘 $x$ 积分到 1，得
$$
 \#\{j:s_j\le X\}\sim\frac{2}{3\pi}X^{3/2}.
$$
临界点与之交错，故同一首项成立。

已有 [Eremenko–Yuditskii，Comb functions，Theorem 2 及其后说明](https://www.math.purdue.edu/~eremenko/dvi/combs2.pdf#page=6) 将 Laguerre–Pólya 临界值分类归于 Vinberg。此处序列向左无限，向右最后一项为 1，右端渐近值为 0。该序列和右端渐近值把 $h$ 固定到正仿射自变量变化。若 $h(az+b)$ 有同一 $\log h(t)=-\tfrac23t^{3/2}+O(1)$ 的归一化，比较 $t^{3/2}$ 和 $t^{1/2}$ 两项就得 $a=1,b=0$。这给出与 (1)–(3) 独立的函数识别方式。已有临界值分类不直接判定 Poisson 的逐格恢复问题。

## 7　与其他极值的边界

* [Shen–Serkh，Definition 3.1、Theorem 3.10](https://arxiv.org/pdf/2104.12958#page=18) 研究同一谱支撑下的 $L^2$ 半轴能量最优值。前稿 §4.1 的间隙在该框架内。本文的极值函数在负方向有无限次等高振荡。
* [Liechty–Nguyen–Remenik，(34)](https://arxiv.org/pdf/2009.07781#page=14) 给出前稿 (6) 的同一 Airy 热核。我们用 Schwartz 配对，不把 $e^{-\epsilon x}$ 视作全轴上的有界乘子。
* [Lewis，Theorem A.32](https://hexagonmath.org/pdf/2612.00838v2#page=55) 将其可积 Airy 增长类 $\mathcal G$ 识别为单侧平移的温和分布叠加。置 $\kappa=2^{2/3}$，$q(u)=g(\kappa u)$，则 $\operatorname{Ai}(y+d)$ 变成 $\operatorname{Ai}(\kappa(u+d/\kappa))$。因为第 2.2 节允许把全轴点评估上确界限制在 Schwartz 子类，故依其定理，
  $$
    F(t)=\sup\{|q(t/\kappa)|:q\in\mathcal G,\ \|q\|_\infty\le1\}.
  $$
  这是对其类的额外比较，不作为本稿证明的输入。原文 §5–6 的目标是 Fourier 符号和 Cohn–Elkies 的端点条件。仅据这些条件不推出本文的统一极值函数或最优原子。
* 此处的 $\beta$ 已识别为确定整函数的最大临界点，未给数值闭式。真实素数反射图仍只使用有号滤波的充分条件。

## 8　离散校验

[数值] [limit-review.py](limit-review.py) 及 [limit-review.json](limit-review.json) 检查从 8 到 2048 的九个整数尺度。对每个 $\lambda$，所有 $J\ge6\lambda$（含无穷）的**最后恰满阶**用同一证书即可验证。

| $\lambda$ | 8 | 16 | 32 | 64 | 128 | 256 | 512 | 1024 | 2048 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $k_{\rm flip}$ | 13 | 29 | 60 | 124 | 251 | 506 | 1017 | 2039 | 4086 |

~~~sh
python3 -B experiments/X51/reviews/limit-review.py --check
~~~

校验只用标准库整数运算。重搜候选去掉参数，需 NumPy。每个 $\lambda$ 分别给 $k_{\rm flip}$ 与后一阶的根集 $R$。在 $L=6\lambda$ 处取 $p(j)=\prod_{r\in R}(1-j/r)$，定义
$$
 V_j=jh_j\frac{\prod_{r\in R,\ r\ne j}|r-j|}{\prod_{r\in R}r}.
$$
前稿的根方向最优性条件等价于
$$
 \left|\sum_{1\le j\le L,\ j\notin R}\frac{V_j}{r-j}\right|\le V_r
    \quad (r\in R).
$$
当它成立，正格最优损失为 $\sum_{j\notin R,\,1\le j\le L}V_j/j$。若此值至少为 1，则所有更长表都恰满。反方向在 $j>L$ 处 $|p(j)|\le\binom{j-1}{k}\le2^j$，故只需给损失上界加 $(2\lambda)^{L+1}/(L+1)!$ 乘 $(1-2\lambda/(L+2))^{-1}$。若仍小于 1，则所有更长表都无法恰满。

为使大整数可快速复核，脚本对 $\log n$ 先提出 2 的幂，在 $[1,2]$ 用 $2\operatorname{arctanh}((x-1)/(x+1))$ 的前 20 项和几何尾上界作整数夹逼。恢复指数时先除 $2^{46}$，用 $1+y\le e^y\le1+y+y^2$（$|y|\le1/2$），再向外取整作 46 次平方。方向导数、损失和尾均有严格整数上下界。以 $\lambda=2048$ 为例，4086 阶损失介于 1.00003975869 和 1.00003975876，4087 阶损失介于 0.99359281429 和 0.99359281436。所报损失尚未截于 1。有限表审查不单独给 $\beta$ 的误差区间。

