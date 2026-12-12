# T19 · 固定和的主特征投影

[本工程已证，证明在 proofs/]（无条件；R6 独立审稿 2026-12-11 通过）　带 $\chi(-1)$ 的有符号抵消仍未证。　〔原标注：[猜想]（待独立审稿）　…；审稿报告 codex-tasks/R6-report.md〕

证明已写全。此投影的计算无须 GRH。记 $F_z=z^\Omega$，$S_z,c_z$ 如[一维引理](T19-character-sums.md)，$\ell(x)=\log\log(10x)$。

**引理。** 对 $N>2,\ |z|=|w|=1$，记 $d=(a,N), h=N/d$，定义
$A_z(h,\chi)=\sum_{1\le u<h}F_z(u)\chi(u)$，$U_z(h)=A_z(h,\chi_0)$。在 $\sum_{a+b=N}F_z(a)F_w(b)$ 中，每个 $h>1$ 的主特征合计恰为

$$
P_{z,w}(N)=\sum_{\substack{dh=N\\h>1}}
 (zw)^{\Omega(d)}\,\frac{U_z(h)U_w(h)}{\varphi(h)}. \tag{1}
$$

当 $z,w\in\{i,-i\}$ 时，一个带系数的显式首项为

$$
\sum_{\substack{dh=N\\h>\sqrt N}}
 (zw)^{\Omega(d)}\,
 \frac{c_zc_w h^2}{\varphi(h)}(\log h)^{z+w-2}
 \prod_{p\mid h}(1-z/p)(1-w/p). \tag{2}
$$

式 (1) 减去 (2) 为 $O(N\ell(N)^5/\log^3 N+\sqrt N\,\tau(N))$，且 $P_{z,w}(N)\ll N\ell(N)^4/\log^2 N$。两端非平凡而有一端为 $-1$ 时，(1) 为 $O_B(N/\log^B N)$，任意固定 $B>0$ 均可。

**证明。** $a=du,b=dv$，则 $1\le u,v<h$，$(u,h)=(v,h)=1$ 且 $u+v=h$。在这段代表系中 $v\equiv-u\bmod h$ 唯一确定 $v$。乘法特征正交给每个 $d$ 的全贡献

$$
\frac{(zw)^{\Omega(d)}}{\varphi(h)}
\sum_{\chi\bmod h}\chi(-1)A_z(h,\chi)A_w(h,\bar\chi).
\tag{3}
$$

权本身不取共轭。由此得 (1)。例如配对 $(i,i),(i,-i),(i,-1)$ 的外因子分别是 $\lambda(d),1,(-i)^{\Omega(d)}$。$U_1=\varphi$，所以 $P_{1,1}=N-1$，$P_{z,1}=S_z(N-1)$。这两种配对的非主特征全为零。

对 $z=\pm i$，以及任一固定 $|z|=1,\ z\ne-1$，容斥给

$$
U_z(h)=\sum_{e\mid\operatorname{rad}h}\mu(e)z^{\Omega(e)} S_z(h/e)
=c_z h(\log h)^{z-1}\prod_{p\mid h}(1-z/p)
 +O_z\!\left(h(\log h)^{\Re z-2}\ell(h)^2\right). \tag{4}
$$

事实上，$h$ 自身不在单位类。$e>\sqrt h$ 时，原和及补全首项的代价 $O_z(\sqrt h\,\tau(h))$ 可并入误差。对 $e\le\sqrt h$，在 $[\tfrac12\log h,\log h]$ 上对 $y^{z-1}$ 用导数界，得误差因子 $O_z((1+\log e)(\log h)^{\Re z-2})$。倒数和至多 $\prod_{p\mid h}(1+1/p)\ll\ell(h)$。加权倒数和 $\sum_{e\mid\operatorname{rad}h}(\log e)/e$ 等于该积乘 $\sum_{p\mid h}\log p/(p+1)$，后者为 $O(\ell(h))$。这两个界均可在 $p=(\log h)^2$ 截开，小素数用 Mertens，大素数用 $\sum_{p\mid h}\log p\le\log h$。结合一维首项即得 (4)。$z=-1$ 同样截开，使用任意对数幂节省，给 $U_{-1}(h)\ll_B h/\log^B(2h)$。

在 (1) 中 $h\le\sqrt N$ 的部分用 $|U_z|\le\varphi(h)$。其余 $h$ 有 $\log h\asymp\log N$，用 $h/\varphi(h)\ll\ell(N)$ 与 $\sum_{d\mid N}1/d\ll\ell(N)$ 代入 (4)。首项乘积至多 $O(h^2\ell(N)^2/\log^2 N)$，含一项误差的乘积至多 $O(h^2\ell(N)^3/\log^3 N)$。除以 $\varphi(h)$ 再求和给出所列界。$\tau(N)=N^{o(1)}$。同样，对固定的非平凡 $z,w\ne-1$，主投影为 $O_{z,w}(N\ell(N)^4(\log N)^{\Re z+\Re w-2}+\sqrt N\tau(N))$。

在 $k=4,c=1$ 的反演中，乘以 16 后，恰有一端平凡的总和为 $4\Im S_i(N-1)-2S_{-1}(N-1)$。所以全部主投影加起来是 $(N-1)/16+O(N/\log N)$（此处已除以 16）。两非平凡的主特征不能抹去首项。

真正尚待控制的是 (3) 的非主特征带符号和。举 $z=i,w=-i$。Parseval 精确给

$$
\frac1{\varphi(h)}\sum_{\chi\ne\chi_0}
 |A_i(h,\chi) A_{-i}(h,\bar\chi)|
 =\varphi(h)-\frac{|U_i(h)|^2}{\varphi(h)}.
$$

这里 $A_{-i}(h,\bar\chi)=\overline{A_i(h,\chi)}$，每个单位代表上的模长都为一。取 $d=1,N=h=2^\nu$，右边渐近于 $N/2$。在保留 GRH、完全乘性、真实素数取值及正确主项的条件下，仅对非主特征逐项取绝对值仍付线性代价。∎
