# X48 · 直接切弧稿附录，任意双层权

[推过 · 待复核]　沿用 [直接切弧稿](research-X48-light.md) 的假设、记号与公式编号。这里替换该稿 (6)，给出足够的乘法特征平均估计。由此解除第 7 节末的第二端定秩限制。

## A　结论

在 Dirichlet GRH 下，对每个 $A>0$ 及固定 $c,\eta$，存在 $B,D$。按主稿第 1 节取 $T,U,V,V_*,J,K$。将 (1) 左侧减去其无误差的积分主项，取 $j=k$，记作 $E_{k,\ell}(N)$。则 $X<N\le2X$ 的偶数中，除 $O(V_*L^D)$ 个外，对上述全部参数同时有
$$
 \sum_{k\ge2,\ \ell\ge1}|E_{k,\ell}(N)|\ll XL^{-A}.
 \tag{A1}
$$
所以两端可同时不限制因子个数，或按任意 $|w_N(k,\ell)|\le1$ 权重求和。权重允许依 $N$ 和全部参数选择，无需分离成两个单变量。第一端仍取最小素因子带 $U<P^-\le V$。两下限及带上限都可为多对数，$V_*$ 多对数时例外也只有多对数个。

若在第一端只取全秩 $B_{*,V}$，第二端仍可取全秩或者任意有界层权。此时的例外也是 $O(V_*L^D)$。这条不为第一端另外指定层权。

## B　先抽一枚带对数权的素因子

固定 $Z=1_K B_{\ell,T}$，先取 $1\le\ell\le J_0$，$J_0=\lceil C_1\log L\rceil$ 如主稿 (4)。令 $B_{0,T}(n)=1_{n=1}$。对所有 $n>1$，
$$
 \log n\, B_{\ell,T}(n)
 =\sum_{j=1}^\ell\ \sum_{\substack{p^j u=n\\p>T}}
 (\log p) B_{\ell-j,T}(u).
 \tag{A2}
$$
给定 $p^a\Vert n$ 时 $j=1,\ldots,a$ 全部贡献，故重数正确。

令 $d\le X$，$\chi\bmod d$，$\epsilon_\chi=1_{\chi=\chi_0}$，$M_0=3X/T$。记
$$
 C_{j,\chi}=\sum_{\substack{p>T\\p^j\le4X}}\chi(p)^j(\log p)\delta_{p^j}
 -1_{j=1}\epsilon_\chi 1_{T<y\le4X}\,dy,\qquad
 R_{j,\chi}=\sum_{u\le M_0} B_{\ell-j,T}(u)\chi(u)\delta_u,
$$
$$
 \Xi_\chi=\sum_{j=1}^\ell C_{j,\chi}*_m R_{j,\chi}.
$$
在 $[cX-1,2X+1]$ 上，(A2) 给出
$$
 \Xi_\chi=(\log y)
 \left(\sum_n B_{\ell,T}(n)\chi(n)\delta_n
 -\epsilon_\chi D^\circ_d(y)\,dy\right),\qquad
 D^\circ_d(y)=\frac1{\log y}
 \sum_{\substack{u<y/T\\(u,d)=1}}\frac{B_{\ell-1,T}(u)}u .
 \tag{A3}
$$
因为 $y\le 3X$，取 $u\le M_0$ 绰绰有余。$D^\circ_d$ 是局部均方专用的连续密度，低弧保持主稿 (2) 的定义不变。按 $u$ 的调和和及删去 $p\mid d,\ p>T$ 的代价，一致有
$$
 \|D^\circ_d\|_{\rm BV}\ll 1,\qquad
 \|D^\circ_d-D^\circ_1\|_\infty\ll L/T.
 \tag{A4}
$$

## C　对特征取平均的短频窗

记 $\mathcal M\mu(t)=\int y^{-1/2-it}d\mu(y)$。由 [Lagarias–Soundararajan 引理 5.3](https://arxiv.org/pdf/1102.4911#page=21) 与部分求和，
$$
 |\mathcal M C_{j,\chi}(t)|\ll \log^C(X(2+|t|))
 \tag{A5}
$$
一致于 $j$。$j=1$ 时减去主极点、删去高次幂及缺失 Euler 因子，$j\ge2$ 时直接估 $\sum_{p\le4X}(\log p)/p$。

对任意实中心 $a$ 和 $H\ge1$，
$$
 \frac1{\varphi(d)}\sum_{\chi\bmod d}
 \int_{a-H}^{a+H}|\mathcal M R_{j,\chi}(t)|^2\,dt
 \ll L^C (H+M_0/d).
 \tag{A6}
$$
展开平方后特征正交只留 $u\equiv u'\pmod d$ 的单位类。对角核为 $2H$，非对角核绝对值至多 $2/|\log(u/u')|\le 2M_0/|u-u'|$。每行非对角绝对和 $\ll M_0 L/d$。对称核行和乘系数平方和 $\sum_{u\le M_0}1/u\ll L$ 得 (A6)，不依赖中心 $a$。

由 (A5)、(A6) 和 $\ell\le J_0$，分 $\{|t|\le H\}$ 及其外的二进壳层，对 $1\le H\le X$ 及任意实数 $v$ 有
$$
 \frac1{\varphi(d)}\sum_{\chi\bmod d}\int_{\mathbb R}
 \frac{|\mathcal M\Xi_\chi(t-v)|^2}{1+(t/H)^2}\,dt
 \ll (H+M_0/d)\log^C(X(2+|v|)).
 \tag{A7}
$$
确切地，每个半径 $2^jH$ 的壳层估计乘 $O(2^{-2j})$，(A6) 的尺度是 $2^jH+M_0/d$，而对数损失至多为 $(C\log(X(2+|v|))+Cj)^C$。这里 $C$ 仅为固定常数，$\ell^2$ 由固定对数幂吸收。

取
$$
 E^\circ_{\chi,K}=1_K\left(\sum_n B_{\ell,T}(n)\chi(n)\delta_n
 -\epsilon_\chi D^\circ_d(y)\,dy\right).
$$
把 $1_K$ 与绝对长度 1 的光滑核卷积再除 $\log y$，称为 $b(y)$。在 $\log y$ 坐标中的 Fourier 变换 $\widetilde b(v)$ 为 $O(\min(1,|v|^{-1},X|v|^{-2}))$。由 (A7) 和 Minkowski 积分不等式，
$$
 \frac1{\varphi(d)}\sum_{\chi\bmod d}\int_{\mathbb R}
 \frac{|\mathcal M(b\Xi_\chi)(t)|^2}{1+(t/H)^2}\,dt
 \ll L^C(H+M_0/d).
$$
此处 $\int|\widetilde b(v)|\log^C(X(2+|v|))\,dv\ll L^{C+1}$。用 (A3)–(A4)，$E^\circ_{\chi,K}-b\Xi_\chi$ 在端点两侧总变差为 $O(1)$，故其 Mellin 变换一致 $O(X^{-1/2})$，上式可换成 $E^\circ_{\chi,K}$。

现取 $1/X\le h\le1/2$，$H=Xh$。对每个 $\chi$ 单独作主稿 (6) 之前的对偶。若 $g$ 为支撑于 $[-h,h]$ 的单位 $L^2$ 函数，$G(y)=\int g(\beta)e(\beta y)d\beta$，则
$H_g(\log y)=y^{1/2}\psi(y/X)G(y)$ 满足 $\|H_g\|_2\ll1,\ \|H_g'\|_2\ll H$。Mellin 反演与加权 Cauchy 给出
$$
 \left|\int G\,dE^\circ_{\chi,K}\right|^2
 \ll \int_{\mathbb R}\frac{|\mathcal M E^\circ_{\chi,K}(t)|^2}{1+(t/H)^2}\,dt .
$$
右侧与 $g$ 无关。取上确界后再对 $\chi$ 平均，得到所需的替代式
$$
 \frac1{\varphi(d)}\sum_{\chi\bmod d}\int_{-h}^h
 |\widehat E^\circ_{\chi,K}(\beta)|^2\,d\beta
 \ll L^C\left(Xh+\frac{X}{Td}\right).
 \tag{A8}
$$

## D　代回和统一

在主稿第 4 节取 $\rho=1_KD^\circ_1$，$\Delta_d=1_K(D^\circ_d-D^\circ_1)\,dy$。用 (A4) 和 (A8) 取代原来的 (3)、(6)。原来的第一笔平方积分现在为
$$
 \ll dL^C(Xh+X/(Td))=XL^C(w+1/T),\qquad h=w/d.
$$
特征平均贡献的 $1/d$ 恰好消去加性正交的 $d$。密度差至多 $XL^C/T^2$，步长求和至多 $dwL^C$，非单位项至多 $XL/T$。所以 (9)–(13) 全部保留，且对 $1\le\ell\le J_0$ 对数指数统一。对于 $2\le k\le J_0$，第一端的短轴模态同样无依赖 $k$ 的损失。

低弧原本已处理到 $J_0$，故对每对 $k,\ell\le J_0$ 应用主稿 (1)，精度改为 $A+2$。网格取并时另乘 $J_0^2$，仍为对数幂。对全部这些层求绝对误差之和，得到 $O(XL^{-A})$。余下层的实际计数之和逐 $N$ 至多由两端分别在 $\Omega>J_0$ 上的整数数目控制，任一整数至多对应一个配偶。主项尾由 (4) 及 (15) 控制。非负性使上述界同时控制绝对误差尾。于是得到 (A1)。

若第一端只筛到 $V$ 且不限制秩，应用主稿第 7 节。基准处第二端的 $\ell\le J_0$ 时，(5) 的代价为 $\sqrt X\,X^{o(1)}$，按 $d$ 的 $X^{o(1)}$ 种选择求和仍有固定幂节省。密度 BV 由 (3) 控制。逐层提高精度再取和，截断尾按 (4) 处理，便得第二个断言。

本附录不涉及两端都是单素数的计数。第一端必须保留最小素因子带，或在只设下限时对其全部层作无权求和。
