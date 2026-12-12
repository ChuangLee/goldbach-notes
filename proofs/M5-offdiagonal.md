# M5 · 零点非对角项与哥德巴赫的逐模估计

> **审稿修订（R2，2026-12-08）**：§6.2 的有限向量模型只说明「所列矩阵/逐特征不等式不能单独逼出 G>0」。它取 N=2p，而真实素数有 p+p=N，故它**不是**「满足全部已知约束却无素数对」的反模型，不得这样引用。对角精确式与 Δ_D 已过审。详见 codex-tasks/R2-report.md §3。

**[已证]** 在 M4 的归一化下，零点对角项可以精确消去。令 $\theta_N=\varphi(N)/N$，则

$$
Z_{\rm off}(N)-\left(-I_w^2+\tfrac12\theta_N\kappa_w\right)
       =\theta_N G(N)+O_w(N^{-1/2}).
\tag{1}
$$

左边接近零只能说明加权相关很小。一个窗口内的素数对就足以给出表示，其权重可以低至现有误差以下。有限 $N$ 的充要条件见 §2。**逐点缺少的是带符号非对角项的单侧下界**。上界筛已将它限制在常数尺度，仍允许它碰到反例门槛。§5 证明在长度 $H$ 的任一区间，这个量偏离 Hardy–Littlewood 预测的平方和为 $O_w(\sqrt H\log^3 X)$。这足以找回例外集界。

全文按题设使用 RH 和 Dirichlet GRH。[已证] 包括文献定理及给出证明的推论，[草稿] 表示尚缺估计的论证，[启发] 包括有限数值和研究判断，[猜想] 表示尚无证明的算术断言。固定实权 $0\le w\le1$，$w(u)=w(1-u)$，光滑、非零、支撑于 $(1/3,2/3)$。证明也适用于支撑闭包为 $[1/3,2/3]$ 且端点平坦的 E3 bump。所有对数为自然对数，素数对计顺序。以下 $N\ge4$ 为偶数。

## 1　一个特征的精确对角与导子的带符号和

取 $I_w=\int w(u)\,du$，$c_w=\int w(u)^2\,du$，$W(t)=\int w(u)u^{-1/2+it}\,du$。在实轴上 $h=|W|^2$，复平面上的延拓为 $h(z)=W(z)W(-z)$。对非主 $\chi\bmod N$，$d_\chi$ 为导子，$\chi^*$ 为本原诱导特征，$\chi(-1)=(-1)^a$。列出 $L(s,\chi^*)$ 的非平凡零点 $1/2+i\gamma_j$，每次出现各给一个标号，以 $\Gamma_\chi$ 表示这些纵坐标的多重集。设

$$
B_\chi(x)=-\sum_j W(\gamma_j)x^{i\gamma_j},\qquad h_\chi=\sum_j h(\gamma_j).
$$

$Z=N^{-1}\sum_{\chi\ne\chi_0}\chi(-1)|B_\chi(N)|^2$，$Z_{\rm diag}$ 在同一和中用 $h_\chi$ 替换模方，$Z_{\rm off}=Z-Z_{\rm diag}$。非对角指 $j\ne k$。若一个纵坐标重数为 $m$，其中 $m(m-1)$ 个有序项仍在非对角内。$W$ 速降，一单位高度内的零点数为 $O(\log(2d_\chi(2+|t|)))$，故各单和、双和绝对收敛。复特征须取有符号的全部纵坐标。

**[已证] 单特征公式。** 写 $f(y)=e^{y/2}w(e^y)$ 及

$$
H_w(v)=\frac{1}{2\pi}\int_{\mathbb R}h(t)e^{-itv}\,dt
       =\int_{\mathbb R} f(y+v)f(y)\,dy.
$$

$H_w(0)=c_w$，$H_w(v)=0$ 于 $|v|\ge\log2$，包括两窗口只在端点接触的情形。Guinand–Weil 公式应用于完成因子 $(d/\pi)^{(s+a)/2}\Gamma((s+a)/2)$，给出

$$
\begin{split}
h_\chi={}&c_w\log(d/\pi)+\Psi_a\\
 &-\sum_{n\ge2}\frac{\Lambda(n)}{\sqrt n}
      \{\chi^*(n)H_w(\log n)+\overline{\chi^*(n)}H_w(-\log n)\},\\
\Psi_a={}&\frac{1}{2\pi}\int_{\mathbb R}h(t)\,
      \Re\psi(1/4+a/2+it/2)\,dt .
\end{split}
\tag{2}
$$

这里 $\psi=\Gamma'/\Gamma$。两个素数侧采样值均为零，包括 $n=2$，所以 (a) 对非主本原特征精确成立。非本原特征在开临界带的零点与 $\chi^*$ 相同，缺失 Euler 因子的零点在 $\Re s=0$，不计入 $h_\chi$。若把题中 (a) 的量词扩到导子 $1$，右边必须加 ζ 的极点项 $h(i/2)+h(-i/2)=2I_w\int w(u)\,du/u$。[Liu–Ye，引理 2.1](https://www.impan.pl/shop/publication/transaction/download/product/83731)

**[已证] 奇偶常数。** 在 $\psi(1-z)-\psi(z)=\pi\cot(\pi z)$ 中取 $z=1/4+it/2$ 再取实部，得
$\Re[\psi(3/4+it/2)-\psi(1/4+it/2)]=\pi/\cosh(\pi t)$。
用 $v=e^{2\pi t}$ 和 Euler 积分可得 $\int_{\mathbb R}e^{ity}\,dt/\cosh(\pi t)=1/\cosh(y/2)$。因此

$$
\kappa_w=\Psi_1-\Psi_0
 =\frac12\int_{\mathbb R}\frac{h(t)}{\cosh(\pi t)}\,dt
 =\iint \frac{w(u)w(v)}{2\sqrt{uv}\cosh(\tfrac12\log(u/v))}\,du\,dv
 =\iint\frac{w(u)w(v)}{u+v}\,du\,dv .
\tag{3}
$$

换序由绝对可积性保证。还可定量解释 $\kappa_w$ 为何略大于 $I_w^2$。若 $U,V$ 独立且密度为 $w/I_w$，则 $Y=U+V-1$ 关于零对称，$|Y|\le1/3$。故 $\kappa_w/I_w^2=\mathbb E(1-Y^2)^{-1}\in(1,9/8)$。

**[已证] 精确导子补项。** 对 $m\mid N$，导子整除 $m$ 的特征正好由模 $m$ 的所有特征提升，每个一次。因此其符号和为 $\varphi(m)\mathbf1_{m\mid2}$。对 $p^e\Vert N$ 有
$v_p(d_\chi)=\sum_{j=1}^e(1-\mathbf1_{d_\chi\mid N/p^j})$。全体特征的符号和是零，遂得

$$
S_N:=\sum_{\chi\bmod N}\chi(-1)\log d_\chi
=-\sum_{p^j\mid N,\ j\ge1}\log p\,\varphi(N/p^j)\mathbf1_{N/p^j\mid2}
=-\Lambda(N)-\Lambda(N/2).
\tag{4}
$$

最后两个可能的商是 $1,2$，$\varphi$ 均为 $1$。去主后有 $\varphi/2-1$ 个偶特征、$\varphi/2$ 个奇特征，$\log d_{\chi_0}=0$。逐项代入 (2) 得

$$
\boxed{\displaystyle Z_{\rm diag}
=-\frac{\theta_N}{2}\kappa_w+b_N,\qquad
b_N=\frac{c_w\{\log\pi-\Lambda(N)-\Lambda(N/2)\}-\Psi_0}{N}.}
\tag{5}
$$

误差确为 $O_w(\log(2N)/N)$。只剩合数 $N$ 中两个特殊素数幂指示函数。单个族的平均导子另有共同修正。对 (4) 的计算去掉符号，利用 $\sum_{j=1}^e\varphi(p^{e-j})/\varphi(p^e)=1/(p-1)$，得
$\varphi^{-1}\sum_\chi\log d_\chi=\log N-\ell_N$，$\ell_N=\sum_{p\mid N}\log p/(p-1)\ll\log\log(3N)$。最后的界把素因子在 $\log(2N)$ 处分开，较小者用 Chebyshev 估计分部求和，较大者用 $\sum_{p\mid N}\log p\le\log N$。

## 2　转回素数与有限模数判据

**[已证] 误差的来源。** 写 $a(n)=N^{-1/2}\Lambda(n)w(n/N)\mathbf1_{(n,N)=1}$，$A_\chi=\sum_n a(n)\chi(n)$，$D=\sum a(n)^2$，$G=\sum_n a(n)a(N-n)$。以下均在单位群上作 Fourier 变换。特征正交性把 $\chi(-1)$ 变为 $m\equiv-n\bmod N$，窗口使它等价于 $m+n=N$，故

$$
\theta_N G=m_N+Z+e_N,\quad m_N=\frac{|A_{\chi_0}|^2}{N},\quad
e_N=\frac1N\sum_{\chi\ne\chi_0}\chi(-1)(|A_\chi|^2-|B_\chi(N)|^2).
\tag{6}
$$

RH 下的光滑素数和为 $NI_w+O_w(\sqrt N)$，由 ζ 的显式公式与其零点上的绝对可和性得出。从中删去 $p\mid N$ 的素数幂，每个 $p$ 至多一项，共 $O_w(\sum_{p\mid N}\log p)=O_w(\log N)$，故 $m_N=I_w^2+O_w(N^{-1/2})$。[P2 的正交公式](P2-energy-parity.md) · [M4 的记号](M4-zero-pair-criterion.md)

为给出有限修正，令 $x$ 足够大，$A_\chi(x)=x^{-1/2}\sum_n\Lambda(n)\chi(n)w(n/x)$，并置

$$
\begin{split}
t_a(x)&=\frac1{\sqrt x}\int_0^\infty \frac{w(u)}{u}
                  \frac{(xu)^{-a}}{1-(xu)^{-2}}\,du,\\
u_\chi(x)&=\frac1{\sqrt x}
       \sum_{\substack{p\mid N,\ p\nmid d_\chi\\j\ge1}}
                (\log p)\chi^*(p^j)w(p^j/x),\\
B_\chi(x)&=A_\chi(x)+t_a(x)+u_\chi(x)\qquad(\chi\ne\chi_0).
\end{split}
\tag{7}
$$

证明时先对本原 $-L'/L$ 施 Mellin 反演。非平凡零点留数给 $B_\chi$，平凡零点 $-a-2j$ 的留数和为 $-t_a$。可依次移到避开平凡零点的负整数间线，函数方程、Stirling 及光滑 Mellin 变换的分部积分给出消失的余积分（支撑上 $xu>1$）。等价地可直接用紧支撑测试函数的显式公式，再将 Gamma 核展开为几何级数。由本原素数和删去缺失的 Euler 因子给 $-u_\chi$。这样也包括非主偶特征在 $s=0$ 的平凡零点。$t_a(x)\ll_w x^{-1/2}$，$u_\chi(x)\ll_w x^{-1/2}\log N$，$|B_\chi(x)|\ll_w\log(2N)$。单靠逐特征取绝对值，已有 $e_N\ll_w N^{-1/2}\log^2(2N)$。

带符号再做一次正交可得 **$e_N\ll_w N^{-1}\log^2(2N)$**。展开 (7)，修正的平方项由刚给的上界即得。交叉项里先容许主特征也参加 $t_a,u_\chi$ 的有限和。每个奇偶族的 $\sum A_\chi=0$，因为 $a(1)=a(-1)=0$（此处 $-1$ 表示剩余类）。故 $t_a$ 只须扣去主项，归一化后为 $O_w(N^{-1})$。固定 $p^e\Vert N$ 和窗口中的 $r=p^j$，写 $M=N/p^e$。条件 $p\nmid d_\chi$ 等价于 $p$ 的局部特征平凡，余下的正是模 $M$ 全族，且 $\chi^*(r)$ 等于该模 $M$ 特征在 $r$ 的值。于是 $\sum_\chi\chi(-1)A_\chi\overline{\chi^*(r)}$ 只保留 $n\equiv-r\bmod M$，每项的正交因子为 $\varphi(M)$。窗口内至多 $O(p^e)$ 个这样的 $n$，$\varphi(M)p^e\le N$。合并两个平方根与外部 $1/N$，此 $p$ 的贡献 $\ll_w(\log p)\log N/N$，去掉主特征另费 $O_w(\log p/N)$。求和得所称。合并 (5)–(6)，总误差为 $O_w(N^{-1/2}+\log^2(2N)/N)=O_w(N^{-1/2})$，即 (1)。

**[已证] 何时能说“当且仅当”。** 令 $U_N$ 为 $G$ 中至少一端为指数 $\ge2$ 的素数幂的贡献，$J_N=\mathbf1_{N/2\ \mathrm{为素数}}\,w(1/2)^2\log^2(N/2)/N$。若一对真素数中有一个整除 $N$，两者必相等，所以 $J_N$ 正好补回所有非单位真素数对。从 $\sum_{p^k\le N,k\ge2}\log p\ll\sqrt N$（平方用 Chebyshev，更高幂共 $O(N^{1/3}\log N)$）得 $0\le U_N\ll_w N^{-1/2}\log N$。设

$$
T_N=-m_N-e_N-Z_{\rm diag}+\theta_N(U_N-J_N),\qquad
T_N^0=-I_w^2+\tfrac12\theta_N\kappa_w.
$$

那么**精确地**

$$
Z_{\rm off}-T_N=\frac{\theta_N}{N}
     \sum_{p+p'=N}(\log p)(\log p')\,w(p/N)w(p'/N)\ \ge0 .
\tag{8}
$$

窗口内指 $w(p/N)w(p'/N)>0$。无这种表示当且仅当 $Z_{\rm off}=T_N$，而 $T_N=T_N^0+O_w(N^{-1/2}\log N)$。全局反例必满足此必要的近似等式。反过来，$Z_{\rm off}=T_N^0+o(1)$ 精确对应于右侧的归一化质量趋零，允许少量真素数对，也不探测窗口以外的表示。例如单个有序对至多贡献 $O_w(\log^2 N/N)$。因此题中 (c) 的渐近“$\Leftrightarrow$”与 M4 的同一句概括均推不出。一个充分条件是 $Z_{\rm off}\ge T_N^0+\epsilon$（固定 $\epsilon>0$），或超过已控制的有限误差。这比单纯存在一个表示强。

## 3　素数侧字典与 Beta 模型

记 $C(s)=\int w(u)w(s-u)\,du$，故 $C(1)=c_w$。置

$$
\mathfrak S(N)=2C_2\prod_{\substack{p\mid N\\p>2}}\frac{p-1}{p-2},
\quad C_2=\prod_{p>2}\left(1-\frac1{(p-1)^2}\right),
\qquad \mathcal E_N=c_w\mathfrak S(N)-G(N).
$$

**[已证]** Li–Liu 的奇投影 $P^-=(2/\varphi)\sum_{\chi\ {\rm 奇}}|A_\chi|^2$ 的算术分解如下，残差取该文的符号。在恢复权之前，$n,m$ 均须与 $N$ 互素。

| 奇投影核中的部分 | 关系与符号 | 恢复窗口后的值 |
|---|---|---|
| 整数对角 | $n=m$，正号 | $D$ |
| 两条差族的连续模型 | $m=n+kN$、$n=m+kN$，均为正号，$k\ge1$ | $0$ |
| 和族的连续模型 | $n+m=kN$，负号，密度 $\mathfrak S(kN)$ | $-\sum_{k\ge1}\mathfrak S(kN)C(k)=-c_w\mathfrak S(N)$ |
| 算术残差 | 实际非对角减去上述连续模型 | $\mathcal E_N$ |

前两条差族的连续积分是 $h^{-s-z}B(1/2-s,s+z)$ 及交换 $s,z$ 的版本，和族是 $h^{-s-z}B(1/2-s,1/2-z)$，$h=kN$。可在共同的 Beta 积分域逐条换元验证。Li–Liu 用连续化的三项组合处理解析延拓，再恢复权。实际整数非对角仅剩 $-G$。因此 $P^-=D-c_w\mathfrak S+\mathcal E_N$ 精确成立，偶投影（含主特征）为 $P^+=D+c_w\mathfrak S-\mathcal E_N$。以上没有用到其谱假设。[Li–Liu，§§2.1.3–2.2、引理 7.2](https://mrc.sdu.edu.cn/english/info/1018/1514.htm) · [项目内全文](../refs/li-liu-conditional-goldbach.txt)

**[已证]** 在零点侧，(3) 给 $\kappa_w=\int_0^\infty C(s)\,ds/s$，在 Beta 模型中采样的却是整数 $s=k$ 及密度 $\mathfrak S(kN)$。改变 $N$ 会改变后者，$\kappa_w$ 完全由权确定。两个对角也不逐项对应。下式给出包括平移和尺度因子的字典。

$$
\boxed{\displaystyle
Z_{\rm off}=\underbrace{\theta_N c_w\mathfrak S(N)-m_N-e_N-Z_{\rm diag}}_{\text{模型和已知修正}}
               -\theta_N\mathcal E_N .}
\tag{9}
$$

这是把两种分解代入同一个标量 (6) 的结果。整数对角 $D$ 在奇偶差内严格消去，零点对角留下 (5)。在单一奇族的 $2/\varphi$ 归一化下，非对角零点和等于 $D-c_w\mathfrak S+\mathcal E_N-(2/\varphi)\sum_{\chi\ {\rm 奇}}h_\chi+O_w(N^{-1/2}\log^2 N)$，偶非主族等于 $D+c_w\mathfrak S-\mathcal E_N-2|A_{\chi_0}|^2/\varphi-(2/\varphi)\sum_{\chi\ {\rm 偶},\,\chi\ne\chi_0}h_\chi$ 加同阶误差。这直接指明了两族各自的素数侧。

**[猜想]** 加权 Hardy–Littlewood 预测 $G=c_w\mathfrak S(N)(1+o(1))$。因
$\theta_N\mathfrak S(N)=C_2\prod_{p\mid N,\,p>2}(1+1/(p(p-2)))\in[C_2,1)$，由 (9) 可等价写成

$$
Z_{\rm off}=T_N^0+c_w\theta_N\mathfrak S(N)+o(1).
\tag{10}
$$

上界 $1$ 从全体奇素数乘积等于 $1/C_2$ 得出。这里的中心随 $N$ 变化。预测中心与反例门槛之间至少相距 $c_w C_2>0$。

## 4　固定模的对相关能精确到哪一阶

**[已证] 定义与归一化。** 取 $L_N=\log N$，$x=N^\alpha$。对每一模数单独平均，设

$$
F_N^\pm(\alpha)=\frac{2}{\varphi(N)c_w L_N}
   \sum_{\substack{\chi\ne\chi_0\\\chi(-1)=\pm1}}
      \sum_{j,k} W(\gamma_j)\overline{W(\gamma_k)}
                       x^{i(\gamma_j-\gamma_k)} .
$$

以 $j=k$、$j\ne k$ 分别定义 $F_{N,\rm diag}^\pm$、$F_{N,\rm off}^\pm$。后一对泛函可取负值。精确换算为

$$
 Z_{\rm off}(N)=\tfrac12\theta_N c_w L_N
   \{F_{N,\rm off}^+(1)-F_{N,\rm off}^-(1)\}.
\tag{11}
$$

同一个模数中配对的两个零点来自**同一个** $L$ 函数。真实高度由 $W$ 固定，极限取 $N\to\infty$。指数参照的是 $\log N$。若对每个本原特征用导子作尺度，实际指数为 $\log N/\log d_\chi$，特别是 $N=2p$ 时为 $\log(2p)/\log p$。

**[已证] 固定 $0<\alpha<1$。** 写 $D_x=x^{-1}\sum_{(n,N)=1}\Lambda(n)^2w(n/x)^2$，$J_w=\int w(u)^2\log u\,du$。在这一范围，两个正整数在窗口中的和最终小于 $N$，且差的绝对值小于 $N$。全体奇或偶特征的归一化能量都恰等于 $D_x$。删去主特征并用 (7)，以 $\mathbf1_+$ 表示取偶族时为 $1$、取奇族时为 $0$，得

$$
c_w L_N F_N^\pm(\alpha)
  =D_x-\mathbf1_{+}\frac{2|A_{\chi_0}(x)|^2}{\varphi(N)}
       +O_w(x^{-1/2}\log^2(2N)).
\tag{12}
$$

$D_x=c_w\log x+J_w+O_w(x^{-1/2}\log^2(2Nx))$。证明时在素数上以 $\Lambda(n)\log n$ 替换 $\Lambda(n)^2$，高次幂由 §2 的计数控制，删非单位付出 $O_w(\log^2(2N)/x)$，再对 $w^2$ 和 $w^2\log u$ 用光滑素数定理。主特征项为 $O_w((x+1)/\varphi(N))=o(1)$。故对每个固定正 $\alpha<1$，两族的未归一化常数项都是 $J_w$。固定子区间内也一致。若 $x=N e^{-v}$ 且 $v\ge0$，设 $b=\sup\operatorname{supp}w$，则 $2b e^{-v}\le1$ 足以按支撑消去和族。当 $N/x=e^v$ 接近 $1$ 时连续和族权为 $C(e^v)$。宽度 $O_w(1/\log N)$ 的过渡区使固定 $\alpha<1$ 的常数项无法由连续性推到端点。

**[已证] 端点 $\alpha=1$。** (12) 的右侧须加 $\pm G$。二维上界筛给均匀的 $0\le G\ll_w\mathfrak S(N)$。具体地，真素数有序表示数 $\ll \mathfrak S(N)N/\log^2 N$，乘上权与两个对数并除 $N$，再用 §2 处理高次幂。结合 $m_N=I_w^2+O_w(N^{-1/2})$ 可得

$$
\begin{split}
c_w L_N F_N^+(1)&=c_w L_N+J_w+G-2I_w^2/\theta_N+o(1),\\
c_w L_N F_N^-(1)&=c_w L_N+J_w-G+o(1),\\
F_N^\pm(1)&=1+O_w\!\left(\frac{1}{\theta_N L_N}\right).
\end{split}
\tag{13}
$$

两族相加的次级项 $2J_w-2I_w^2/\theta_N$ 已知，奇偶差中 $G$ 的值仍待估计。用 (4) 及无符号导子均值，各族零点对角在 $2/\varphi$ 单位下为 $c_w(\log(N/\pi)-\ell_N)+\Psi_a+O_w(\log N/\varphi(N))$。故端点的两个**非对角**泛函进一步满足

$$
c_w L_N F_{N,\rm off}^\pm(1)
 =c_w(\ell_N+\log\pi)+J_w-\Psi_a\ \pm G
    -\mathbf1_{+}\,2I_w^2/\theta_N+o(1).
$$

单族可能有共同漂移 $c_w\ell_N$，而相减后只剩 $\kappa_w+2G-2I_w^2/\theta_N+o(1)$。这里用的上界筛已有更强的显式常数，上界的方向相同。[Lichtman，定理 1.2](https://arxiv.org/abs/2309.08522)

负频率须另作说明。$w^\vee(u)=u^{-1}w(1/u)$ 有 $W^\vee(t)=\overline{W(t)}$，所以逐特征取共轭给 $F_{N,w}^\pm(-\beta)=F_{N,w^\vee}^\pm(\beta)$。对固定 $0<\beta<1$ 仍可用 (12)，取相应的 $J_{w^\vee}$。在 $\beta=1$，倒数窗口支撑在 $[3/2,3]$，此时有若干固定倍数 $kN$ 的和、差。逐条用相同的双素数上界筛（$\mathfrak S(kN)\ll_k1/\theta_N$），各族依然只有一般性的 $1+O_w(1/(\theta_N L_N))$ 端点估计。哥德巴赫对应正端点。$\alpha=0$ 时，显式公式的导子项正比于 $w(1)=0$，正、反向素数和仅采样有限个 $n$，Gamma 积分有界，故 $F_N^\pm(0)=O_w(1/L_N)$。对于固定 $\alpha>1$，正交式含越来越多的差 $kN$ 与和 $kN$。下述文献不能给出每个 $N$ 在此范围的通用平台渐近式。就这里的同模同特征泛函，已核实的 GRH 主项范围包括固定 $0<|\alpha|\le1$。未找到在每个单模上覆盖 $1<|\alpha|<2$ 的 GRH 主项定理。

**[已证] 与文献的不同极限。**

- Montgomery 的 $F(\alpha,T)$ 是 ζ 的高度平均，核为 $4/(4+(\gamma-\gamma')^2)$，相位为 $T^{i\alpha(\gamma-\gamma')}$。1973 年原定理陈述在 $0\le\alpha\le1-\epsilon$ 一致，紧接着说明可延至 $1$。原式在零附近另有集中项。它不含 Dirichlet 奇偶族。[Montgomery，原文第 181 页](https://public.websites.umich.edu/~hlm/paircor1.pdf)
- Özlük 对模数和模上的所有特征平均，包含非本原的重复贡献。Chandee–Lee–Liu–Radziwiłł 定理 2 将 $Q<q<2Q$ 上的平滑模数平均限于本原特征，权为 $V(q/Q)/\varphi(q)$，相位为 $Q^{i\alpha\gamma}$。其测试函数取 $\Phi(u)=\sqrt u\,w(u)$ 就有 $\widehat\Phi(it)=W(t)$（Mellin 约定）。固定非零 $|\alpha|<2$ 的归一化主项是 $\min(|\alpha|,1)$。当正频率接近零，完整一致公式另含与 $\Phi(Q^{-\alpha})^2\log Q$ 有关的集中项。本题的权不具倒数对称性，负频率须先换成倒数权。他们的 $\alpha=1$ 是不分奇偶的模数平均主项。投影到单模、再取带符号次级项，两个操作都需要额外估计。[Özlük，JNT 59 (1996)](https://www.sciencedirect.com/science/article/pii/S0022314X96901018) · [Chandee–Lee–Liu–Radziwiłł，定理 2、命题 1](https://arxiv.org/pdf/1211.6725)
- 文献中也有固定 $q$、让两个特征独立变动并对高度截断的泛函。Languasco–Perelli 的定理 1 还含两个 Gauss 和，相应的额外对相关假设用于改进例外集。近期有关独立特征对的结果同样要核对是否有 $\chi_1=\chi_2$ 限制。对本题出现的固定素导子、不分奇偶版本，Liu 的预印本把越过 $1$ 的推广与移位素数的统一假设联系起来。[Languasco–Perelli，第 1 节](https://www.research.unipd.it/bitstream/11577/122141/1/%5B3%5D.pdf) · [Kandhil–Languasco–Moree](https://doi.org/10.1007/s00208-026-03383-y) · [T. Z. Liu，定理 2–4，预印本](https://hexagonmath.org/2611.00509v1)

**[已证] 精度账。** 由 (10)–(11)，反例门槛与 HL 中心在 $Z_{\rm off}$ 单位下相距 $c_w\theta_N\mathfrak S(N)\asymp_w1$，在 $F_{N,\rm off}^+-F_{N,\rm off}^-$ 单位下相距 **$2\mathfrak S(N)/\log N\asymp1/(\theta_N\log N)$**。对 $2p$ 是 $1/\log N$ 级，对多小素因子模数须保留 $1/\theta_N$。对每个特征只用 GRH 再求绝对值给 $O_w(\theta_N\log^2 N)$。全族 Parseval 的能量预算为 $O_w(\theta_N\log N)$。用双素数上界筛后，$Z_{\rm off}-T_N^0$ 已在 $[-o(1),O_w(1)]$。前两种估计损失对数，第三种已到正确数量级，**还差把下端 $0$ 推到正侧**。例如在 (10) 中证明单侧误差小于 $c_w\theta_N\mathfrak S(N)-\epsilon$ 即够。要证 HL 本身才需要 $o(1)$。只报“缺一个 log”会漏掉上界筛已做到的一步。

## 5　短区间均方与 M2 自检

**[已证]** 在 GRH 下，设 $X$ 充分大，$2\le H\le X$，$\mathcal I=(X,X+H]$，$L=\log(2X)$，求和仅取偶数。则

$$
\begin{split}
\sum_{N\in\mathcal I}|G(N)-c_w\mathfrak S(N)|^2&\ll_w\sqrt H\,L^3,\\
\sum_{N\in\mathcal I}|Z_{\rm off}(N)-T_N^0-c_w\theta_N\mathfrak S(N)|^2
 &\ll_w\sqrt H\,L^3 .
\end{split}
\tag{14}
$$

下面给出适配本窗口的证明。普通例外集短区间界见 Kaczorowski–Perelli–Pintz。其锐截断证明有过勘误，Languasco–Perelli §5 式 (25) 用指数权取得单特征的局部均方，式 (26) 还含修正函数。将该式直接改写成本题的移动 bump 缺少依据。这里证明相应的平滑弧估计，再处理随 $N$ 变化的权。[Kaczorowski–Perelli–Pintz，原论文](https://doi.org/10.1007/BF01301533) · [Languasco–Perelli，§5 式 (25)–(26) 及勘误书目](https://www.research.unipd.it/bitstream/11577/122141/1/%5B3%5D.pdf#page=12)

**第一步，单条 Farey 弧。** 暂取固定实权 $v\in C_c^\infty((0,\infty))$，$e(y)=e^{2\pi i y}$，令

$$
S_v(\alpha)=\sum_n\Lambda(n)v(n/X)e(n\alpha),\quad
\mathcal I_{X,v}(\eta)=X\int v(u)e(X\eta u)\,du,\quad Q=\lfloor\sqrt H\rfloor .
$$

在阶 $Q$ 的 Farey 分割中，以相邻分数的中介分数为分界（模 $1$ 周期延拓）。每个 $a/q$ 到其左右端点的距离在 $[1/(2qQ),1/(qQ)]$。在该弧上令 $V(a/q+\eta)=\mu(q)\mathcal I_{X,v}(\eta)/\varphi(q)$。我们证明

$$
\int_{\mathrm{arc}(a/q)}|S_v-V|^2\,d\alpha\ll_v (X/Q)L^2 .
\tag{15}
$$

置 $B=X/(qQ)\ge1$。对单个 $\chi\bmod q$ 的和扣除 $\mathbf1_{\chi=\chi_0}\mathcal I_{X,v}(\eta)$，施以 §2 的显式公式，未归一化的零点项为
$-\sqrt X\sum_\gamma X^{i\gamma}\int v(u)u^{-1/2+i\gamma}e(yu)\,du$，$y=X\eta$。主特征用 ζ，并保留其极点主项。平凡零点和删素因子总误差在 $|y|\le B$ 上 $\ll_v 1+\log(2q)$，因为积分中的指数模为 $1$，每个 $p\mid q$ 在固定倍长窗口至多 $O_v(1)$ 个幂。取只依赖支撑的充分大常数 $K$。$|\gamma|>KB$ 时对 $\log u$ 分部积分，单个积分 $\ll_{A,v}(1+|\gamma|)^{-A}$，对 $|y|\le B$ 一致。其余零点对全实轴的 $y$ 用 Plancherel 得

$$
\int \frac{|v(u)|^2}{u}
  \left|\sum_{|\gamma|\le KB}(Xu)^{i\gamma}\right|^2du
\ll_v\sum_{|\gamma|,|\gamma'|\le KB}(1+|\gamma-\gamma'|)^{-2}
\ll_v B L^2 .
$$

末步用每个单位区间 $O(L)$ 个零点。换回 $d\eta=dy/X$ 恰消去 $\sqrt X$ 的平方。高零点尾在 $|y|\le B$ 的平方积分也为 $O_v(BL^2)$。这就给出每个特征在 $|\eta|\le1/(qQ)$ 的误差平方积分 $O_v(BL^2)$。将 $e(an/q)$ 在单位群上展开，系数平方和为 $1$，主特征系数为 $\mu(q)/\varphi(q)$。Cauchy 后求和至多损失 $\varphi(q)$，非单位素数幂另为 $O_v(\log(2q))$，得到 (15)。此步只用零点的一阶局部计数。

**第二步，区间长 $H$ 如何进入。** 有 $\int_0^1 |S_v+V|^2\ll_v XL$。其中 $S_v$ 用 Parseval 与 $\sum_{n\ll_v X}\Lambda(n)^2\ll_v XL$，$V$ 用 $\int_{\mathbb R}|I_v|^2\ll_v X$ 和 $\sum_{q\le Q}\mu(q)^2/\varphi(q)\ll\log(2Q)$。后者也可由下述平均欧拉函数估计取得。对任意支撑于 $\mathcal I$ 的系数 $b_n$，记 $K_b(\alpha)=\sum b_ne(n\alpha)$。每弧长至少 $1/Q^2$，故在各弧上取 $|K_b|$ 的最大值有

$$
\sum_{\rm arcs}\sup_{\rm arc}|K_b|^2\ll H\sum_n|b_n|^2 .
$$

证明时从频率中减去 $\lfloor X\rfloor$，然后在每个最大点旁长度 $1/H$ 的小区间用一维不等式 $\sup |K|^2\ll H\int|K|^2+H^{-1}\int|K'|^2$。这些小区间重叠次数有界（相隔一条完整弧的最大点相距至少 $1/Q^2$），导数的 $L^2$ 范数至多 $O(H)\|K\|_2$。所以 (15) 给
$\int |S_v-V|^2|K_b|^2\ll_v (X/Q)L^2H\sum|b_n|^2$。对 $(S_v-V)(S_v+V)\overline{K_b}$ 用 Cauchy，再作有限维对偶，得

$$
\sum_{n\in\mathcal I}|\widehat{S_v^2-V^2}(n)|^2
\ll_v X^2\sqrt H\,L^3,\qquad
\widehat f(n)=\int_0^1 f(\alpha)e(-n\alpha)d\alpha .
\tag{16}
$$

**第三步，恢复完整奇异级数。** 为免忽略弧的边缘，用周期函数
$U(\alpha)=\sum_{q\le Q}\mu(q)^2\varphi(q)^{-2}\sum_{a\bmod q}^{*}\sum_{j\in\mathbb Z}\mathcal I_{X,v}(\alpha-a/q-j)^2$
代替 $V^2$。其第 $n$ 个系数恰为 $X(v*v)(n/X)\mathfrak S_Q(n)$，其中
$$
\mathfrak S_Q(n)=\sum_{q\le Q}\frac{\mu(q)^2 c_q(n)}{\varphi(q)^2},
\qquad c_q(n)=\sum_{a\bmod q}^{*}e(an/q).
$$
每个未被 $V^2$ 选中的中心，其距离 $|\beta|$ 至少为 $1/(2qQ)$。由 $\mathcal I_{X,v}(\beta)\ll_{A,v}X(1+X|\beta|)^{-A}$，取出两次衰减，可将其贡献界为 $O_v(Q^2(q/\varphi(q))^2(1+X|\beta|)^{-2})$。各中心相距至少 $Q^{-2}\ge X^{-1}$，后一衰减因子的和为 $O(1)$。用 $q/\varphi(q)\ll\log(2q)$ 得 $\|U-V^2\|_\infty\ll_v Q^2 L^2$，故其所有 Fourier 系数平方和 $\ll_v Q^4 L^4\ll X^2\sqrt H L^3$。

对偶数 $n$，完整 Ramanujan 级数的 Euler 乘积即 §3 的 $\mathfrak S(n)$。尾项可在同一短区间处理。对无平方因子的 $q$ 写 $q=db$，$d=(q,n)$，则系数是 $\mu(b)/(\varphi(d)\varphi(b)^2)$。于是

$$
|\mathfrak S(n)-\mathfrak S_Q(n)|
\ll\sum_{d\mid\operatorname{rad}(n)}\frac{\min(1,d/Q)}{\varphi(d)}
\ll n/\varphi(n)\ll L .
$$

这里 $\sum_{b>B}\mu(b)^2/\varphi(b)^2\ll1/B$，$B\ge1$。所用初等均值可由
$(m/\varphi(m))^2=\prod_{p\mid m}(1+O(1/p))$ 展开并数倍数得到 $\sum_{m\le t}(m/\varphi(m))^2\ll t$（展开后的平均乘积由 $\prod_p(1+O(1/p^2))$ 控制）。分部求和亦得 $\sum_{d\le t}1/\varphi(d)\ll\log(2t)$ 及 $\sum_{d>t}1/(d\varphi(d))\ll1/t$。短区间内 $d$ 的倍数至多 $H/d+1$，分别在 $d\le Q$ 和 $Q<d\le2X$ 求和，尾项绝对值之和 $\ll (H/Q)\log(2Q)+L$。再乘逐点上界 $O(L)$，平方和 $\ll\sqrt H L^3$。这一步允许将 (16) 的主项由 $\mathfrak S_Q$ 换成 $\mathfrak S$，保留对数指数 $3$。

**第四步，恢复随 $N$ 变化的权。** 对固定 $v$ 已得
$\sum_{N\in\mathcal I,\ 2\mid N}|\widehat{S_v^2}(N)-X(v*v)(N/X)\mathfrak S(N)|^2\ll_v X^2\sqrt H L^3$。
置 $v_t(u)=w(u/t)$，$1\le t\le2$，把绝对值内的差写为 $E_N(t)$。所有支撑和所用有限阶导数界均一致。$\partial_t E_N$ 是 $v_t,\dot v_t$ 的双线性误差的两倍，以 $v_t+\dot v_t$ 和 $v_t-\dot v_t$ 的二次式作极化，同一界亦适用。对每个 $N$ 用
$\sup_{1\le t\le2}|E_N(t)|^2\ll\int_1^2(|E_N|^2+|\partial_t E_N|^2)dt$，再求和，就可合法地选 $t=N/X$。此时 $X(v_t*v_t)(N/X)=Nc_w$。移除非单位素数幂每个 $N$ 只损失未归一化的 $O_w(L^2)$，因为其底素数整除 $N$。除以 $N$ 得 (14) 第一式。由 (1) 及 $\theta_N\le1$ 得第二式，转换误差的平方和可吸收进右端。

**[已证] 三个不同的结论。**

1. **每个区间内几乎全部。** 由 (14)，$H/L^6\to\infty$ 足以使归一化的均方误差 $o(1)$。取 $\epsilon_w=c_w C_2/2$，在 $Z_{\rm off}\le T_N^0+\epsilon_w$ 的每个偶数处，(14) 第二式的被平方量绝对值至少是 $\epsilon_w$。所以这一门槛附近或以下的偶数至多 $O_w(\sqrt H L^3)$ 个，窗口无真素数表示亦在其中（充分大 $X$）。这是一个充分长度，未给出最短长度。
2. **全局例外集。** 取 $H=X$，每个二进区间上窗口例外至多 $O_w(\sqrt X L^3)$。逐段求和，得到普通哥德巴赫例外数 $E(X)\le E_w(X)\ll_w X^{1/2}(\log(2X))^3$。这里的输入是 (15) 与区间 Fourier 二次均值，推导中没有调用目标例外集界。这也解释了为什么对 $N$ 的一阶平均或 CLLR 的无符号主项无法完成这项自检。[Goldston 的 1992 年结果及其书目，Languasco–Perelli §5](https://www.research.unipd.it/bitstream/11577/122141/1/%5B3%5D.pdf#page=12)
3. **每个区间至少一个。** 单就存在而言，RH 已给 $H\ge C_w L^2$。取 $w(u_0)>0$，选一个 $y/X$ 在 $u_0$ 附近、长度 $\asymp_w X$ 的区间。令 $h=H/2$，先取 $H=C_w L^2=o(X)$。若 $(y,y+h]$ 与 $(X-y,X-y+h]$ 都有素数，它们的和 $N$ 就在 $\mathcal I$，允许两素数相等，且 $p/N,p'/N$ 位于 $w>0$ 处（用对称性和连续性）。若全无表示，每个 $y$ 至少对应一个空素数区间。于是两个短区间 $\vartheta$ 增量减去 $h$ 的平方积分之和 $\gg_w Xh^2$，而 RH 下 Selberg 积分给 $\ll hX L^2$，足够大的 $C_w$ 产生矛盾。更长区间含有这样一个子区间。此结论只管存在。(14) 才控制偏离预测的个数。[Goldston，式 (2)–(4)](https://doi.org/10.1017/S001708950000937X)

## 6　逐点结构能给出的恒等式与单侧界

### 6.1　奇扭转、混合内积和导子

**[已证]** 在 $\mathcal U_N=(\mathbb Z/N\mathbb Z)^\times$ 上置 $Ra(r)=a(-r)$、$T_\eta a(r)=\eta(r)a(r)$。任何奇特征 $\eta$ 都满足 $RT_\eta=-T_\eta R$，且 $A_\chi(T_\eta a)=A_{\chi\eta}(a)$。于是它交换两个投影，保持 $D$ 并使反射相关 $G$ 变号。任意 $N>2$ 都有奇特征（对偶群分离 $-1$ 和 $1$）。一个预先指定的小导子必须整除 $N$ 才能提升到这里。$4\mid N$ 可用 $\chi_{-4}$。若 $p\mid N,\ p\equiv3\bmod4$ 可用模 $p$ 的二次特征。$N=2p,\ p\equiv1\bmod4$ 仍有奇特征，但没有奇二次特征。不同 $p$ 的 $2p$ 全族没有共同的固定奇小导子。去掉主特征会从这一置换中另删 $\chi_0$ 与它的配偶 $\eta$。

函数方程与共轭强制 $\Gamma_{\bar\chi}=-\Gamma_\chi$、$A_{\bar\chi}=\overline{A_\chi}$，共轭保持奇偶性。扭转本身改变各个素数的 Euler 因子，导子也可能改变。它不给出 $\Gamma_{\chi\eta}$ 与 $\Gamma_\chi$ 的逐零点配对。可以证明的跨族关系如下。对本题实 $a$、任意奇 $\eta$，

$$
\begin{split}
\frac1\varphi\sum_\chi\chi(-1)A_{\chi\eta}\overline{A_\chi}
    &=\sum_r a(r)a(-r)\eta(r)=0,\\
\frac2\varphi\sum_{\chi(-1)=\pm1} A_{\chi\eta}\overline{A_\chi}
    &=L_\eta,\qquad L_\eta=\sum_r a(r)^2\eta(r)
            \ll_w N^{-1/2}\log^2(2N).
\end{split}
\tag{17}
$$

第一行由正交后配对 $r,-r$ 得出。无符号的全族平均正好为 $L_\eta$，故两个半族的归一化内积相等。最后的界把 $\Lambda^2$ 换成 $\Lambda\log n$，高次幂代价为 $O_w(N^{-1/2}\log N)$。对 $w^2,w^2\log u$ 两个权用非主特征的 (7)。这给出复振幅的逐模近正交性。两向量即使严格正交，它们的范数差也可以为零或取任一符号。

**[已证]** 导子子族还能给出一个精确的核对。若 $d\mid N,\ d\ge N/3$，在原单位窗口上 $d\mid n+m$ 只可能 $n+m=N$。故
$$
\sum_{d_\chi\mid d}\chi(-1)|A_\chi|^2
=\varphi(d)\sum_{n+m\equiv0\bmod d}a(n)a(m)=\varphi(d)G .
\tag{18}
$$
取 $N=2^e,\ e\ge3,\ d=N/2$，导子等于 $N$ 与导子整除 $N/2$ 的两组各承担总净差的恰好一半。在 $N=2p$ 上 $d=p$ 已取到全体。若把 $d$ 大幅降低，新的和族 $n+m=kd$ 会被一同计入，非负性只给目标 $G$ 的上界。

### 6.2　正定性给了什么

**[已证]** 以计数测度作内积，$\Pi_\pm=(1\pm R)/2$。有
$D\pm G=2\|\Pi_\pm a\|^2$。特别地，令 $Z_A=N^{-1}\sum_{\chi\ne\chi_0}\chi(-1)|A_\chi|^2=Z+e_N$，则
$$
 Z_A+m_N+\theta_N D
=\tfrac12\theta_N\sum_{r\in\mathcal U_N}|a(r)+a(-r)|^2 .
\tag{19}
$$
这是一个显式半正定二次型。$R$ 在每个反射二元轨道上有特征值 $+1,-1$，所以加标量 $cI$ 要对所有向量半正定，必须 $c\ge1$。即使另外加入主特征的秩一投影，奇子空间仍在。若只限非负 $a$，则 $G\ge0$，但每个轨道只取一端就能令 $G=0$。另一个真正的正定核 $1/(u+v)=\int_0^\infty e^{-yu}e^{-yv}\,dy$ 给出 $\kappa_w\ge0$，其贡献已全部记入 (5)。两项正定性都给不出 $P^-=D-G\le D-\epsilon_w/\theta_N$。

**[已证] 一个检验这些界的模型。** 即使把 (17) 的数值上界、主特征的质量和全部单特征的 GRH 级界一起加上，仍可有 $G=0$。以下仅为有限向量的存在性结论。取充分大的 $N=2p$，令 $L=\log N$、$M=L+J_w/c_w$。每个单位反射轨道独立以 $4/M$ 概率启动，再等概率选一端 $r$，放入 $a'(r)=Mw(r/N)/\sqrt N$，其余置零。始终 $G(a')=0$。每端边际概率是 $2/M$，单位为奇数且剔除 $p$，从而 $\mathbb E A'_0=\sqrt N I_w+O_w(N^{-1/2})$，$\mathbb E D'=c_wL+J_w+O_w(L/N)$。

非主 $\chi$ 的 $\mathbb E A'_\chi=O_w(1)$。确切地，去掉偶数可用全和减去 $n=2m$ 的和。模 $p$ 的光滑完备化与大小 $\sqrt p$ 的本原 Gauss 和，把这两条长度 $\asymp p$ 的光滑特征和分别界为 $O_w(\sqrt p)$。各轨道的独立贡献给 $\operatorname{Var} A'_\chi\ll_w L$，单次跳跃 $O_w(L/\sqrt N)$。对实虚部用 Bernstein 不等式取阈值 $K_w L$ 并对所有特征并集，即以趋于一的概率同时有 $|A'_\chi|\ll_w L$（非主）和 $A'_0=\sqrt N I_w+O_w(L)$。另有 $\operatorname{Var}D'\ll_w L^3/N$。对每个奇 $\eta$，$L'_\eta=\sum_r |a'(r)|^2\eta(r)$ 的期望因反射对称恰为零，方差 $\ll_w L^3/N$，单次跳跃 $O_w(L^2/N)$。同一不等式及并集给出同时 $|L'_\eta|\ll_w L^2/\sqrt N$。由该方差界可同时选到 $D'=c_w L+J_w+o(1)$。再整体缩放使 $A'_0=\sqrt N I_w$，对 $D'$ 的改变量仅为 $O_w(L^2/\sqrt N)$。这样连整数对角的常数项也能复现。这个构造复现所列不等式。它没有声称复现 $\Lambda$ 的 Euler 乘积或所有算术级数定理。因而它排除了单靠这些不等式完成逐点证明的可能性。

### 6.3　E3 能判别哪些想法

**[启发]** “亏损均匀弥散在所有特征上”说得过强。最大 $2p$ 样本 $N=10\,007\,902$ 的光滑权中，含主特征的一对就占总净差的 $37.49\%$。去首对后，为收集剩余净差的 $90\%$，仍需要按绝对差排序的 $33.93\%$ 配对。正差配对约 $52.79\%$。相邻指标复振幅相关的模仅 $0.001259$。这些量分别测量范数差、集中度和内积。它们不支持逐对同号或“只找一个异常小导子”的解释，与 (17) 及许多普通特征共同贡献相容。E3 的配对依赖原根。均值预设为观测值的指数模型本身不能预测净差符号。不同导子组也受 (18) 的强制关系约束。[E3，§§2–5](../experiments/E3-character-energy/RESULTS.md)

### 6.4　保留单个 $N$ 的一个测试

**[已证]** 取非零、非负、满足 $v(u)=v(1-u)$ 的 $v\in C_c^\infty(\{w>0\})$，另取非负光滑 $\eta(c)$，支撑在 $1$ 的小邻域并归一化 $\int\eta(c)\,dc/c=1$。把邻域取得足够小，使 $c\,\operatorname{supp}v\subset\{w>0\}\cap(1/3,2/3)$。在同一个模数上用 $x=cN$。由 §2 的正交公式，这整个平均只计 $n+m=N$。零点非对角核多了乘子
$$
K_\eta(\Delta)=\int\eta(c)c^{i\Delta}\,dc/c,\qquad \Delta=\gamma_j-\gamma_k .
$$
精确地，用 $v$ 定义 $Z_{\rm off}^{v}(N;c)$，其中仅相位的底数改为 $cN$，外部仍除以 $N$。写 $\langle f\rangle_\eta=\int f(c)\eta(c)\,dc/c$，则
$$
\left\langle Z_{\rm off}^{v}(N;c)\right\rangle_\eta
+ I_v^2\langle c\rangle_\eta-\tfrac12\theta_N\kappa_v
=\theta_N\left\langle
 \frac1{cN}\sum_{\substack{n+m=N\\(nm,N)=1}}\Lambda(n)\Lambda(m)
        v(n/(cN))v(m/(cN))\right\rangle_\eta+o_{v,\eta}(1).
\tag{20}
$$
此处 $I_v=\int v$，固定 $v,\eta$。这是因为主特征能量除以 $N$ 给 $c I_v^2+O_v(N^{-1/2})$，(5) 与相位无关。若 (20) 左边逐点有固定正下界，高次幂可一致删去，所得是同一 $N$ 在原窗口内的真素数表示。$K_\eta$ 在大 $|\Delta|$ 速降，$K_\eta(0)=1$，对小间距没有这种收益。这里平均的 $\alpha$ 宽度为 $O(1/\log N)$。即使临界点以下每个固定 $\alpha$ 的次级渐近都已知，仍不能补全这个平均。

**[已证]** Gou–Wang–Xu 的预印本 §3.1 给出一种真正区分奇偶的函数方程恒等式。对同一导子的本原特征，若 $R_0,R_1$ 是两族的 $2/2$ 比值和，未带符号者为 $R=R_0+R_1$，反射两个分子移位后为 $R^\vee=h_0R_0+h_1R_1$，$h_a$ 是相应 Gamma 因子乘积。共轭根数相消，故 $R_0-R_1=(2R^\vee-(h_0+h_1)R)/(h_0-h_1)$，取分母非零的移位。该文估计这个表达式时，逐导子使用额外的统一 Ratios 假设。两个虚部反号时反演系数可按 $\cosh(\pi T)$ 增长，紧支撑光滑权的 Mellin 速降只保证任意负幂。[Gou–Wang–Xu，假设 1.1、§§3.1–3.2，尤其 (3.3)–(3.7)](https://arxiv.org/html/2611.18825v1#S3.SS1)

**[草稿]** 一个具体目标是对反射和原和的**联合误差**先作 (20) 的积分，再争取单侧常数。逐项先取绝对值会损失它们可能的抵消。在第二因子取共轭的 Mellin 变量下，虚部 $(T,-T)$ 恰落在 $\Delta\simeq0$ 的方向，$K_\eta(0)=1$。尚无估计同时控制这两项。具体地，令 $J_{v,\eta}=\langle\int v(u)v(1/c-u)\,du\rangle_\eta>0$（取 $\eta$ 在 $1$ 附近有正质量）。(20) 的 HL 中心是 $\theta_N\mathfrak S(N)J_{v,\eta}$。若能将“中心减实值”逐模上界做到 $C_2J_{v,\eta}/2$，便有固定的正余量。

**逐条障碍检查。** 下表沿用 B1–B6 的含义。[障碍表，§3](../notes/01-landscape.md)

| 路线 | B1 对数与 B3 联合信息 | B2 假素数与 B4 孪生素数 | B5 复杂度与 B6 概率 |
|---|---|---|---|
| 单个奇扭转、导子分层 | (17) 控制线性内积，(18) 重复同一 $G$，均不能确定范数差的常数 | 正交恒等式对 Liouville 奇偶筛权照旧。固定差 $2$ 没有可隔离该关系的同尺度模数 | 都是有限 Fourier 恒等式。E3 只检验样本 |
| 半正定与单特征界 | (19) 的代价是 $D\asymp\log N$。逐特征界容许 §6.2 的零相关例子 | 选半轨道就破坏严格正性。素数与假素数均服从同一矩阵不等式。固定差的移位亦无普遍正下界 | 概率构造只用于证明某个有限反模型存在，未对真实素数作概率推断 |
| 短平均 | (16) 的频率正交赢得 $\sqrt H$，到 $H=1$ 只剩不足以定号的界 | 用了真实素数和的 GRH 显式公式。任意 Type I 权无权自动引用。差问题的类似平均须让差值变动 | 给出确定性计数及适用长度 |
| 同模平滑与反射比值 | (20) 保留目标 $N$。小间距和反射后放大的误差仍须同时定号 | 比值恒等式依赖真实 $L$ 函数。只保留单素数边际又会通过假权检验。孪生素数没有 $n+m=N$ 的单模选择，须重新构造固定差的投影 | 所求是明确核上的确定性不等式。模型只能提供候选中心 |

## 7　八个 $2p$ 的全特征实验

**[启发]** 采用 E3 的 $w(u)=\exp[-1/(1-(6u-3)^2)]$（$|6u-3|<1$，其余置零）。从 $9400,9600,9800,10000,10008,10200,10400,10600$ 各取第一个不小于它的素数，因而包含已有零点数据的 $p=10009$。正号 FFT 给出模 $2p$ 的全部 $p-1$ 个 $A_\chi$。非主特征全部由导子 $p$ 本原特征诱导。对每个非主振幅用 (7) 补回平凡零点积分和可能的一项 $2^j$，得到**完整谱和** $B_\chi$ 的数值，无须对上万个特征逐一截断零点。整数侧独立计算 $G$，脚本逐模检查 $m_N+Z_A=\theta_NG$，再直接枚举真素数对核对有限判据 (8)。对这些模数，显然已有的 $p+p$ 正是单位窗口剔除的自配对，表测量的是剩余相关及谱分解。

求积得到
$$
I_w^2=0.00547584746654,\quad c_w=0.02218102014083,\quad
\kappa_w=0.00552506565884,\quad
(\Psi_0,\Psi_1)=(0.00347923265606,\ 0.00900429831490).
$$
除二维核直接求 $\kappa_w$ 外，两项 $\Psi_a$ 各自独立由实积分求得。取 $b=1/4+a/2$，用 digamma 的积分表示，
$$
\Psi_a=c_w\psi(b)+\int_0^\infty
\frac{e^{-by}\{c_w-H_w(y/2)\}}{1-e^{-y}}\,dy.
$$
$H_w(x)=e^{x/2}\int w(u)w(e^xu)\,du$。在 $y=2\log2$ 外相关为零，脚本对尾积分用收敛几何展开，并比较两种 Gauss–Legendre 阶数。另在实轴上直接计算 $h(t)\Re\psi(b+it/2)$ 的积分，作为第二种求积方法。表中 $Z_{\rm off}^{\rm HL}=c_w\theta_N\mathfrak S(N)-I_w^2-Z_{\rm diag}(N)$ 保留有限导子修正。最后一列为实测减此预测。相应 $Z^{\rm HL}$ 在这八行均为 $0.009167215$（显示精度）。

| $p$ | $N$ | $Z$ | $Z_{\rm diag}$ | $Z_{\rm off}$ | $Z_{\rm off}^{\rm HL}$ | 差 |
|---:|---:|---:|---:|---:|---:|---:|
| 9403 | 18806 | 0.009644568 | −0.001390745 | 0.011035313 | 0.010557960 | +0.000477353 |
| 9601 | 19202 | 0.008100139 | −0.001390574 | 0.009490713 | 0.010557789 | −0.001067076 |
| 9803 | 19606 | 0.009215460 | −0.001390405 | 0.010605865 | 0.010557621 | +0.000048245 |
| 10007 | 20014 | 0.009002607 | −0.001390242 | 0.010392849 | 0.010557457 | −0.000164608 |
| 10009 | 20018 | 0.010769207 | −0.001390240 | 0.012159447 | 0.010557456 | +0.001601992 |
| 10211 | 20422 | 0.008055650 | −0.001390085 | 0.009445734 | 0.010557300 | −0.001111566 |
| 10427 | 20854 | 0.006754799 | −0.001389924 | 0.008144723 | 0.010557139 | −0.002412416 |
| 10601 | 21202 | 0.008970114 | −0.001389799 | 0.010359913 | 0.010557015 | −0.000197101 |

只用 (10) 的渐近对角时，非对角预测在 $0.01054833$–$0.01054836$ 之间，反例门槛约为 $-0.00409472$。把 $A_\chi$ 直接代替 $B_\chi$ 会将 $Z$ 高估 $1.53$–$2.55$ 个 $10^{-6}$。对角与导子补项有明确效果，样本的 HL 偏差则明显更大。[逐模全精度 CSV](../experiments/T1-M5/results.csv)

以 E3 保存的双侧零点作独立核对。$p=10009$、$|\gamma|\le360$ 时，$k=1,2,17$ 的 (2) 减去截断对角和分别为 $4.962,4.914,4.932$ 个 $10^{-11}$。因此能复现题述的数量级，更准确的取整为 $5\times10^{-11}$。相比之下，振幅 $|B_\chi-B_{\chi,360}|$ 分别为 $8.14\times10^{-6},1.01\times10^{-5},5.09\times10^{-6}$。这些是已有零点表的浮点复算，零点搜索的完备性与截断尾没有区间认证。[零点核对 CSV](../experiments/T1-M5/zero_check.csv) · [可复现脚本](../experiments/T1-M5/offdiagonal.py)

在项目根目录运行即可重建两张 CSV。

~~~bash
OPENBLAS_NUM_THREADS=1 python -B experiments/T1-M5/offdiagonal.py
~~~

## 结论

**[已证]** 对角由 (2)–(5) 完全确定。$\kappa_w$ 与 Beta 和族共享连续卷积 $C$，对应不同的积分与采样。窗口内无表示的充要条件是 (8) 中 $Z_{\rm off}=T_N$。固定模在正端点可证两族主项为 $1$，一项大小为 $2\mathfrak S(N)/\log N$ 的归一化间距区分 HL 中心与反例门槛。短区间均方 (14) 恢复 $E(X)\ll\sqrt X\log^3X$，并把同样的界施加于靠近门槛的模数。

**[已证]** 固定奇扭转给出了 (17) 的去相关，导子分层给出了 (18) 的精确份额。两者都允许 $G=0$。平移反射二次型得到的半正定性至多要求 $G\ge-D$，非负权可再给 $G\ge0$。§6.2 的反模型甚至保留逐特征界和所有奇扭转的内积界。仅靠这些输入逼出严格正下界是死路。把模数平均的 $|\alpha|<2$ 平台、或 (1) 的 $o(1)$ 等式，直接读成逐点存在性，同样没有逻辑依据。

**[草稿]** 最值得尝试的是 (20) 的一个固定同模测试向量。对每个本原导子保留比值公式中反射项与原项的联合误差，作混合移位导数，合并导子并在原窗口的小尺度范围积分，试证总误差在不利方向小于该测试的 HL 主项一个固定正量。最先要处理的是反号虚部的指数放大和 $K_\eta(0)=1$ 留下的小间距。若这两处只能分别取绝对值，此方案就没有逐点收益。

**[启发]** 在仅有题设 RH、GRH 和现有筛法、对相关工具的条件下，我给这条路线在一年内证出“所有充分大偶数的窗口内有表示”的概率 **低于 1%**。这个数字是对研究路线的判断。八个样本与例外集界都不能校准它。
