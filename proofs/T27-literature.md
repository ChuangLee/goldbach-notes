# T27　单位根处的赋值与不确定性的文献核对

“原文”指读到了作者正文中所列的位置，页码和编号从所链接的版本。“复述”指已读的材料在陈述另一作者或经典结果。“摘要”限于只读到摘要的材料。下列主要对照均读到了正文。

## 1　同一条分析路线已有直接先例

**[已知定理+出处] 原文。** Daniel Kriz、Asbjørn Christian Nordentoft，《Horizontal $p$-adic $L$-functions》，§2 式 (2.1)–(2.3)，把 $\mathbb Z_p$ 上非零的 $\mathbb Z_p$-值测度 $\nu$ 变为 Amice 幂级数 $F$，在连续特征 $\psi$ 处的值即 $F(\psi(1)-1)$。他们用 Weierstrass 预备写 $F=p^\mu P_\lambda U$，得有限多个特征零点。当特征的精确阶 $p^m$ 足够大时，得到 $v_p(\nu(\psi))=\mu+\lambda/\varphi(p^m)$，这里 $v_p(p)=1$。这已经把预备多项式用于有限阶 Fourier 值，并读出靠近开圆盘边界各层的一般值。本题的有限和对应 $\mathcal O$-值测度 $\sum_{x=0}^{M-1} f(x)\delta_x$。[Kriz–Nordentoft，pp. 7–8](https://arxiv.org/pdf/2310.20678#page=7)

**[已知定理+出处] 原文。** 同文命题 2.7 已经比较**有限阿贝尔群上不同 Fourier 系数的赋值**。若 $\nu=\sum_x b_x[x]$，平凡特征处的值满足 $v_p(\nu(1))<v_p(|G|)+\min_x v_p(b_x)$，则某个非平凡 $\chi$ 有 $v_p(\nu(\chi))\le v_p(\nu(1))$。证明用特征正交性与强三角不等式。定理 2.8 在交换 pro-$p$ 群中沿有限特征子群和平移考察接近最小赋值的特征，定理 2.19 给横向测度在特定假设下的 $\mu,\lambda$ 公式。另一个实例是 Lei、Pollack、Pratap 在椭圆曲线的 Mazur–Tate 元上，用预备定理计算高导子特征值的赋值，见式 (4.1)。[Kriz–Nordentoft，§§2.3、2.5](https://arxiv.org/pdf/2310.20678#page=12) · [Lei–Pollack–Pratap，p. 15](https://arxiv.org/pdf/2412.16629#page=15)

**[已知定理+出处] 复述，已核教材正文。** Rodrigues Jacinto、Williams 的《An introduction to $p$-adic $L$-functions》定义 2.10、定理 2.11 给出 $\mathcal O_L$-值测度的 Amice 变换，附录 C 命题 C.2 给出完备离散赋值系数环上的预备定理，次数为首个单位系数的下标。Newton 多边形各边斜率的相反数给出非零根的赋值，水平长度给出相应重数，已核 Kedlaya 讲义 §11.1 中定理 11.1.4 后的说明。平移多项式再用这一公式，就能读出根离指定中心的距离。同一中心的多边形给出的信息是半径与重数。[Rodrigues Jacinto–Williams，附录 C](https://warwick.ac.uk/fac/sci/maths/people/staff/cwilliams/lecturenotes/lecture_notes_part_i.pdf#page=65) · [Kedlaya，§11.1](https://kskedlaya.org/weil-cohom/chapter-11.html)

**[已知定理+出处] 原文。** W. A. Zúñiga-Galindo，《Computing Igusa’s local zeta functions of univariate polynomials, and linear feedback shift registers》，§4 式 (4.1) 后，从有理根的 $p$ 进展开建同余树。顶点的权重是落入其同余类的根的重数之和，再沿祖先路径累加。§§5–7 用这棵树求局部 zeta 函数，§8 用它数模 $p^j$ 的解。此处样本是剩余环的全部元素，论文的算法假定输入多项式在 $\mathbb Q$ 分裂。这给出了“根计数、路径累加、模幂计数”三步的具体先例。[Zúñiga-Galindo，§4](https://arxiv.org/pdf/math/0204360#page=7)

**[已知定理+出处] 复述。** P. Monsky，《On $p$-adic power series》（1981），定理 5.6 核到 Tateno–Ueki §3.2 命题 3.9 的复述。他们对半代数集内的 $p$ 幂挠点求 $v(F(\zeta-1))$ 的总和，给出其随层数的最终多项式表达。原式采用 $v(0)=0$ 的求和约定。另见 V. Serban 的原文定理 1.3(1)，讨论多变量形式环面上含无穷多个挠点的闭形式子概形。两者考察的是跨层的挠点结构。[Monsky 书目](https://doi.org/10.1007/BF01450672) · [Tateno–Ueki，§3.2](https://arxiv.org/pdf/2401.03258#page=12) · [Serban，定理 1.3](https://arxiv.org/pdf/1607.01428#page=2)

**[已知定理+出处] 原文。** Baker、Payne、Rabinoff 的《On the structure of nonarchimedean analytic curves》定理 5.15 给出非阿基米德曲线的斜率公式。在删去零、极点的曲线上，$-\log|f|$ 沿骨架分段仿射，分支方向的斜率由约化函数的阶给出。对直线上的多项式，本文沿球计算的截断根数有这个一般背景。本文的有限树还固定了来自分圆域的采样点与剩余域。[Baker–Payne–Rabinoff，定理 5.15、注 5.16–17](https://arxiv.org/pdf/1404.0279#page=21)

## 2　素数 Fourier 矩阵、约化与循环群不等式

**[已知定理+出处] 原文。** P. Stevenhagen、H. W. Lenstra Jr.，《Chebotarëv and his density theorem》（1996），期刊 pp. 28–29，作者长稿 pp. 5–6。Ostrowski 提出了单位根子式问题，文中把换到 $\mathbb Q_p(\zeta)$ 的想法归于 Chebotarëv。本次核到的是两位作者对这个证明的叙述。取 $\pi'=\zeta-1$，按列展开 $(1+\pi')^{r_i s_j}$。列中 $\binom{s_j X}{k_j}$ 的次数至多 $k_j$，迫使总次数小于 $\binom n2$ 的项全为零。恰在 $\binom n2$ 时，$k_j$ 必为 $0,\ldots,n-1$ 的置换。取首项再反对称化，系数为行、列两个 Vandermonde 乘积除以 $\prod_{j<n}j!$，是 $p$ 进单位。作者因此明确给出每个 $n$ 阶子式的赋值 $\binom n2$。所述证明用二项展开和行列式次数。[作者长稿](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf#page=5) · [期刊扫描本](https://websites.math.leidenuniv.nl/algebra/chebotarev.pdf#page=3)

**[已知定理+出处] 原文。** P. E. Frenkel，《Simple proof of Chebotarëv’s theorem on roots of unity》，引理 1、2 与主证明。原文引理 2 用求导归纳证明，特征 $p$、次数 $<p$ 时，非零点的重数严格小于非零系数个数。对一个假设的核向量清分母后，其多项式可除以指定单位根的全部线性因子。模 $1-\zeta$ 这些因子合并为 $(X-1)^{|I|}$。若列数也是 $|I|$，引理 2 迫使所有系数被 $1-\zeta$ 整除，除掉后反复下降。这已包含“真零点数转为模 $\pi$ 重数”的论证。[Frenkel，pp. 2–3](https://arxiv.org/pdf/math/0312398#page=2)

**[已知定理+出处] 原文。** S. Evra、E. Kowalski、A. Lubotzky，《Good cyclic codes and the uncertainty principle》。他们考察 $\mathrm{wt}(f)+\dim I_f$，其中 $I_f$ 是 $f$ 在 $F[X]/(X^p-1)$ 内生成的理想。引理 2.8(2) 给 $\dim I_f=p-\deg\gcd(f,X^p-1)$。命题 4.4 专门处理 $\operatorname{char}F=p$，此时最大公因式就是 $(X-1)^j$，结论为 $\mathrm{wt}(f)>j$。引理 4.5 将特征零情形特化到正特征，重量与理想维数都可不增，定理 4.6 得到特征零的支撑和界。作者明确追溯至 Frenkel 及 Goldstein–Guralnick–Isaacs，后者 §6 引理 6.5、6.6 也已核原文。这条“支撑、重数、特化”路线在素数阶有直接前例。[Evra–Kowalski–Lubotzky，§4](https://arxiv.org/pdf/1703.01080#page=9) · [Goldstein–Guralnick–Isaacs，§6](https://arxiv.org/pdf/math/0310169#page=21)

**[已知定理+出处] 原文。** T. Tao，《An uncertainty principle for cyclic groups of prime order》，引理 1.2 模 $\pi$ 特化，引理 1.3 求交错行列式除去 Vandermonde 后在全 $1$ 处的取值，推论 1.4 给等势限制可逆，定理 1.1 给普通复支撑下界及逆向实现。R. Meshulam，《An uncertainty inequality for finite abelian groups》（2006），定理 1.2 给相邻因子的线性插值。Meshulam 把普通支撑预算的真实极值记作 $\theta(G,k)$，把明示的插值下界记作 $u(n,k)$。证明用命题 1.3 的子群与商群分解及命题 1.4 的数值不等式。[Tao 原文](https://arxiv.org/pdf/math/0308286#page=3) · [Meshulam 原文](https://arxiv.org/pdf/math/0312407#page=2)

**[已知定理+出处] 原文，作者报告正文转录。** S. Delvaux、M. Van Barel，《Rank-deficient submatrices of Fourier matrices》，报告 TW 470，定理 10，式 (22)–(23)。作者的 Hamming number 在 $c p^r\le k<(c+1)p^r$ 时恰为 $(p-c+1)p^{a-r-1}$，其中 $1\le c<p$、$0\le r<a$。该数允许输入支撑至多 $k$。因此，关于普通支撑预算的精确阶梯已有出处。另核 Bonami–Ghobber 的 §1 对按“至多 $k$”定义的 $\theta$ 与“恰为 $k$”取等问题的区分。[TW 470，第 12–13 页](https://www.academia.edu/50129059/Rank_deficient_submatrices_of_Fourier_matrices) · [期刊版书目](https://doi.org/10.1016/j.laa.2008.04.043) · [Bonami–Ghobber](https://arxiv.org/pdf/1003.5060#page=3)

## 3　重根循环码与有限域 Fourier 变换

**[已知定理+出处] 原文。** J. L. Massey、D. J. Costello Jr.、J. Justesen，《Polynomial weights and code constructions》（1973），引理 1（p. 102）给 $\mathrm{wt}((X-c)^i)=\prod_\nu(i_\nu+1)$，其中 $c\ne0$、$i_\nu$ 为 $p$ 进位。定理 6.2（p. 108）及 6.1（p. 109）给出 weight-retaining 性质。若重数恰为 $i$，则任意非零多项式的系数重量至少是这个乘积，$(X-c)^i$ 本身取等。这是给定**精确重数**的最小重量。[Massey–Costello–Justesen，原刊扫描](https://www.isiweb.ee.ethz.ch/archive/massey_pub/pdf/BI419.pdf#page=8)

**[已知定理+出处] 原文。** G. Castagnoli、J. L. Massey、P. A. Schoeller、N. von Seemann，《On repeated-root cyclic codes》（1991），§III 引理 1，定理 1、式 (28)，pp. 338–340。原文先取各层的简单根码 $\bar C_t$，用 $P_t=\prod_\nu(t_\nu+1)$ 给候选距离 $P_t d(\bar C_t)$，证明其中某个候选值达到整码的最小距离。专门化到长度 $p^a$、生成元 $(X-1)^i$ 时，长度一的 $\bar C_t$ 在 $t<i$ 时是零码，在 $t\ge i$ 时为全空间。因此 $d_i=\min_{i\le t<p^a}P_t$。1973 年的结论也直接推出此式。两篇论文的这两个结果回答了“至少有一个重量至多 $k$ 的字”。给定重量恰为 $k$ 时还须确定该重量是否在码中出现。[Castagnoli 等，原刊扫描](https://www.isiweb.ee.ethz.ch/archive/massey_pub/pdf/BI433.pdf#page=3)

**[已知定理+出处] 原文。** S. Mattarei，《Root multiplicities and number of nonzero coefficients of a polynomial》，定理 2 以稀疏多项式的语言证明同一个数字乘积界。定理 4、推论 5 还按指定重量计数，假设次数 $n<p$，可覆盖本题的素数长度。例 6 特别说明当次数达到 $p$ 时，先前的计数论证会改变。[Mattarei，定理 2、4 与推论 5](https://arxiv.org/pdf/math/0512239#page=2)

**[已知定理+出处] 原文。** 精确重量在二元情形已有更细的计数工作。W. Pan、Z. Bao、D. Lin、F. Liu，《The linear complexity and 2-error linear complexity distribution of $2^n$-periodic binary sequences with fixed Hamming weight》（2016），§3 定理 1 及其推论按重量 $w$ 和线性复杂度 $L$ 统计序列。换成本题的记号，一个周期的生成函数是 $\bar F(X)/(1-X^{2^n})$，约去公因子后分母次数为 $L=2^n-\operatorname{ord}_{X=1}\bar F$。因此其二元计数直接涉及同一精确重量问题。一般素数的同式表述，本次查不到。[Pan–Bao–Lin–Liu，§3](https://freedisciplina.github.io/publications/2016.ICICS_The%20Linear%20Complexity%20and%202-Error%20Linear%20Complexity%20Distribution%20of%202%5En-Periodic%20Binary%20Sequences%20with%20Fixed%20Hamming%20Weight.pdf#page=4)

**[已知定理+出处] 原文。** T. Feng、H. D. L. Hollmann、Q. Xiang，《The shift bound for abelian codes and generalizations of the Donoho–Stark uncertainty principle》。§III 定理 3.2、3.3 从真零集构造独立集，界定码字的非零坐标数，定理 7.2 用支撑的平移稳定子加强支撑乘积界。所用 Fourier 变换定义在域上，特征为零或与群阶互素，单位根可取在扩域内。当 $j>1$ 时，商环 $\mathcal O/\pi^j$ 含有非零幂零元。[Feng–Hollmann–Xiang，§§III、VII](https://arxiv.org/pdf/1804.00367#page=6)

**[已知定理+出处] 原文。** M. Borello、P. Solé，《The uncertainty principle over finite fields》，§5 命题 2 假设 $(n,q)=1$，Mattson–Solomon 向量由 $\mathbb F_q$ 代数闭包中的 $n$ 次单位根求值得到。用 BCH 界证明重量乘积至少为 $n$。该文还区分强、弱版本。定理 1 的 $p>q+2$ 一档带有 MDS 猜想假设，注 3 在 $p>2q-2$ 给出相应的无条件结论，两处还要求 $q$ 不是模 $p$ 的原根。另见 Borello、Willems、Zini 在任意域的群代数中用乘法算子秩作替代量，定理 2.4 对非零 $f$ 给 $|\operatorname{supp}f|\operatorname{rank}(T_f)\ge |G|$。这些原文的重量和秩都没有逐个记录混合特征整环中 Fourier 系数的 $\pi$ 进阶。[Borello–Solé，§§3–5](https://arxiv.org/pdf/2007.04159#page=5) · [Borello–Willems–Zini，定理 2.4](https://arxiv.org/pdf/2202.12621#page=5)

**核查结论。** 有限阶特征的 Weierstrass 赋值、按根建赋值树、以重根次数约束稀疏性，以及循环群上的普通支撑阶梯，都分别有上述先例。本次核查的正文中，查不到把固定 $p^a$ 的每个特征值模 $\pi^j$ 的消失、各同余分支上离一般值的偏差、以及精确剩余重量极值同时写成本文形式的结果。这个结论只描述检索覆盖范围。
