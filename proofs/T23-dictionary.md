# T23 · gcd 关系的两张特征矩阵

令 $P=\prod_{q\le z}q$，乘积只取素数，$X=\mathbb Z/P\mathbb Z$，$U=X^\times$。关系用最大公因子 $e\mid P$ 编号，谱空间用加性字符的**精确阶** $d\mid P$ 编号，亦称导子。对角关系是 $e=P$，常数空间是 $d=1$。$P=1$ 时按单点空间、空乘积解释。

## 1　张量积、谱与交数

**命题 A（a–c）。** [已知定理+出处] gcd 关系构成对称交换平移结合方案，是各 $K_q$ 的二关系方案的直积。记邻接矩阵为 $A_e$，导子投影为 $E_d$。用 $\mathsf P_{d e}$ 表示第一特征矩阵，$\mathsf Q_{e d}$ 表示第二特征矩阵，则

$$
 A_e=\sum_{d\mid P}\mathsf P_{d e}E_d,\qquad
 P E_d=\sum_{e\mid P}\mathsf Q_{e d}A_e,\qquad
 \mathsf P_{d e}=c_{P/e}(P/d),\quad \mathsf Q_{e d}=c_d(e).
 \tag{1}
$$

其中 $c_v(t)=\sum_{a\bmod v}^{*}\exp(2\pi iat/v)$，星号表示互素，$c_1=1$。有序表示数 $\#\{(u,v)\in U^2:u+v=N\ \mathrm{in}\ X\}$ 等于交数

$$
 p_{1,1}^{(N,P)}
 =\prod_{\substack{q\mid P\\q\mid N}}(q-1)
  \prod_{\substack{q\mid P\\q\nmid N}}(q-2).
 \tag{2}
$$

**原文。** Hemmeter–Woldar，*Fusion schemes and partially balanced incomplete block designs*，定理 2.1 给出融合构造，§3 末明确写出循环群上按差的 gcd 分关系的方案。该文追溯到 Agrawal–Nair（1984），后者可核对的全文此次未查到。Coregliano–Jeronimo–Jones（ITCS 2022，作者完整版）明列张量积方案的逐坐标关系。Klotz–Sander，*Some Properties of Unitary Cayley Graphs*，式 (8)、(9) 及定理 16 的证明给出 (1) 中的邻接特征值，引理 5、定理 6 分别给出模任意 $n$ 的单位和计数和公共邻点解释。[Hemmeter–Woldar](https://combinatorialpress.com/article/ars/Volume%20031/volume-31-paper-27.pdf#page=5) · [张量积定义](https://www.ias.edu/sites/default/files/CoJeJo22.pdf#page=26) · [Klotz–Sander 原文](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/EJC/Volume_14/PDF/v14i1r45.pdf)

[已知定理+出处] Tóth–Haukkanen，*The discrete Fourier transform of $r$-even functions*，命题 2 式 (16)、(17) 给出只依赖 gcd 的函数的 Fourier 正反矩阵。把频率的 gcd 标号 $P/d$ 改写为精确阶 $d$，即为这里两张矩阵的标号。[命题 2 原文](https://emis.de/ft/40430#page=6)

**证明。** 由中国剩余定理，$x\mapsto(x_q)_{q\mid P}$ 是 $X$ 到各 $\mathbb Z/q$ 的乘积的加法同构。恰在 $q\mid e$ 的坐标上 $x_q=x'_q$。在第 $q$ 个坐标写 $I_q$ 为恒等矩阵，$J_q$ 为全一矩阵，$D_q=J_q-I_q$。于是

$$
 A_e=\bigotimes_{q\mid P}M_q(e),\qquad
 M_q(e)=\begin{cases}I_q&q\mid e,\\D_q&q\nmid e.\end{cases}
$$

这些对称零一矩阵非空、两两支撑不交、和为 $J_P$，且 $A_P=I_P$。局部乘法由恒等元和
$D_q^2=(q-1)I_q+(q-2)D_q$ 给全。张量积的乘法逐坐标进行，故 $A_eA_f=\sum_g p_{ef}^g A_g=A_fA_e$，系数是局部非负整数的乘积。矩阵乘积的 $(x,x')$ 元正好数中间字，故这些系数满足交数公理。各关系由差决定，平移保关系。

局部常数与零和投影为 $J_q/q,\ I_q-J_q/q$。分别在 $q\nmid d,\ q\mid d$ 取这两个投影所得张量积即 $E_d$。它们非零、正交且和为恒等矩阵，和 $A_e$ 张成同一个 $2^{\omega(P)}$ 维代数（每个局部换基可逆），因而本原。字符 $\exp(2\pi i kx/P)$ 所在分量为 $d=P/(k,P)$，重数为 $\varphi(d)$。在该字符上，$A_e$ 的特征值为
$\sum_{(h,P)=e}\exp(2\pi ikh/P)=c_{P/e}(k)$。对平方自由 $v$，CRT 以及素模几何级数给

$$
 c_v(t)=\prod_{q\mid v}\big(q\,\mathbf1_{q\mid t}-1\big).
 \tag{3}
$$

故 $c_{P/e}(k)=c_{P/e}(P/d)$。将精确阶 $d$ 的字符投影相加，核为 $P E_d(x,m)=c_d(x-m)$，等于 $c_d(e)$ 当 $(x-m,P)=e$。这证明两个换基式，也给出 $\mathsf P\mathsf Q=\mathsf Q\mathsf P=P I$。$A_e$ 的价数为 $\varphi(P/e)$。

$(A_1^2)_{0,N}$ 数中间字 $u$，第二个单位唯一地等于 $N-u$。在坐标 $q$ 要避开 $0,N\bmod q$，禁值相合时剩 $q-1$ 个，否则剩 $q-2$ 个。CRT 相乘得到 (2)，包括 $N=0\bmod P$ 的对角情形。有限计数除以 $P$ 是有限局部密度，构造通常的奇异级数还涉及归一化与极限。证毕。

## 2　外分布、MacWilliams 谱坐标与 Legendre 筛

**命题 B（d 的精确版本，草稿，待独立审稿）。** 任给权 $f:X\to\mathbb C$ 和字 $x$，写

$$
 B^f_{x,e}=(A_ef)(x),\quad
 D_d^f(x)=(B^f\mathsf Q)_{x,d},\quad
 M_v^f(x)=\sum_{m\equiv x\ (v)}f(m),\qquad v\mid P .
$$

真正的外分布谱变换为 $D_d^f(x)=P(E_df)(x)$。整除统计 $M_v^f$ 是这些谱坐标在因子格上的累加，双向换基为

$$
 vM_v^f(x)=\sum_{d\mid v}D_d^f(x),\qquad
 D_d^f(x)=\sum_{v\mid d}\mu(d/v)\,vM_v^f(x).
 \tag{4}
$$

对同一组 $f,x$ 取 $B,D,M$，Legendre 恒等式的 MacWilliams 表达式为

$$
\begin{split}
 F(y):=\sum_{e\mid P}B_{x,e}y^{\omega(e)}
 &=\sum_{v\mid P}(y-1)^{\omega(v)}M_v\\
 &=\frac1P\sum_{d\mid P}D_d\,(y-1)^{\omega(d)}
                 \prod_{q\mid P/d}(q+y-1),\\
 B_{x,1}=F(0)&=\sum_{v\mid P}\mu(v)M_v
     =\frac1P\sum_{d\mid P}\mu(d)\varphi(P/d)D_d .
\end{split}
\tag{5}
$$

**证明。** 式 (1) 给出 $D_d=\sum_m f(m)c_d(x-m)$。恒等式 $\sum_{d\mid v}c_d(t)=v\mathbf1_{v\mid t}$ 可由 (3) 逐素数相乘得到。乘 $f(m)$ 再求和即得 (4) 第一式，Möbius 反演给出第二式。对每个 $m$ 展开 $\prod_{q\mid P}[1+(y-1)\mathbf1_{q\mid x-m}]$，得到 (5) 第一行。代入 (4)，固定 $d$ 后对所有 $d\mid v\mid P$ 求和，局部因子在 $q\mid d$ 时为 $(y-1)/q$，在 $q\nmid d$ 时为 $1+(y-1)/q$。相乘并取 $y=0$ 即得其余两式。证毕。

notes/25 的 $F_{N,z}$ 正是在 $x=N$ 取所有素数 $p\le N-2$ 的计数推前作 $f$。其阶乘矩是 $\sum_{\omega(v)=j}M_v$。局部已有 $D_q=q M_q-M_1$。例如 $P=2,x=0,C=\{1\}$ 给出 $M_2=0,D_2=-1$，直接等同两种分量会给错数值。单字的 $D_d(x)$ 可以为负。对码指标 $f=\mathbf1_C$，**内**分布 $a_e=f^*A_ef/|C|$ 满足

$$
 (a\mathsf Q)_d=\frac{P}{|C|}\|E_df\|_2^2
 =\frac{1}{|C|}\sum_{a\bmod d}^{*}
        \left|\sum_m f(m)\exp(2\pi i am/d)\right|^2\ge0 .
$$

[已知定理+出处] Delsarte，*An Algebraic Approach to the Association Schemes of Coding Theory*，§3.1 式 (3.4)、(3.7)、(3.8) 区分 $B\mathsf Q$ 和 $a\mathsf Q$。Legendre 容斥见 Tao §1.7。将 (4)–(5) 以这里的筛字典并列陈述的原文未查到。[Delsarte 原文](https://users.wpi.edu/~martin/RESEARCH/philips.pdf) · [Tao 的 Legendre 恒等式](https://terrytao.wordpress.com/wp-content/uploads/2014/04/expander-book.pdf#page=151)
