# 半截核的真实 Gram 势能与全部跳点

2026-12-16 [B]。[证过] 本文为有限恒等式和线性代数。与 [EVEN](EVEN.md) 联用时取相同的预筛 $R_z$ 即可。正性发生在整除卷积上，固定和反射还会出现负方向，§6 给出精确障碍。

## 1　投影和质量

对 $n>1$ 定义实阶梯函数
$$
        v_n(s)=\sum_{a\mid n}\mu(a)1_{s<\log(n/a^2)},\qquad v_1=0.
$$
它支撑于 $[-\log n,\log n]$，因为所有系数之和为零。定义
$$
       K(d,m)=\langle v_d,v_m\rangle_{L^2(\mathbb R)}.
$$
$K$ 在任意有限整数集上为半正定矩阵，去掉 1 后严格正定。给 $n$ 的两个常量半区积分为
$$
 \int_0^\infty v_n(s)\,ds=2A(n),\quad
 \int_{\mathbb R}v_n(s)\,ds=2\Lambda(n),\qquad
 A(n)=\sum_{a\mid n}\mu(a)(\log(\sqrt n/a))_+ .                        \tag{P1}
$$
第二式直接从 $\sum\mu(a)\log(n/a^2)$ 得到。若 $n$ 平方自由，则 $v_n(-s)=-\mu(n)v_n(s)$ 几乎处处成立。特别地，素数的 $v_p$ 是支撑区间上的常量 1，平方自由合数 $v_n$ 则与该常量正交。任取 $D\ge n$，投到 $[-\log D,\log D]$ 上归一常量的系数为 $2\Lambda(n)/\sqrt{2\log D}$。这是同一条全局测量，平方自由标签上精确读素数。

写 $\delta_1$ 为整除卷积的单位，$*$ 专指 Dirichlet 卷积。半截剩余为
$$
        C(n)=A(n)-\tfrac12\Lambda(n)
             =\tfrac14\sum_{a\mid n}\mu(a)|\log(n/a^2)|.
$$
有恒等式
$$
             \boxed{\quad C(n)=\tfrac14\sum_{dm=n}K(d,m).\quad}       \tag{P2}
$$
预筛可在整个等式两侧同时乘 $R_z(n)$，或把核换成 $R_z(d)K(d,m)R_z(m)$。例如 $K(p,q)=2\log\min(p,q)$，两种顺序恰给 $C(pq)=\log p$（$p<q$）。

## 2　直接的有限证明，附带一族可移动的核

记 $u_n(t)=\sum_{a\mid n}\mu(a)\exp(it\log(n/a^2))$，包括 $u_1(t)=1$。这是 $n^{it}*(\mu(n)n^{-it})$，故逐系数
$$
                            u_t*u_{-t}=\delta_1.                    \tag{P3}
$$
也可把它看成有限个原子测度的相消。把 $u_n$ 换成 $\sum_{a\mid n}\mu(a)\delta_{\log(n/a^2)}$，第二份先反射，在整除关系上分解 $n=dm$，对实参数作通常卷积，正好得到 $\delta_1(n)\delta_0$。直接证法是把 $d=ab,m=ef$，相应原子落在 $\log(be/(af))$，对固定 $be,af$，符号总和为 $\sum_{e\mid be}\mu(e)\sum_{a\mid af}\mu(a)$。

给 $H>0$，置
$$
       \Delta_H v(s)=v(s)-v(s+H),\qquad
       K_H(d,m)=\langle\Delta_H v_d,\Delta_H v_m\rangle .
$$
每个跳点变成长 $H$ 的有号区间，两个区间的交长是 $(H-|\alpha-\beta|)_+$。若暂令 $v_1(s)=1_{s<0}$，其差分仍为有限区间。按 (P3) 加总交长，对每个 $n>1$ 都严格为零。恢复 $v_1=0$ 后少掉两条端边，得到
$$
 \boxed{\quad C_H(n):=\tfrac18\sum_{dm=n}K_H(d,m)
                  =-\tfrac14\sum_{a\mid n}\mu(a)
                              (H-|\log(n/a^2)|)_+ .\quad}          \tag{P4}
$$
$H\ge\log n$ 时 $K_H(d,m)=2K(d,m)$ 对所有 $dm=n$ 成立，两移位项均不相交，(P4) 即为 (P2)。对 $n=1$ 只取 (P4) 左式的定义。

$C_H$ 只读取平方根周围的一段。对平方自由 $n$，它在 $\mu(n)=-1$ 时恒为 0；若 $n=pq,\ p<q$，
$$
 C_H(pq)=\tfrac12(H-\log(q/p))_+-\tfrac12(H-\log(pq))_+ .
$$
所以一条展开在两变量上的正核，经过固定乘积求和后正好变为中央除数权。取 $H=\log D$ 后，(P4) 同时对所有 $n\le D$ 读出 $C(n)$。

## 3　相位表达和实乘法谱

有理分解或 Parseval 给出同一个式子
$$
 C=\frac1{8\pi}\int_{\mathbb R}
                      (u_t-\delta_1)*\overline{(u_t-\delta_1)}
                                                 \frac{dt}{t^2}.    \tag{P5}
$$
按每个整数的系数理解，零点处两因子各为 $O_n(|t|)$，无穷远绝对可积。由 (P3)，分子恰为 $2\delta_1-u_t-u_{-t}$，再用 $\int_\mathbb R(1-\cos(bt))t^{-2}dt=\pi|b|$ 也可验证。任意实完全乘法权 $f$，$|f|\le1$，$\sigma>1$，有
$$
        \sum_{n\ge1}\frac{C(n)f(n)}{n^\sigma}
           =\tfrac14\left\|\sum_{n\ge2} \frac{f(n)v_n}{n^\sigma}
                     \right\|_2^2\ge0.                            \tag{P6}
$$
绝对收敛用 $\|v_n\|_2\le \tau(n)\sqrt{2\log n}$。对 $C_H$ 也成立，右边改成差分并用系数 $1/8$。复完全乘法权一般没有 (P6) 的实符号，因整除卷积中的乘性没有复共轭。随意将左边截在 $n\le D$ 也会破坏该范数恒等式。若在右边截，左边的分解应同时限制 $d,m\le D$。

## 4　平方自由标签的定量间隔

给定 $D\ge2$，全部 $n\le D$ 的跳点都在
$$
        \{\log(a/b):a,b\ge1,\ (a,b)=1,\ ab\le D\}.
$$
两个不同点对应 $a/b>c/d$。因 $(ad)(bc)\le D^2$，$bc\le D$，且 $ad\ge bc+1$。故最小间距至少
$$
                              h_D=\log(1+1/D).
$$
若 $n$ 平方自由，$\log(n/a^2)=\log((n/a)/a)$ 已既约，分子分母的乘积就是 $n$。从一个跳点可以唯一恢复原标签和该枚除数。这些跳点在所有平方自由标签内两两不重合。因此对任意系数 $c_n$（$2\le n\le D$ 平方自由）和 $0<h\le h_D$，
$$
 \left\|\sum c_n\Delta_h v_n\right\|_2^2
        = h\sum 2^{\omega(n)}|c_n|^2,\qquad
 \left\|\sum c_n v_n\right\|_2^2
        \ge \frac{h_D}4\sum 2^{\omega(n)}|c_n|^2 .                 \tag{P7}
$$
第二式由平移等距和三角不等式。对素数取相邻的 $p<q$，两向量之差平方范数 $2\log(q/p)$。素数定理保证 $[D/2,D]$ 内有一对差 $O(\log D)$，故平方自由主块的最小特征值介于 $c/D$ 和 $C\log D/D$ 之间。对最小步长差分后除以 $\sqrt{h_D 2^{\omega(n)}}$ 则成为精确等距。

非平方自由时仍有独立性。若 $F=\sum_{2\le n\le D}c_n v_n$，在 $\log m$ 处下降的量为 $J_m=\sum_{d\le\sqrt{D/m}}\mu(d)c_{md^2}$，$m\ge2$。故 $c_n=\sum_{d\le\sqrt{D/n}}J_{nd^2}$。跳点间隔仍有效，于是
$$
              \|F\|_2^2\ge \tfrac{h_D}4\sum_{2\le m\le D}|J_m|^2
                   \ge D^{-3/2-o(1)}\sum_{2\le n\le D}|c_n|^2.    \tag{P8}
$$
最后一次只用逆矩阵每行至多 $\sqrt D$ 项，每列至多 $\max_{m\le D}\tau(m)=D^{o(1)}$ 项。

## 5　忠实的真实读数

定义有限秩自伴算子
$$
                 M_n=\sum_{dm=n} v_d\otimes v_m .
$$
这里实向量的 $a\otimes b$ 把 $u$ 送到 $a\langle b,u\rangle$。于是 $\operatorname{tr} M_n=4C(n)$，同一组观测还可保留未取迹的矩阵。对 $n\le D$，以 (P7) 的归一化差分为基，$n$ 平方自由且合数时，矩阵的非零块是除数 $1<d<n$ 与其余因子之间的互换，公共系数 $h_D 2^{\omega(n)/2}$（在未除掉差分长度的矩阵上）。特征值仅有一对相反的绝对值，每对互补除数分别贡献一正一负。取迹在小步长处为 0，与 (P4) 一致。$n$ 为素数时 $M_n=0$，因无非平凡分解。反之只要 $n$ 合数，原向量线性无关保证 $M_n\ne0$。故
$$
     1_{n\ \mathrm{prime}}=1_{M_n=0}\qquad(n\ge2).                   \tag{P9}
$$
这是一个秩条件，不能仅以 $\operatorname{tr}M_n=0$ 代替。

在每一物理地址 $x+y=N$，(P2) 与 [EVEN (4)](EVEN.md) 直接给
$$
      \sum_{x/N\in I} R_z(xy)\operatorname{tr}(M_x\otimes M_y)
                                =4G+o(N).                          \tag{P10}
$$
同一地址的 (P1) 常量观测则精确读 $4\Lambda(x)\Lambda(y)$。因此 (P10) 的待估量也可表述为全由非平凡因子分解产生的矩阵迹。

## 6　正性失效在哪里

取 $I$ 关于 $1/2$ 对称，保留平方自由且 $R_z(xy)=1$ 的地址。令 $V$ 把坐标向量 $e_x$ 送至 $v_x$，$J_N e_x=e_{N-x}$。由 (P7)，$V$ 单射。于是
$$
                   \sum_x v_x\otimes v_{N-x}=VJ_N V^*
$$
在其像空间上与反射有同样的正负惯性，每个非对角二元轨道各有一正一负。最小步长归一化差分只将它换成正交基下的原反射。任一非空的非对角轨道都排除“全算子半正定”这一足以闭合问题的尝试。另一方面，在单个全局常量方向上用 (P1) 压缩，结果正好是真计数，其严格正性仍是原问题。下一步应找一个可控制的中间投影，并检查压缩后的负谱是否小于其中一项可独立估计的正质量。

## 7　复现

运行 `python3 -B potential_test.py`。输出 [potential_test.json](potential_test.json)。全部断点先用有理数去重并排序，再做阶梯函数的区间积分。在 $D=63,105,159,271,405$ 五个截点上，所有整数的 (P1)、(P2)、(P4) 最大绝对误差小于 $8\times10^{-15}$，平方自由小步长跳点矩阵的 Gram 对角式在整数值上精确。实反射 $N=D+1$ 限在两端均平方自由的非对角地址，正负惯性各为 $15,17,38,66,66$。$n=30$ 的 $M_n$ 秩为 6 而迹为 0，故 (P9) 的秩与迹确实不同。
