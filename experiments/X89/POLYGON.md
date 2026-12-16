# 完整非对称模数域上的正权最优扣除量

2026-12-16 [B]。[证过] 精确极值。[推过] 双端整数公式沿 [SQUARE](../X78/SQUARE.md) §§2–7 和 [GATE](../X75/GATE.md) §2 的 Bettin–Chandee 估计。校准对象为真正的整数和 $x+y=N$。单端真素数只用 BV。该部分不调用大余类的三因子模数估计。

## 1　读数、代价和支撑域

沿 SQUARE 的内窗、归一化和平方自由约定，$L=\log N,H=\log L$，
$$
 M_f(n)=\sum_{d\mid n}\mu(d)f(\log d/L),\qquad
 U_F(x,y)=\sum_i M_{h_i}(x)M_{\ell_i}(y),\qquad
 F(s,t)=\sum_i h_i'(s)\ell_i'(t).
$$
核采用实有限和，$h_i,\ell_i$ 从右端积分给出，在零处允许非零，取 SQUARE (S3) 的导数控制。令
$$
 a=\tfrac14,\quad A=\tfrac{17}{66},\quad B=\tfrac{17}{38},\quad b=\tfrac5{19},
 \qquad
 \mathcal D=\{s,t\ge0:28(s+t)+10\max(s,t)<17\}.
$$
每个 $h_i,\ell_i$ 的支撑矩形均在 $\mathcal D$ 的严格内部（允许接触坐标轴）。设 $\int F=1$，行边际 $r(s)=\int F(s,t)dt$、列边际 $c(t)=\int F(s,t)ds$ 都严格支持在 $[0,a)$。在双素数位置 $U_F=1$。在整个双合数表读
$$
 D_F(N)=\frac{L^2}{S|I|N}\sum_{\substack{x+y=N,\ x/N\in I\\
             \mu^2(x)=\mu^2(y)=1,\ \Omega(x),\Omega(y)\ge2}} U_F(x,y)^2 .
$$
有
$$
 g_N=D_F(N)-\mathcal C(F)+O_{I,F}(H/L),\qquad
 \mathcal C(F)=\|F\|_2^2-\|r\|_2^2-\|c\|_2^2 .                   \tag{P1}
$$
改为两端各 $\Omega\le K$ 的和时，再加 $O((C_F\log^4(K+2)/K)^K)$。所有被读项非负。若一端为真素数，先把该轴合并，剩余一端模数小于 $N^{1/2-\epsilon}$，BV 如原。若两端都展开，两个支撑矩形右上角的向量和 $(\alpha,\beta)$ 落在
$$
           14(\alpha+\beta)+5\max(\alpha,\beta)<17 .
$$
这里用了 $\mathcal D$ 的凸性。[GATE §2](../X75/GATE.md) 式 (6) 后的两个指数上界，取 $v=\alpha+\beta,w=\max(\alpha,\beta)$，分别为 $(14v+5w-17)/20$ 和 $(7v+w-8)/8$。第二项自动严格为负。若 $v<1$，则 $w\le v$ 即得。若 $v\ge1$，则 $w\ge1/2$，于是 $7v+w<8.5-1.5w\le7.75$。沿 SQUARE §§3、6 的光滑逼近和高阶尾即得 (P1)。

## 2　精确下确界

置
$$
 h(s)=\min((17-28s)/38,(17-38s)/28),\quad 0\le s\le B.
$$
于是 $h(0)=B,\ h(a)=b,\ h(A)=A,\ h(h(s))=s$。记
$$
 J=\int_a^b\frac{ds}{s^2 h(s)},\qquad
 C=\frac12\left(\frac1{ab}+J\right).
$$
有
$$
  \boxed{\quad\inf\mathcal C(F)=2C-8=7.976304949677\ldots \quad}       \tag{P2}
$$
在 $[0,A]^2$ 旧正方形中下确界为 $8-4/289=7.986159169550\ldots$。改进 $0.009854219873\ldots$。两式的真实表权不同。

在可测极限域上令
$$
 u(s)=
 \begin{cases}
 C,&0\le s<a,\\
 -C+\displaystyle\int_s^b\frac{-h'(z)}{z h(z)^2}\,dz,&a<s<b,\\
 -C,&b\le s\le B,
 \end{cases}
 \qquad F_*(s,t)=1_{\mathcal D}(u(s)+u(t)).
$$
当 $s\ge b$ 且 $t<h(s)$ 时，$u(t)=C$，故 $F_*$ 实际只用 $[0,b]^2$。

由代换 $v=h(z)$，中段积分从 a 到 b 的值为 J，故 $u(a+)=C-1/(ab)$。对 $a<s<b$，函数
$$
             u(s)+u(h(s))+\frac1{s h(s)}
$$
的导数几乎处处为零，分段连续且极限在 a 处为零。因此它恒零。写 $U(s)=\int_0^s u(v)\,dv$。于是
$$
    \frac{d}{ds}\big(h(s)u(s)+U(h(s))\big)=0,\qquad a<s<b .
$$
端点 b 处为零。故此段行边际为零。$s<a$ 时行边际为 $bC+U(b)=b(C-u(a+))=1/a$，列边际同理，两者均记作  $r_*$。总积分为 1。

任取实 $F\in L^2(\mathcal D)$ 满足总积分 1、两边际在 $(a,B]$ 上为零，令 $G=F-F_*$。内积的交叉项为
$$
 \langle F_*,G\rangle-\langle r_*,r_G\rangle-\langle r_*,c_G\rangle
       =(C-1/a)\left(\int r_G+\int c_G\right)=0 .
$$
又行长列长最大为 $B<1/2$，故
$$
       \mathcal C(F)-\mathcal C(F_*)=\mathcal C(G)
                                     \ge(1-2B)\|G\|_2^2 .
$$
$\|F_*\|_2^2=2\int u r_*=2C$，给 (P2) 且等号唯一。

## 3　逼近时保存两轴绝对支撑

先作 $F_\sigma(s,t)=\sigma^{-2}F_*(s/\sigma,t/\sigma)$，$0<\sigma<1$。全支撑离两条外边有正距离，轴的有效支撑到 $\sigma a$。再按充分细的同一等距网格取逐格积分。每个区间内选一个积分为一的密度，在其内部有紧支撑，$L^2$ 趋于该区间的归一常量。可直接用 SQUARE §2 的无穷卷积，先让首段宽度逼近区间全宽，其余只在余隙内。每格积分乘两轴密度的张量积。行或列在该段的总质量为零时，平滑后整段仍精确为零，故即使变量在轴端被求和也保留真实的半长截断。矩形足够细时，所有坐标严格小于 b。每个密度从右端积分给出 $h_i,\ell_i$，常数可吸入任一侧。对每个固定网格先逼近，再细化网格、令 $\sigma\uparrow1$，得到 $L^2$ 逼近，且先固定所有参数再令 N 增大。

完整多边形内、两轴仍限于 $[0,a)$ 的这族正权已达精确限度。下一步 [EXTEND](EXTEND.md) 保留某几枚素数的名字及其独立拆分，轴也能越出这个空间。

积分有闭式。对 $h(s)=m-ns$ 的一段，原函数为
$$
        -\frac1{ms}+\frac n{m^2}\log\frac{s}{h(s)} .
$$
分成 $[a,A],[A,b]$ 两段得到 $\mathcal C(F_*)=(2196+2128\log(20/19))/289$。
