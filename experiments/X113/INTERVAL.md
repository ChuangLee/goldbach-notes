# X113 · 用同一个双位数区别两种读取

[B] **推过**。设 \(M=\prod_{\sqrt B<p\le B}p\)，\(s\) 为大于 B 和 \(\log_2(4T)\) 的二次幂，\(a=-2^s,\ A=2^{sM}+1\)。在[数域筛的区间](independent/DECISION.md)中 \(s=2^{\lceil\log_2(2B)\rceil}\) 已足够，和[二进制稀疏数构造](TWO.md)的首数完全相同。给 \(0\le c<M,\ T>0\)，定义
\[
    g_t=\gcd(M,c+t),\qquad S=\sum_{1\le t\le T}g_t,
    \qquad U=\prod_{t=1}^T\left((a^{c+t}-1)^2+A\right).
\]
有两个精确公式
\[
  \boxed{\,G=\gcd(A^T,U)=\prod_{t=1}^T(1+2^{s g_t}),\qquad
               \operatorname{bitlen}G=1+sS\,}.
\]

## 加一个常数令公因数分配到每一项

任取 \(q^h\parallel A\)。由 \(q\equiv1\bmod 2s\) 得 \(q\nmid M\)。设 \(d=\operatorname{ord}_q(a)\)，则 \(d\mid M\)，在模 \(q^h\) 下阶仍是 d。若 \(d\mid c+t\)，原差 \(a^{c+t}-1\) 被 \(q^h\) 整除。其平方加 A 后恰有 h 重。其余 t 则为单位。于是在 U 中每一项只可能贡献 0 或 h，合计不超过 \(Th\)。各个 q 的重数相加得到
\[
     G=\prod_t \gcd(A,a^{c+t}-1)=\prod_t |a^{g_t}-1|.
\]
M 是奇数，各个 \(g_t\) 也是奇数。对数的尾部满足
\[
    0<\log_2 G-sS\le T2^{-s}/\log 2<1.
\]
若直接用一串未修正的差，当 q 又整除某个 \(c+t\) 时，额外的赋值能挪用其余位置的额度。平方再加 A 在每一项内部就截住了这些赋值。

## 要求的算法改了什么

令 \(R_0=a^c,\ U_0=1\)，递推
\[
    R_{t+1}=aR_t,\qquad U_{t+1}=U_t\big((R_{t+1}-1)^2+A\big).
\]
读的是 T 步后的一个公因数的**位长的相对近似**。在短分式地址和固定的 M 上，它与相对近似 \(S_B(c,T)\) 双向换算，只差常数精度因子。每次输入只有三个整数及公共参数。这个递推里没有由使用者指定的门或权。按 t 的逐点运算、把乘积展开，以及将整份大数写出来，都远超目标。

同一个 A 若允许再给一个有自由系数的稀疏整数，[一次精确位长](prior/direction.md)就给任意布尔计数，常数相对精度也能判有没有解。固定递推和精度是本轮分路的实际区别。[单个分圆阶的赋值](https://adamczewski.perso.math.cnrs.fr/q-integrality.pdf#page=6)可直接读，[广义乘积的求值](https://www.sciencedirect.com/science/article/pii/S0747717122000669)另有按 T 平方根规模的域运算。这里同时要所有阶的总重数，而且模数本身只给简短表达式。下一步可只看这条递推每次按不同周期首次回到 1 的累计次数。
