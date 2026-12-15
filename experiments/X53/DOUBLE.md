# X53　整段合数的最优倍数与上半段的奇合数

[推过] 接 [半区传递](HARMONIC.md) 的记号。$f$ 实完全乘法，$B$ 是充分大的正整数，
$$
 L=\log B,\qquad t=\log L,\qquad
 E=\sum_{n\le B}(f(n)-1)^2,\qquad \sigma^2=E/B\le L^{-8}.
$$
定义两个**不同**的集合及其误差，
$$
 \mathcal C=\{n\le2B:n\text{ 合数}\},\qquad
 \mathcal O=\{B<n\le2B:n\text{ 为奇合数}\},\qquad
 E_A=\sum_{n\in A}(f(n)-1)^2 .
$$
$\mathcal C$ **包括全部 $n\le B$ 的合数**，$\mathcal O$ 只取上半段。两者都不含 1。存在绝对正数 $c,C$，使对每个充分大的 $B$，
$$
 2+\frac{c}{\sqrt L}
 \le \sup_f\frac{E_{\mathcal C}}{E}
 \le 2+\frac{C}{\sqrt L},\qquad
 1\le \sup_f\frac{E_{\mathcal O}}E\le1+\frac{C}{\sqrt L}. \tag{1}
$$
上确界取 $0<E\le B L^{-8}$。全合数上界的余项阶和两个主常数均由严格正的完全乘法权达到。若 $E=0$，两处分子都是零。

## 1　换成完全加性函数

对 $p\le B$ 置 $u_p=f(p)-1$，对更大的素数置 $u_p=0$。令 $g(n)=\sum_{p}v_p(n)u_p$。由 [HARMONIC，式 (5)、(7)、(14) 及吸收](HARMONIC.md)，存在实数 $\lambda$，使
$$
 \sum_{p\le B}\frac{|u_p-\lambda\log p|^2}{p}\ll\sigma^2,\qquad
 |\lambda|L\ll\sqrt t\,\sigma,\qquad
 S=\sum_{p\le B}\frac{u_p^2}{p}\ll t\sigma^2,
$$
$$
 \sum_{n\le2B}g(n)^2\ll E,\qquad
 \sum_{\substack{n\le2B\\P^+(n)\le B}}|f(n)-1-g(n)|^2\ll B t^4\sigma^4 .
$$
在 $[1,B]$ 和任意合数子集上，把 $g(n)^2$ 换回 $(f(n)-1)^2$ 的总误差由 Cauchy 至多 $O(E t^2\sigma)=o(E/\sqrt L)$。在区间 $[1,2B]$ 新增的素数上 $g$ 恒为零，无需控制 $f$ 的取值。

## 2　整除计数在翻倍后的差

设 $\varepsilon(d)=\lfloor 2B/d\rfloor-2\lfloor B/d\rfloor\in\{0,1\}$，取 $d>2B$ 时为零。写 $G(X)=\sum_{n\le X}g(n)^2$。把一份 $v_p(n)$ 展为所有 $p^a\mid n$ 的指示函数。两个幂底数相同时按两指数的最大值分组，其余按有序对相加，得到
$$
 G(2B)-2G(B)
 =\sum_{p\le B}u_p^2\sum_{a\ge1}(2a-1)\varepsilon(p^a)
 +\sum_{\substack{p,r\le B,\ p\ne r\\a,b\ge1}}
   u_pu_r\varepsilon(p^a r^b). \tag{2}
$$
第一项中 $a\ge2$ 的总量
$$
 \ll L^2\sum_{p\le\sqrt{2B}}u_p^2
 \ll L^2\sqrt{2B}\,S=o(E/\sqrt L).
$$

### 交叉项

令 $q=p^a\le2B$，其中 $p\le B$，记该底数为 $p(q)$。设
$$
 v_q=\frac{u_{p(q)}}{\sqrt q},\qquad
 K_{q,s}=1_{p(q)\ne p(s)}\frac{\sqrt{qs}}{B}\varepsilon(qs).
$$
(2) 的交叉项为 $B\langle Kv,v\rangle$。按 $2^i\le q<2^{i+1}$ 切块，$1\le i\le J=\lfloor\log_2(2B)\rfloor$。第 $i$ 块素数幂个数 $O(2^i/i)$，由 Chebyshev 估计与高次幂的平凡计数即可。若 $i+j>J$ 则相应块为零。其余用 Frobenius 范数，
$$
 \|K_{ij}\|_{2\to2}\ll \frac{2^{i+j-J}}{\sqrt{ij}} .
$$
对 $i<J$，行和
$$
 \ll\frac{2^{i-J}}{\sqrt i}\sum_{j\le J-i}\frac{2^j}{\sqrt j}
 \ll \frac{1}{\sqrt{i(J-i)}}\ll J^{-1/2}.
$$
对称性和 Schur 检验给 $\|K\|_{2\to2}\ll L^{-1/2}$。

还需去掉 $S$ 中的 $t$。置 $w_q=\lambda\log p(q)/\sqrt q$，$z=v-w$。按同一底数的几何级数，
$\|z\|_2\ll\sigma$。第 $j$ 块有 $\|w_j\|_2\ll|\lambda|\sqrt j$。所以
$$
 \|(Kw)_i\|_2\ll\frac{|\lambda|}{\sqrt i},\qquad
 \|Kw\|_2\ll|\lambda|\sqrt t\ll t\sigma/L,\qquad
 \|w\|_2\ll\sqrt t\,\sigma.
$$
在 $\langle Kv,v\rangle$ 中把 $K$ 放在 $w$ 那一侧，得
$$
 |\langle Kv,v\rangle|
 \le \|K\|\|z\|_2^2+\|Kw\|_2(2\|z\|_2+\|w\|_2)
 \ll \sigma^2(L^{-1/2}+t^{3/2}/L)\ll\sigma^2 L^{-1/2}. \tag{3}
$$
因此
$$
 G(2B)=2G(B)+\sum_{p\le B}\varepsilon(p)u_p^2+O(E/\sqrt L). \tag{4}
$$

## 3　两种扣除

**整段合数。** 从 $G(2B)$ 扣除全部素数，只须减 $\sum_{p\le B}u_p^2$。因 $\varepsilon(p)\le1$，得到更精确的式子
$$
 E_{\mathcal C}=2E-\sum_{\substack{p\le B\\\varepsilon(p)=0}} u_p^2+O(E/\sqrt L).
$$

**上半段奇合数。** 从 $G(2B)-G(B)$ 扣掉全部偶数，即减去
$$
 \sum_{B/2<m\le B}(u_2+g(m))^2 .
$$
对每个奇素数 $p\le B$，恰有一个 $j_p\ge0$ 使 $m_p=2^{j_p}p\in(B/2,B]$，这些 $m_p$ 互不相同。仅保留这些项已给下界
$$
 \sum_{2<p\le B}\left(u_p+(j_p+1)u_2\right)^2.
$$
按 $j_p$ 分段，$\sum_{2<p\le B}(j_p+1)^2\ll B/L$。确实 $j_p\le(\log_2 B)/2$ 用 Chebyshev，余下 $p\le\sqrt B$ 平凡计。由第一节 $u_2^2\ll\sigma^2$，又 $\sum_{p\le B}u_p^2\le E$，故 Cauchy 给上述扣除量下界 $\sum_{p\le B}u_p^2-O(E/\sqrt L)$。结合 (4) 和第一节即得 (1) 的两个上界。

## 4　两类等号和余项

在 $(B/2,2B/3]$ 任取一素数 $p$，只令 $f(p)=2$，其余素数上为一。$E=1$，全部受影响合数恰为 $2p,3p$，上半奇合数只有 $3p$。故两项比值精确为 $2,1$。

要使第一项严格超过二，取整个素数段 $\mathcal P=(B/2,2B/3]\cap\mathbb P$，$m=|\mathcal P|\asymp B/L$，令
$$
 w=L^{-6},\qquad v=\sqrt L\,w,\qquad
 f(2)=1+w,\quad f(p)=1+v\ (p\in\mathcal P),
$$
其余素数值为一。令 $h(n)=(1+w)^{v_2(n)}$。有
$$
 E=\sum_{n\le B}(h(n)-1)^2+m v^2\asymp B w^2,
$$
因 $(1+w)^j-1\ll jw$ 在 $j\le\log_2(2B)$ 一致成立。函数 $(h(n)-1)^2$ 对 $v_2(n)$ 非减，按相邻值的增量展开为 $1_{2^j\mid n}$ 的非负线性组合，故翻倍后总和至少翻倍。其在素点的唯一非零损失为 $w^2$。对每个 $p\in\mathcal P$，合数只需改 $2p$ 和 $3p$。于是
$$
 E_{\mathcal C}-2E
 \ge -w^2+m\big((w+v+wv)^2-w^2-v^2\big)
 \ge 2m wv-w^2\gg E/\sqrt L.
$$
这验证全合数余项的必要性。上半奇数在本节只给主常数的下界。
