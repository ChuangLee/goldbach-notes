# X59　两端任意固定模的因子数

[B]　[推过]　使用 [ITERATE](ITERATE.md) 与 [TWIST](TWIST.md)。$\Omega$ 均计重数，整数 1 取 0。固定正整数 $k$。在原来给定的任一剩余类、区间和每个充分大的中心上，得到如下联合极限
$$
 (\pi(n),\pi(N-n),\Omega(n)\bmod k,\Omega(N-n)\bmod k)
 \Longrightarrow
 \mathrm{PD}(1)^{\otimes2}\otimes
        \mathrm{Unif}(\mathbb Z/k)^{\otimes2}.                        \tag{E1}
$$
光滑权和 $N+n$ 的变体相同。允许两侧模数不同，取公倍数即可。

## 1　相位分解

对 $\Omega$ 坐标取 Fourier 字符 $\zeta_1^{\Omega(n)}\zeta_2^{\Omega(N-n)}$，$\zeta_1,\zeta_2$ 为固定单位根。两侧各再乘任意按素数格赋单位相位的 $g_0,f_0$。若 $\zeta_1\zeta_2\ne1$，[TWIST](TWIST.md) 直接给消失，只用到 JD 的辅助结果和经典素数分布。若两者均为 1，按 ITERATE 的无号结论。剩下的情况恰是 $\zeta_1=\bar\zeta,\zeta_2=\zeta\ne1$。

这时在 ITERATE 的有号分支取
$$
   f=\zeta^{\Omega} f_0,\quad g=\bar\zeta^{\Omega}g_0,\quad \mu=0 .
$$
第一侧 $w=g$ 或 $\overline F$，两种情况下都满足 $w(am)=\bar\zeta^{\Omega(a)}w(m)$，第二侧有 $F(a\ell)=\zeta^{\Omega(a)}F(\ell)$。在 [AMPLIFY](AMPLIFY.md) 的 $J$ 内用 $\bar\zeta^{\Omega(a)}$ 代替 $\lambda(a)$。共轭项下标为 $a$ 时，所得 $\zeta^{\Omega(a)-\Omega(b)}$ 正好抵消
$$
 \overline{F(c\ell_a)} F(c\ell_b)
   =\zeta^{\Omega(b)-\Omega(a)}\overline{F(b\ell_a)} F(a\ell_b).
$$
迭代后的相位条件完全相同。因此只剩 [TERMINAL](TERMINAL.md) 的 (T8)。其中 (T5) 的 $f(p)$ 在每个素数格仍为常数。

## 2　有相位的主特征

沿用 (T8) 记号。对 $|t|\le L^4$，置 $P=N^{r_0}$。统一有
$$
 \sum_{p\le P}p^{-1-it}=R(t)+O(\log\log L),\qquad 0\le R(t)\le\log L+O(1),
$$
$R(t)$ 为实数。可把 $p\le\exp((\log L)^4)$ 按绝对值求和，代价 $O(\log\log L)$。其余用经典素数定理带误差 $O(xe^{-c\sqrt{\log x}})$ 及分部求和，因 $|t|\le L^4$，误差 $o(1)$，主项为 $\int_{(\log L)^4}^{\log P}e^{-itv}dv/v$。在 $v\le1/|t|$ 段用 1 替掉指数，累计误差 $O(1)$；另一段分部积分给 $O(1)$。若 $t=0$ 只取前段。

因而 Halász 距离的平方至少为
$$
      \min(1,1-\Re\zeta)\log L-O(\log\log L).
$$
与 (T8) 同样删去 $p\mid q$ 和计入 $H$，总变动 $O(\log\log L)$。均值是 $O(x L^{-c(\zeta)})$，$c(\zeta)>0$，足以吸收 $q/\varphi(q)$。故 (T8) 对该分支仍成立。有限 Fourier 反演和细化网格给 (E1)。

## 3　一次可用的稀疏化与边界

在双高事件 $P^+(n),P^+(N-n)>N^{1-\epsilon}$，$0<\epsilon<1/2$ 下写 $n=ap,N-n=bq$。按 (E1)，再给出 $\Omega(a),\Omega(b)$ 的任意一对模 $k$ 值，其极限密度为
$$
              \log^2(1/(1-\epsilon))/k^2.
$$
取两者同余于 0。只要有一侧并非 1，该侧至少含 $k$ 个素因子，因而至少有一个不超过 $N^{\epsilon/k}$。这是一条明确的反向约束。可是阈值固定时这批小因子的出现概率趋于 1。取对角序列可让 $k\to\infty$、$\epsilon\to0$，目前没有使 $k>\epsilon L/\log 2$ 的一致估计。只有达到这个严格不等式，才可由余因子上界和给定同余直接推出 $a=b=1$。

另一层检验由有限置换给出。全 PD 宏观形状加每个固定模的因子数极限，在移去总质量 $o(1)$ 的事件后完全不变。真素数对的密度本来趋零。要识别端点，必须恢复稀少事件的相对精度或额外的逐项等式。
