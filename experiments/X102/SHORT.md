# 把两斜率的差缩到略大于对数平方，并说明对角项的极限

[B] [推过，Dirichlet GRH]。对 [KERNEL](KERNEL.md) 和 [ROUGH](ROUGH.md) 均可把两个参数分开。令 $L=\log N$，小筛 $z=\lceil L^{12}\rceil$ 保持不变。只要求下列长度以内的斜率差
$$
       0<|a-a'|<H,\qquad L^2=o(H),\qquad H\le z.                  \tag{1}
$$
例如 $H=\lceil L^2\log L\rceil$。用这个 H 重新定义 (K) 或 (U) 的正部平均，$w$ 仍使用 z。它们各自仍给出原条件结论。两份合数 y 和 $y'$ 相差 $O(NH/A)$。$6\mid a-a'$ 的附加限制可在两版本中都用。若把正负偏差抵消完全放开、只收费非对角正部，再另付对角项，则 (1) 的对数平方临界是这个论证自身的限制，见 §3。

## 1　短 Selberg 权版本

沿用 SELBERG (1) 的 $V,\lambda,C$。对固定 a 写 $J_a=[B,2B)\cap NI/a$。取任意固定非负、紧内、光滑 G 如 PAIRS (1)，有
$$
   \sum_{b\in J_a} V(b)(\log y)G(y)
      = c_g|J_a|\frac a{\varphi(a)}\,\mathcal Q_1+O_g(BL^{-10}),
   \qquad \mathcal Q_1=\sum_{d,e}
             \frac{\lambda_d\lambda_e}{\varphi([d,e])}.              \tag{2}
$$
确实 $m=[d,e]\le N^{2\xi}$ 与 $aN$ 互素，条件 $m\mid b$ 给 $y\equiv N\bmod am$。用 PAIRS (3)，误差汇总与 SELBERG §2 相同。用 SELBERG §3 的变形二次型公式，现在 $f(p)=1/(p-1)$ 对 $p\nmid N$，仍有 $t(p)=pf(p)=1+O(1/p)$，故 $\mathcal Q_1\ll1/C\ll_\xi1/(\rho L)$。

令 $R(a,b)$ 为 PAIRS §3 的中心化矩阵。$\mathcal G(y)^2\ll_g L\mathcal G(y)$，$\sum V(b)\ll B/C+N^{2\xi+o(1)}$，$W_z\ll\log L$。因此
$$
     \sum_{B\le b<2B}V(b)R(a,b)^2
      \ll_g \rho^2L B/C+ (\log L)^2 B/C+o(B)
      \ll_{g,\xi} B .                                              \tag{3}
$$
末步只用 $1/\rho=N/\varphi(N)\ll\log L$。此处可以去掉 $(b,N)=1$ 作绝对上界。符合 $P^-(a)>N^\eta$ 的斜率至多 $O_\eta(A/L)$，可用上界筛，也可把每个 a 拆成至多 $1/\eta$ 个大素数，固定除末枚外的因子，再按素数计数上界与倒数和处理。

KERNEL (7) 的对角部分至多
$$
               O_{g,\eta,\xi}\left(\frac{L^3}{ABH}\frac{AB}L\right)
                       =O_{g,\eta,\xi}(L^2/H).                     \tag{4}
$$
非对角处理只需 $|h|<z$，与 H 的其余大小无关。$\sum_{a,a'} Q_\circ(a,a')\ll ABH/L^3$ 仍成立，因为粗斜率对的上界是按固定 h 计，再对 h 求和。先在每个 H 长的小段内按 a 模 6 分组，只会在 Cauchy 中多付固定因子。

## 2　直接粗 b 版本

对 ROUGH 的 $P^-(b)>N^\xi$，(3) 仍成立，把 V 换成相应指示即可。具体地，对 $\mathcal G(y)$ 权只筛 $b\equiv0\bmod p$，$p\le N^\xi,p\nmid N$。这给 y 的单位类，局部比例 $1/(p-1)$。按 ROUGH §2 的基本引理和 PAIRS (3)，
$$
        \sum_{b\in J_a,\ P^-(b)>N^\xi}\mathcal G(N-ab)
                           \ll_{g,\xi} B/(\rho L).
$$
忽略 $p\mid N$ 的筛除可作上界。模型平方的费用用粗 b 的个数 $O_\xi(B/L)$ 乘 $W_z^2$ 即可。对角同样是 (4)，按固定 $\xi$ 取 N 极限消去。

## 3　只估正部时，不能把对角规模继续降阶

取 $N=2^n$，$A=2^i$，$.20n<i<.30n$，$B=2^{n-i-2}$。这给 $\asymp L$ 个合法档，$AB=N/4$。对 $a\in[A,1.1A]$ 的每枚素数，$|J_a|\gg B$，$\rho=1/2$。取固定非零的非负紧内形状 g。对短 Selberg 权有
$$
                    \sum_b V(b)R(a,b)^2\gg_{g,\xi}B .              \tag{5}
$$
证明以 (2) 估计 $G^2$。这是同一层的光滑紧内形状，若原来用有序 g，则取
$g_2(t)=(\sum_{\sigma\in S_k}g(t_\sigma))^2/k!$，其参考积分严格正。若 b 偶，y 也偶，在大 N 时 G 为零。因此增加 $(b,N)=1$ 不影响合数项。

还需 $\mathcal Q_1\gg1/L$。令 $f(d)=1/\varphi(d)$ 在支撑上，$Y'_r=\sum_{d:r\mid d}\lambda_d f(d)$。因 $\lambda_1=1$，反演与 Cauchy 给
$$
  1=\left(\sum_{r\in\mathcal R}\mu(r)Y'_r\right)^2
    \le \mathcal Q_1
         \sum_{r\in\mathcal R}\prod_{p\mid r}(p-2)^{-1}
    \le \mathcal Q_1\prod_{3\le p\le D}(1+1/(p-2))
    \ll \mathcal Q_1\log D .
$$
这里使用 SELBERG §3 的平方和分解，2 已从支撑中去掉。故 $\sum V\rho^2(\log y)^2G(y)^2\gg B$。另一方面 $\sum V w(y)^2\ll B(\log L)^2/L=o(B)$。取平方根后的反三角不等式给 (5)。

对直接粗 b 版本，若固定 $\xi$ 足够小，也有同样下界。对 $G^2$ 改用 §2 的单式筛，取基本引理下界。此时唯一与 N 不互素的素数 2 已由 $G(y)\ne0$ 排除，主项的奇素数乘积 $\prod_{3\le p\le N^\xi}(1-1/(p-1))\asymp_\xi1/L$，其余论证不变。

对上述档中 $\gg A/L$ 枚素数斜率，取 $u_a=1$。即使只保留其中的对角，(7) 同样归一后的对角费用至少 $\gg_{g,\xi}L^2/H$，且在 $\asymp L$ 个档上出现。故当 $H=O(L^2)$ 时，分别用非对角的正部与对角总和作上界，不能由此推出趋零的归一方差。若能继续利用非对角的负偏差、改变系数或只追固定正比例，还须另估。这里没有对 (K)、(U) 自身在更短差上的真假作判断。
