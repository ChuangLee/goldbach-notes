# 在两条同向直线上加一份明确的非负短筛，所需上界变成相对首项

[B] [推过，条件证明]。保留 [PAIRS](PAIRS.md) 的参数、第一节 (1) 的 G、斜率和短差范围。以下的 (S) 可以替代 (P)，结论完全相同。它在自变量 b 上带一份可以直接展开的 Selberg 筛平方。只需计数与同一筛权的小模模型比较，§3 给出比较基准的总量上界。

## 1　筛权及新的条件

固定 $0<\xi<\min(\eta/10,1/300)$，置 $D=N^\xi$。令
$$
 \mathcal R=\{d\le D:\mu^2(d)=1,\ (d,N)=1\},\quad
 C=\sum_{d\in\mathcal R}\frac1{\varphi(d)},\quad
 Y_r=\begin{cases}\mu(r)/(C\varphi(r))&r\in\mathcal R,\\0&\text{其余} .\end{cases}
$$
定义
$$
  \lambda_d=d\sum_{r\in\mathcal R,\ d\mid r}\mu(r/d)Y_r,\qquad
                     V(b)=\left(\sum_{d\mid b}\lambda_d\right)^2 .   \tag{1}
$$
这是对与 N 互素的素数做上界筛的一种标准 Selberg 选择。$\lambda_1=1$，$|\lambda_d|\le d/\varphi(d)$ 在支撑上，$P^-(b)>D$ 时 $V(b)=1$。除数和总有 $V(b)\le N^{o(1)}$。本文只用 (1) 及其直接逆变换。

取 $z=H=\lceil L^{12}\rceil$，$w$ 如 PAIRS §3。记 $y=N-ab$，$y'=N-a'b$。两个非负量用同一组地址
$$
 \begin{split}
      Q(a,a')&=\rho^2\sum_{b\in J,\ (b,N)=1}
                          V(b)\mathcal G(y)\mathcal G(y'),\\
      Q_0(a,a')&=c_g^2\sum_{b\in J,\ (b,N)=1}V(b) w(y)w(y').
 \end{split}                                                       \tag{2}
$$
$V$ 只读 $d\le N^\xi$ 的整除，$w$ 只读 $p\le H$ 的整除。右侧 $Q_0$ 的 y 与 $y'$ 不查大素因子。新前件是
$$
     \boxed{\displaystyle
     \frac1L\sum_{A,B}\frac{L^3}{ABH}\sum_{a,a'}
                    [Q(a,a')-Q_0(a,a')]_+=o(1).}                    \tag{S}
$$
$a,a'$ 仍是粗整数，$0<|h|=|a'-a|<H$。每个充分小的固定 $\eta$ 可指定一份符合范围的 $\xi$。对每个非负紧支撑 g 和 $k\ge4$ 取 (S)，在 Dirichlet GRH 下得到 PAIRS §1 的两个下界。若也取 $k=3$ 则有 $g_N\to1$。

## 2　单式用途和误差

沿用 PAIRS 的 $R(a,b)$。只须核对
$$
    \left[\sum_{B\le b<2B} V(b)R(a,b)R(a',b)\right]_+
           \le [Q(a,a')-Q_0(a,a')]_++O_g(BL^{-6}) .               \tag{3}
$$
令 $m=[d,e]_{\rm lcm}$，$d,e\in\mathcal R$。有 $m\le N^{2\xi}$，$(m,Naa')=1$。规定 $m\mid b$，写
$$
    D_z(h;m)=W_z^2\prod_{p\mid P_z,\ p\nmid m}
                       \left(1-\frac{2-1_{p\mid h}}p\right) .
$$
由 PAIRS §3.1 的有限容斥，对任意固定 C' 有
$$
 \sum_{b\in J,\ m\mid b,\ (b,N)=1}w(y)w(y')
      =\rho\frac{|J|}{m}D_z(h;m)+O_{C'}(B L^{-C'}/m+N^{o(1)}).
                                                                    \tag{4}
$$
若 $p\mid m$ 且 $p\mid P_z$，b 已经是零类，两个坏根都不可能被取到。混合项同样按 $r\mid P_z$ 展开 $w(y')$，若 $(r,mh)>1$ 则主项和实际都为零。其他条件的 y 落在模 $amr$ 的单位类，这给
$$
 \begin{aligned}
 \sum_{b\in J,\ m\mid b,\ (b,N)=1}\mathcal G(y)w(y')
  &=c_g\frac{|J|}{m}\frac a{\varphi(a)}\frac m{\varphi(m)}
          W_z\prod_{p\mid P_z,\ p\nmid mh}(1-1/(p-1))
                 +\mathcal E_m\\
  &=c_g\frac{|J|}{m}D_z(h;m)\frac a{\varphi(a)}
             \prod_{p\mid m,\ p>z}\frac p{p-1}+\mathcal E_m.        \tag{5}
 \end{aligned}
$$
这里 $\mathcal E_m\ll_{g,C'} B L^{-C'}/m+N^{1/2+o(1)}$。由 PAIRS (3)，$amr\le N^{.34+2\xi+o(1)}<N^{.36}$，故固定精度可取。丢弃 $(b,N)=1$ 时非零 G 使公共素因子 $p\ge N^\tau$，又 $(m,p)=1$，至多 $O_\tau(BN^{-\tau}/m+1)$ 项。Bonferroni 尾可任意省对数，上界中的 $m/\varphi(m)$ 只损对数的对数。

(5) 中末两个修正因子乘积是
$1+O_\eta(N^{-\eta}+L/z)=1+O_\eta(L^{-11})$。
而 $D_z(h;m)\le W_z^2\ll(\log H)^2$。乘回 $\lambda_d\lambda_e$ 再求和时
$$
   \sum_{d,e\in\mathcal R}\frac{|\lambda_d\lambda_e|}{[d,e]}
     \ll\prod_{p\le D}
          \left(1+\frac{2}{p-1}+\frac p{(p-1)^2}\right)
     \ll L^3.
$$
平方根误差的总量为 $N^{1/2+2\xi+o(1)}\ll B L^{-C'}$。故混合项乘回 $\rho c_g$ 后等于 $Q_0+O_g(B L^{-6})$。交换斜率后同样成立。这给出 (3)。

Cauchy 的 b 内层可将 R 换成 $\sqrt{V(b)}R$，因为应用中的 $v_b\ne0$ 保证 $P^-(b)>D$。对角需 $\sum_{B\le b<2B}V(b)\ll B$。由 (1) 反演 $\sum_{d:\ r\mid d}\lambda_d/d=Y_r$，其中求和变量 d 取 r 的所有倍数。因此
$$
 \sum_{d,e}\frac{\lambda_d\lambda_e}{[d,e]}
              =\sum_r\varphi(r)Y_r^2=1/C .
$$
端点误差 $N^{2\xi+o(1)}$ 可吸收。故对角仍至多 $O_g(BL^2)$。由 (3) 在 PAIRS (7) 中把 $E_{A,B}$ 换成 (S) 的相应单档，另有 $O(L^{-3}+L^5/H)$，所需结论即得。

## 3　正比较项的大小

对每档有
$$
                  \sum_{a,a'} Q_0(a,a')\ll_{g,\eta,\xi} ABH/L^3.  \tag{6}
$$
从而只要 (2) 的总正部超额是比较总量的 $o(1)$，就得到 (S)。在 J 为空的档上两个量均为零。

为证 (6)，用 (4) 把 $Q_0$ 写成
$$
      c_g^2\rho |J| D_z(h)\,\mathcal Q+O_g(BL^{-10}),\qquad
      \mathcal Q=\sum_{d,e\in\mathcal R}\lambda_d\lambda_e
                                       f([d,e]).
$$
对 $p\nmid N$，$f(p)=1/(p-2+1_{p\mid h})$ 于 $p\le z$，其余 $f(p)=1/p$，按平方自由数乘性延拓。若 $p=3$ 时 $f(p)=1$ 亦可。记 $t(p)=p f(p)$，$t(r)=\prod_{p\mid r}t(p)$，$u(s)=\prod_{p\mid s}(t(p)-1)$。定义 $Y'_r=\sum_{d:\ r\mid d}\lambda_d f(d)$，由 $t(d)=t(r)\sum_{s\mid d/r}u(s)$ 得
$$
       Y'_r=t(r)\sum_{(s,r)=1}u(s)Y_{rs},\qquad
                    |Y'_r|\ll \frac{t(r)}{C\varphi(r)}.
$$
最后用 $t(p)-1=O(1/p)$，常数允许包含 3，故 $\prod(1+u(p)/(p-1))$ 有界。再由
$1/f((d,e))=\sum_{r\mid(d,e)}\prod_{p\mid r}(1/f(p)-1)$，
$$
      \mathcal Q=\sum_{r\in\mathcal R}
                  \left(\prod_{p\mid r}(1/f(p)-1)\right)(Y'_r)^2
            \ll C^{-2}\sum_{r\in\mathcal R}\frac{t(r)^2}{\varphi(r)}
            \ll C^{-1}.
$$
末步对 $t(r)^2$ 展开除数和，局部增量 $t(p)^2-1=O(1/p)$，提出任一除数 s 后内和至多 $C/\varphi(s)$。又
$$
   \log D\ll\sum_{n\le D}\frac1n
        \le\rho^{-1}\sum_{n\le D,(n,N)=1}\frac1n
        \le\rho^{-1} C .
$$
最后一项把各 n 按不同素因子的乘积归组，幂次全放开。故 $\rho\mathcal Q\ll_\xi L^{-1}$，每个 $Q_0\ll_{g,\xi} B D_z(h)/L+O_g(BL^{-10})$。

固定 h，矩形的两行 $a,a+h$ 均须避开小素数。由 [Ford 第 2.4 定理](https://ford126.web.illinois.edu/sieve2023.pdf#page=18)，上界为 $O_\eta(A L^{-2}\prod_{p\mid h}(1+C_1/p))$，也可沿 RECTANGLE §6。$D_z(h)\le\prod_{p\mid h}(1+C_2/p)$，二者额外乘子的乘积按 h 平均有界。合计 $1\le|h|<H$ 即得 (6)。

**强度。** (P) 里 b 全放开，比较项尺度大致为 B。(S) 把 Cauchy 原来丢掉的 b 上粗筛条件化成已知短权，用 GRH 标定单式后，比较项降到每对 $O(BD_z(h)/L)$。核心未知量仍为两个同向合数的非负乘积计数。这里给出的只是新条件及其用途，(3) 没有给出 (S) 的证明。
