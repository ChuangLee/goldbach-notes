# X80 整数稿复核与保留重复素因子的奇层版本

2026-12-16 [B]。基于 [INTEGER](INTEGER.md) 2026-12-16 06:50 所见 §§1–7、[TRACE](TRACE.md) §§1–5、[SQUARE](../X78/SQUARE.md) §§3、6。均按 INTEGER 的编号。本文只记录复核差异与额外变形。[证过] 局部等式。[推过] 与普通 BV、Bettin–Chandee 三线性式联用。

## 1　一个真实的平方因子漏项

在 INTEGER §4 的 $p\mid n,\ n=pm$ 条件下，记 $u=\log p/L,\ c=a-u$。因 $2u>a$，正确的逐行式是
$$
      L_a(pm)=L_a(m)-1_{p\nmid m}L_c(m),\qquad
      L_b(pm)=L_b(m),\qquad L_c(pm)=L_c(m).
$$
若 $m=p$，左边是 u，漏去指示的右边是 $u-c$。在同余平均上，$L_c$ 全部展开模数均小于 p，故
$$
        \mathbf E\big(1_{p\nmid m}L_c(m)^2\big)
                      =(1-1/p)\mathbf E L_c(m)^2 .
$$
于是修改后 $L\mathbf E UV$ 中每个 p 的项仍为 $O((1+1/(Lc))/p)$。$V^2$ 和 $W^2$ 中的全部截点小于相应标记，不需要修正。

## 2　其余逐项检查

* §2 的有限二次型反演控制的是**相对误差**。$\sigma_1(r)\le r^2/\varphi(r)$，又 $(r/\varphi(r))^3$ 的均值有界，故 $\sum_{r\le D}\sigma_1(r)^2/\varphi(r)\ll D^2$。这允许任意高度的复系数。两个大标记的倍数不相交，因为 $2b>a$。分母的 $O(1)$ 换元损失为 $O(1/(Lh))$，正好有界。
* §3 在小素数集合上分开 $p\mid N$ 后，$H_N$ 的绝对系数移至 $-1/(10H)$，$p> L^2,\ p\mid N$ 只付 $O(L^{-1+2/(10H)})$，其余用 $\sum \log p/p$。W 在任一二因子行取零，因若含标记则两枚都大于 $N^\delta$。$O(H)W$ 的系数 $O(H\delta)$ 一致有界。
* §4 的一般 $s,t$ 平方和可先取 $X,Y\ge1$ 任意实数。对数坐标从大端截点缩小一倍的区间里，$\mu^2(r)\mathbf E(1+T_r^2)/\varphi(r)$ 的和为 $O(1)$，由 $\prod_{p\mid r}(1-p^{-3/4})^{-1}$ 的有界均值给出。$M=\min(X,Y)<2$ 时直接用 $r=1$。修正 §1 后没有要求 $m$ 无重复因子。
* §5 的模数 $d=rm,\ e=rn$，指数最大值分别为 $(33\theta-17)/20$ 与 $(15\theta-8)/8$，在固定 $\theta<17/33$ 都为负。乘固定 L 幂的冻结误差精度可选。$r\mid N$ 的总和按 $1/r$ 计。单端 Z 的模数上限严格等于 $\sqrt N/L^C$，要先选 BV 精度后固定 C。此处 Z、J 系数均有界，无需先按约数函数截掉例外系数。
* §6 若候选 p 整除 N，因 $p>N^{.5-o(1)}$，对应行数 $O(N^{.5+o(1)})$。筛法中 q 是大素数，$\ell\mid N$ 的两个禁类重合，p 大于全部筛限。对 $d$ 末枚落在 $N^{z/2}<\ell_0\le N^z$ 的前缀，$zL\ge\log 2$，因此即使靠近常数小素数，$d^{C_0/(zL)}$ 对 Euler 积多出的费用也有统一界。§7 的 $T=-1_{\Omega\ge3}J$ 满足 $|T|\le |J|$。

## 3　真奇数层

保持 INTEGER 的 Z 和 Y。写 $\lambda(d)=(-1)^{\Omega(d)}$，定义
$$
 J_\lambda(n)=\sum_{d\mid n}\lambda(d)\psi(\log d/\log n),\qquad
 T_\lambda=-1_{\Omega\ge3,\ \Omega\ {\rm odd}}J_\lambda .
$$
互补恒等式给
$$
    J_\lambda=P-T_\lambda+\tfrac12 1_{n=\square}\qquad(n>1).
$$
确实偶数阶时 $\lambda(n/d)=\lambda(d)$，故 $2J_\lambda=\sum_{d\mid n}\lambda(d)$，最后的乘积恰为平方指示。由下面两步及 INTEGER §7 原有线性消元，仍有
$$
     \boxed{\quad g_N=-[T_\lambda,T_\lambda]
                   -[T_\lambda,Y]-[Y,T_\lambda]+O_{I,C,\psi}(H/L).\quad}      \tag{A1}
$$
任一保留项均须两侧各至少三枚，其中至少一端为真奇数层，重复因子也照计。全体平方数至多 $O(\sqrt N)$，每行的约数权总绝对值为 $N^{o(1)}$，故平方指示的单独误差在归一后仍为 $N^{-1/2+o(1)}$。

### 3.1　冻结后的级数

与 INTEGER (11) 相同，但 d 端换成 $\lambda(d)$。记 $p^v\parallel e$，$t=v_p(N)$，$m=\min(v,t)$，$z=p^{-1-s}$。内级数在 $\Re s>0$ 上为
$$
  \frac{\zeta(2+2s)}{\zeta(1+s)}
     \prod_{p^v\parallel e}
     \left((1+z)\sum_{j=0}^m(-p^{-s})^j
                  -1_{v\le t}z(-p^{-s})^v\right).                             \tag{A2}
$$
因为 $(p^j,p^v)\mid N$ 在 $v>t$ 时要求 $j\le t$，在 $v\le t$ 时无条件。令 $\eta=1/(10H)$。括号在 $-\eta$ 的绝对系数和以 $B_{p,v}$ 表示上界。$p\nmid N$ 时可取 $1+p^{-1+\eta}$，$p\mid N$ 时取 $3(v+1)p^{v\eta}$。于是
$$
 \sum_{e\le N}\frac1e\prod_{p^v\parallel e}B_{p,v}
       \le\prod_{p\le N}\left(1+\sum_{v\ge1}B_{p,v}/p^v\right)\ll L^{O(1)}.
$$
$p\mid N$ 时的额外指数是 $O(\sum_{p\mid N}p^{-1+\eta})$，按 $L^2$ 分段即可。$\zeta(2+2s)$ 在 $-\eta$ 的绝对级数一致有界。故余下仍只是 $\mu(d)/d$ 的和，INTEGER (11) 的 $N^{1/10}$ 切分和 PNT 逐字适用，得到三组任意对数精度的校准。

### 3.2　平衡误差

先在全表丢掉第一端 $x$ 含某个 $a^2\mid x,\ a>N^\rho$ 的行，$\rho=.01$。行数至多 $N\sum_{a>N^\rho}a^{-2}\ll N^{1-\rho}$，其余权至多 $N^{o(1)}$。再写 $x=a^2 r$，$r$ 平方自由，允许 $(a,r)>1$。若 $e_\ell=v_\ell(x)$ 为奇数，则
$$
 \left|\sum_{j=0}^{e_\ell}(-z)^j\right|
   \le\tfrac12(e_\ell+1)|1-z|\qquad(|z|=1).
$$
偶数指数用 $e_\ell+1$。从而 INTEGER §6 的 Fourier 乘积上界改为
$$
      \tau(a^2)\prod_{\ell\mid r}2\min(1,U\log\ell/L)
$$
在相同的频率积分中成立。注意乘积只用奇次因子。

固定平衡二因子的 p、固定 a，$p\nmid N$ 且 $p>a$，$q$ 是变量，$x=N-pq$。对前缀 $d\mid r$，$a^2d\mid N-pq$ 是精确一类，**即使 $(a,d)>1$ 也成立**。做上界筛时额外跳过 $\ell\mid a$，故 INTEGER (14) 变为
$$
       \ll_I \frac{SR}{a^2d(vL)^2}
                    \prod_{\ell\mid ad}(1+C_1/\ell),
              \qquad R=N/p .
$$
这里 $a^2d\le N^{4\rho}$，余项仍可吸收。$r$ 的小素因子若乘积越过 $N^\rho$，同原稿取第一个越界前缀，未选素因子仍全大于末枚。按原稿的二倍分块及指数权求和后，只多出
$$
                \sum_{a\ge1}\frac{\tau(a^2)}{a^2}
                             \prod_{\ell\mid a}(1+C_1/\ell)<\infty .
$$
该级数由各局部 $1+O(\ell^{-2})$ 绝对收敛。故 $[|J_\lambda|,|B|]+[|B|,|J_\lambda|]\ll H/L$。本节只对总表先丢掉大平方因子，未对每个固定 p 假设平方自由部分的均匀分布。


## 4　有限表

上述第 1 节漏项已在主稿 §4 更正。运行 [audit_test.py](audit_test.py)，命令为 `python3 -B audit_test.py >audit.json`。输出 [audit.json](audit.json)。局部 (A2) 按有理数精确验证 1296 组，含 $p=2,v,t\le8$。四张真实表 $N=131072,200002,524288,800002$，$I=[1/4,3/4]$。为使短截点含小素因子，有限核固定 $a=.453,h=.047,\delta=.0999,\kappa=.014$。这组参数只测试恒等式。记 $J'=J_\lambda-\frac12 1_{\square}$。右端 (A1) 三项加入
$$
  -[T_\lambda,B]-[B,T_\lambda]
  +[J',J']-[J',Z]-[Z,J']+[P,Z]+[Z,P]
$$
后，在每个地址应精确等于 $P(x)P(N-x)$。逐地址最大绝对误差 $3.26\cdot10^{-13}$，单端最大误差 $1.43\cdot10^{-14}$。这四组的校准项仍与真值同量级。逐地址原公式在 $N=131072,p=37,m=p$ 少 $c=0.1465615667\ldots$。
