# T17 · 在大素因子质量中筛去小余因子

等级为 **[猜想]（按章程待独立审稿）**。以下给出完整的无条件推导。使用[引理一的半窗和权](T17-factor-identity.md)，令 $x=N^{3/5},\ L=\log N,\ H=N/6$。

**引理。** 存在绝对常数 $K,N_1>0$，使每个偶数 $N\ge N_1$、每个 $1\le b\le L^3,\ (b,N)=1$ 和每个实数 $1\le M\le N^{2/5}$ 都满足

$$
 U_b(M):=b\sum_{\substack{r\in{\cal R}_b,\ v_r=mq\\
                        1\le m\le M,\ q\in\mathbb P,\ q>x}}\log q
 \ \le\ K\frac{N}{L}\log\big(2\max\{M,L\}\big).
 \tag{10}
$$

特别地，存在绝对常数 $\delta>0$，使所有充分大的偶数 $N$ 都满足

$$
 B_1(x)-U_1(N^\delta)\ \ge\ \tfrac12 c(3/5)H,\qquad
 0\le 1-\frac{C_1}{B_1(x)}\ll\frac{\log L}{L}.
 \tag{11}
$$

(11) 第一式只计入 $N-p=mq,\ N^\delta<m<(2/3)N^{2/5}$ 的真合数补数。

**证明。** 固定 $m$。若有命中，则 $m$ 为奇数，$(m,Nb)=1$。取 $q_0\in[0,b)\cap\mathbb Z$，使 $m q_0\equiv N\bmod b$，当 $b=1$ 时取零。令 $s=(N-mq_0)/b$。两个须为素数的整数为

$$
                         q=q_0+bt,\qquad r=s-mt .
 \tag{12}
$$

由 $N/2<mq\le2N/3$，$t$ 在长 $H/(mb)$ 的区间里，至多占 $T=\lceil H/(mb)\rceil+2$ 个连续整数位置。取 $R=\lfloor\sqrt T\rfloor,\ w=R^{1/8}$。因为 $m\le N^{2/5},\ b\le L^3$，有 $\log w\asymp L$，常数绝对。在命中的位置，$q\ge N/(2m)$，$r\ge N/(3b)$，二者均大于 $w$。

对每个素数 $\ell\le w$，(12) 两线性式的根给出禁止的余类，其数目为

$$
 \rho(\ell)=
 \begin{cases}
 1,&\ell\mid Nbm,\\
 2,&\ell\nmid Nbm .
 \end{cases}
$$

若 $\ell\mid b$，则 $q_0$ 是单位而 $r$ 有一个根。若 $\ell\mid m$，则 $s$ 是单位而 $q$ 有一个根。对 $\ell\nmid bm$ 两根重合恰在 $\ell\mid bs+mq_0=N$。由于 $N$ 为偶数，在 2 处也只禁一类。这里始终有 $\rho(\ell)<\ell$。

用 Montgomery–Vaughan 大筛的余类形式。对长度为 $T$ 的整数段内的非空集合，若在 $\ell\le w$ 各至少漏掉 $\rho(\ell)$ 类，定义 $g(d)=\prod_{\ell\mid d}\rho(\ell)/(\ell-\rho(\ell))$ 于平方自由数上，$g(1)=1$，$P=\prod_{\ell\le w}\ell$。则集合大小至多

$$
                 \frac{T+3R^2/2}{\sum_{d\mid P,\ d\le R}g(d)} .
$$

这是原式在 $d\le R$ 用 $T+3dR/2\le T+3R^2/2$，且只保留 $d\mid P$ 的结果。空集的上界自动成立。 [已知定理及原证，Montgomery–Vaughan 推论 1，式 (1.7)–(1.8)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2)

为在变动的 $N,b,m$ 上取得一致常数，令 $Z=\prod_{\ell\le w}(1+g(\ell))$。展开有限乘积，有

$$
 \frac1Z\sum_{d\mid P}g(d)\log d
   =\sum_{\ell\le w}\frac{\rho(\ell)}{\ell}\log\ell
   \le 2\log w+O(1).
$$

最后一步是 Mertens 第一公式。故 $d>R$ 的质量至多 $Z(2\log w+O(1))/\log R\le Z/2$，分母至少为 $Z/2$。所数 $t$ 至多有 $\ll T/Z=T\prod_{\ell\le w}(1-\rho(\ell)/\ell)$ 个。

令 $F(k)=\prod_{\ell\mid k,\,\ell>2}(\ell-1)/(\ell-2)$，$F(1)=1$。对奇素数，普通因子 $1-2/\ell=(1-1/\ell)^2(1-1/(\ell-1)^2)$，改成 $1-1/\ell$ 须乘 $F(\ell)$。2 处只改一个绝对常数。用 Mertens 乘积公式及 $(m,Nb)=1$，得

$$
  \#\{t\text{ 命中}\}
       \ll \frac{N}{mbL^2}F(Nb)F(m).
 \tag{12a}
$$

后文需要一个可指定的常数。对充分大的 $N$，一致有 $5T\le N/(mb)$ 且 $\log w\ge L/30$，因为 $T=H/(mb)+O(1)\ge N^{3/5}/(6L^3)$。大筛给出的分子除以半个 $Z$ 至多为 $5T/Z$。上面的局部乘积至多为 $2F(Nb)F(m)\prod_{\ell\le w}(1-1/\ell)^2$，而 Mertens 公式最终给 $\prod_{\ell\le w}(1-1/\ell)\le2/\log w$。故 (12a) 的绝对乘数可取 $10^4$（上述乘数至多 $8\cdot30^2$）。

每项乘 $b\log q\le bL$。累加时必须保留 $(m,Nb)=1$，否则会多付随 $N$ 增长的因子。设 $V=\max\{M,L\}$，由非负性放开每个素因子的幂次限制，得

$$
 \sum_{\substack{m\le M\\(m,Nb)=1}}\frac{F(m)}m
 \le\prod_{\substack{2<\ell\le V\\\ell\nmid Nb}}
      \left(1+\frac{F(\ell)}{\ell-1}\right)
 =\prod_{\substack{2<\ell\le V\\\ell\nmid Nb}}F(\ell).
 \tag{13}
$$

等号用 $1+1/(\ell-2)=(\ell-1)/(\ell-2)$。右端乘 $F(Nb)$ 后，$\ell\le V$ 的部分恰为全部 $2<\ell\le V$ 的乘积，它是 $O(\log(2V))$，因为 $F(\ell)(1-1/\ell)=1+1/(\ell(\ell-2))$。其余 $\ell\mid Nb,\ \ell>V$ 的部分，对数至多 $O(\log(Nb)/(V\log V))=O(1)$，这里用这些素因子至多有 $\log(Nb)/\log V$ 个。将 (13) 代入 (12a) 的加权和，证明 (10)。

记 $c=c(3/5)>0$。由[大素因子下界 (5)](T17-large-prime-factor.md)，最终 $B_1(x)\ge3cH/4$。选固定 $0<\delta<\min(1/10,c/(48K))$。最终 $U_1(N^\delta)\le2K\delta N\le cH/4$，得 (11) 第一式。因 $q>x>\sqrt{2N/3}$，每个保留的补数只被计一次，余因子区间由 $mq\le2N/3$ 给出。最后由[恒等式 (3)](T17-factor-identity.md) 知 $B_1(x)-C_1=U_1(1)\ge0$，取 (10) 的 $M=1$，再除以 $B_1(x)\gg N$，即得 (11) 第二式。∎

**障碍检查。** B2 下，(10) 本身对[引理二的 Liouville 假端权](T17-large-prime-factor.md)成立，(5) 也对其成立，所以 (11) 的同一推导可将所有下标 1 换成该 $b$。这两条量级判断容许真素首端质量为零。它们能定位余因子造成的损失，不能判定最后一项的严格正性。B4 下，孪生式 $br+2=mq$ 改写为 $q=q_0+bt,\ r=(mq_0-2)/b+mt$，其中 $mq_0\equiv2\bmod b$，$b$ 为奇数。取 $br\in[X,2X)$、$m\le X^{2/5}$。系数所给的两根重合条件此时为 $\ell\mid2$（当 $\ell\nmid bm$）。$b=1$ 时 $F(Nb)$ 的位置上只有 $F(2)=1$，(12a) 至 (13) 仍给同阶上界。B1 的一个对数在 (10) 的 $M=1$ 处表现为上界与 (5) 的量级之差。(11) 允许差恰为零。B3 没用 GRH，B5、B6 没有随机性或压缩输入，B7 没有线性读出假设。
