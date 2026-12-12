# T17 · 在补数的余因子上筛到固定幂

等级为 **[猜想]（按章程待独立审稿）**。本文件给出完整的无条件推导。取[中心左半窗及其权](T17-factor-identity.md)，$N$ 偶，$L=\log N,\ H=N/6,\ x=N^{3/5},\ 1\le b\le L^3,\ (b,N)=1$。$P^-(v)$ 表示最小素因子，$P^-(1)=\infty$。在 $B_b(x)$ 中只取 $P^-(N-br)>z$ 的项，记为 $B_{b,z}(x)$。定义

$$
 V_{Nb}(z)=\prod_{\substack{2<\ell\le z\\\ell\in\mathbb P,\ \ell\nmid Nb}}
                \left(1-\frac1{\ell-1}\right),\qquad
 F(k)=\prod_{\substack{\ell\mid k\\\ell\in\mathbb P,\ \ell>2}}\frac{\ell-1}{\ell-2}.
$$

**引理。** 可取 $\eta_0=10^{-10},\ \delta_0=10^{-9}$。对每个固定 $0<\eta\le\eta_0$，取 $z=N^\eta$，则对所有 $N\ge N_0(\eta)$ 的偶数、所有上述 $b$，有

$$
 \frac{H}{30}V_{Nb}(z)\le B_{b,z}(x)\le 2H V_{Nb}(z),\qquad
 B_{b,z}(x)-U_b(1)\ge\frac{H}{60}V_{Nb}(z).
 \tag{16}
$$

这里 $U_b(1)=b\sum_{r\in{\cal R}_b,\,N-br\in\mathbb P}\log(N-br)$。第二个下界在删掉所有 $m\le N^{\delta_0}$ 后仍成立。特别地，$b=1$ 时，每个充分大的偶数都有

$$
 \gg_\eta \frac{F(N)N}{\log^2 N}
$$

个不同的中心左端素数 $p$，使 $N-p=mq,\ q\in\mathbb P,\ q>N^{3/5},\ N^{\delta_0}<m<(2/3)N^{2/5},\ P^-(m)>N^\eta$。将余因子下限放宽至 $m\ge1$ 时的计数也有同阶上界。

**证明。** 记 $X=N/b,\ J'=[X/3,X/2)$，$I_b=\int_{X/3}^{X/2}dt/\log t=(1+o(1))H/(bL)$。以下的 $o(1)$ 均对 $b\le L^3$ 一致。固定 $\beta=499/1000,\ \sigma=999/2000$，记 $Y=N^\beta$。令 $A_b(h)=\#\{r\in{\cal R}_b:h\mid N-br\}$。小模数所用的输入为

$$
 \sum_{\substack{h\le N^\sigma\\(h,Nb)=1}}
      \left|A_b(h)-\frac{I_b}{\varphi(h)}\right|
     \ll_A X L^{-A}\qquad(A>0\text{ 固定}).
 \tag{17}
$$

这是[普通 Bombieri–Vinogradov 端点式](T17-large-prime-factor.md)的应用。所取类为 $Nb^{-1}\bmod h$。对 $t\in[X/3-1,X/2]$，$N^\sigma<\sqrt t/(\log t)^B$ 最终对每个固定 $B$ 成立。将 $\psi$ 换成 $\vartheta$ 时每个模数至多多算 $O(\sqrt X\log^2 X)$，乘 $N^\sigma$ 仍为 $o_A(XL^{-A})$。对 $\vartheta$ 分部求和时，两个端点各用一次 BV，积分中的绝对值和用同一端点估计逐 $t$ 积分（乘子为 $1/(t\log^2t)$）。实端点的取整及逐模删去 $r\mid N$ 至多花 $O((1+L)N^\sigma)$。这就得到 (17)。

**给无小因子条件做上下逼近。** 写 $S=\{2<\ell\le z:\ell\in\mathbb P,\ \ell\nmid Nb\}$，$V=V_{Nb}(z)$。在 ${\cal R}_b$ 上 $v=N-br$ 是奇数且 $(v,Nb)=1$，所以只需筛 $S$。以 $(z^{2^{-i-1}},z^{2^{-i}}]$ 分块，$i=0,1,\ldots$，略去空块。在第 $i$ 块写 $E_{ij}(v)$ 为由 $j$ 个不同块内素数构成且整除 $v$ 的乘积个数，$E_{i0}=1$。取 $k_i=2(K+i)$，其中整数 $K\ge1$ 稍后固定。令

$$
 U_i(v)=\sum_{j=0}^{k_i}(-1)^j E_{ij}(v),\qquad D_i(v)=E_{i,k_i}(v).
$$

块内有 $t$ 个命中时 $E_{ij}=\binom tj$。由交错二项式和，块的避开指标 $I_i(v)$ 满足 $U_i\ge I_i\ge U_i-D_i$。各 $U_i$ 非负。逐块替换乘积中的一个因子，得到上下权

$$
 W^+=\prod_i U_i,\qquad
 W^-=W^+-\sum_i D_i\prod_{j\ne i}U_j,\qquad
 W^-\le 1_{P^-(v)>z}\le W^+ .
$$

二者都能写成 $\sum_{d\mid v}\lambda_d^\pm$，$d$ 平方自由、只含 $S$ 中的素数，且 $d\le z^{4K+4}$，因为 $\sum_{i\ge0}k_i2^{-i}=4K+4$。各块的因子互不重叠，故 $|\lambda_d^\pm|\le1+\#\{\text{非空块}\}\ll 1+\log\log(3z)$。

下面只计算这两组系数的主项。对有限个 $\ell\in S$ 取独立的形式指标，其均值为 $g_\ell=1/(\ell-1)$。于是除数 $d$ 的形式均值正是 $1/\varphi(d)$。记第 $i$ 块的避开乘积为 $V_i$。每块均有 $\sum g_\ell\le C=6$。事实上，$\sum_{\ell\le n}\lfloor n/\ell\rfloor\log\ell\le\log(n!)\le n\log n$，且 $\lfloor n/\ell\rfloor\ge n/(2\ell)$，故对实数 $u\ge2$ 有 $\sum_{\ell\le u}\log\ell/\ell\le2\log u$（取 $n=\lfloor u\rfloor$）。在 $(\sqrt u,u]$ 再用 $1/(\ell-1)\le3/(2\ell)$ 和 $\log\ell>(\log u)/2$ 即得所称常数。

因 $g_\ell\le1/2$，$V_i\ge e^{-2C}$，而 $D_i$ 的形式均值至多为 $C^{k_i}/k_i!$。取 $K=32$，则 $\sum_{i\ge0}e^{2C}C^{k_i}/k_i!<10^{-4}$。首项至多 $e^{12}(6e/64)^{64}$，其余相邻项的比至多 $36/(65\cdot66)$。在形式乘积上，每一 $\mathbb E U_i$ 都在 $V_i$ 与 $V_i+\mathbb E D_i$ 之间。故上权的均值至多 $V\exp(10^{-4})$。下权均值为 $(\prod_i\mathbb E U_i)(1-\sum_i\mathbb E D_i/\mathbb E U_i)$，至少为 $V(1-10^{-4})$。写 $\epsilon=10^{-3}$，所得系数满足

$$
 (1-\epsilon)V\le\sum_d\frac{\lambda_d^-}{\varphi(d)}
 \le V\le\sum_d\frac{\lambda_d^+}{\varphi(d)}\le(1+\epsilon)V .
 \tag{18}
$$

这一步只展开有限乘积。将它用于真实素数的误差由 (17) 支付。先限制
$\eta\le\min(10^{-5},1/(4000(4K+4)))$。这保证 $Y z^{4K+4}\le N^{0.49925}<N^\sigma$。

**总质量和短素因子。** 由 (17) 对单个 $d$ 求和、(18) 和系数上界，筛后首端的加权个数 $b\sum_{r\in{\cal R}_b}1_{P^-(v_r)>z}$ 介于 $(1-\epsilon-o(1))b I_bV$ 与 $(1+\epsilon+o(1))bI_bV$。绝对误差可取 $O(N/L^4)$，而 $V\gg1/\log z$（文末给出乘积计算）。乘上 $\log v_r=L+O(1)$ 后，筛后全部素因子的对数质量介于 $(1-\epsilon-o(1))HV$ 与 $(1+\epsilon+o(1))HV$。这同时给出 (16) 的上界。

须扣的短素因子底数一定 $q>z,\ q\nmid Nb$。对 $q^j\le Y$ 用 $W^+$ 上界粗性指示，此时命中模数是 $d q^j$，其主项为 $I_b/(\varphi(d)\varphi(q^j))$。每个这样的模数至多出现一次，因为 $q$ 是其唯一大于 $z$ 的素因子，$j$ 是它的准确重数。这使 (17) 的误差只需乘 $bL\max|\lambda_d^+|$，仍为 $o(HV)$。用 (18) 及 $\sum_{q^j\le Y}\log q/\varphi(q^j)=\log Y+O(1)$，总扣款至多

$$
                         ((1+\epsilon)\beta+o(1))HV .
 \tag{19}
$$

对 $q^j>Y,\ j\ge2$ 直接放开预筛，按[高次幂尾和 (8)](T17-large-prime-factor.md) 至多花 $O(H\log^2(2Y)/\sqrt Y+b\sqrt N\log^2(2N))=o(HV)$。

**中间素因子。** 固定素数 $Y<q\le x,\ q\nmid Nb$。写 $v=mq$，$m=m_0+bt$，其中 $0\le m_0<b,\ qm_0\equiv N\bmod b$，所以 $r=(N-qm_0)/b-qt$。$t$ 至多占 $T=\lceil H/(bq)\rceil+2$ 个连续位置。取 $R=\lfloor\sqrt T/L^2\rfloor$，最终 $z<R<q$。对每个 $\ell\le R$，$r$ 的素性禁止一类，因为 $r>R,\ \ell\nmid q$。对 $\ell\in S$，$m$ 的粗性再禁止一类。两类不同，因为 $\ell\nmid Nbq$ 且 $br+qm=N$。于是可对这组禁类直接用大筛。由[分母引理 (15)](T17-sieve-denominator.md) 和 Mertens 第一公式，分母至少为 $V^{-1}(\log R-\log z-O(1))$。使用[大筛分子 $T+3R^2/2$](T17-small-cofactors.md)，且 $\log T=(1-\log q/L)L+O(\log L)$，得到该 $q$ 所对应的首端加权个数至多

$$
 (2+o(1))\,\frac{HV}{q\,(L-\log q-2\log z)} .
$$

由于 $L-\log q-2\log z\ge(2/5-2\eta)L$，这里的 $o(1)$ 对整段 $q$ 一致。乘 $\log q$ 后对素数求和。对 $\sum_{q\le t}\log q/q=\log t+O(1)$ 作与 (9) 相同的分部求和，得中段总扣款至多

$$
             \left(2\log\frac{1-\beta-2\eta}{\,2/5-2\eta\,}+o(1)\right)HV .
 \tag{20}
$$

总质量扣去以上三类的实际质量，按定义等于 $B_{b,z}(x)$。分别代入三类的上界，余下的质量除以 $HV$ 后至少为
$1-\epsilon-(1+\epsilon)\beta-2\log((1-\beta-2\eta)/(2/5-2\eta))-o(1)$。
比值至多 $0.501/0.39998<e^{0.23}$，且 $1-0.001-1.001\cdot0.499-0.46>1/30$。这证明 (16) 第一式的下界。

**扣尽一个固定幂以下的余因子。** 对 $\ell>2$，$(1-1/(\ell-1))/(1-1/\ell)=1-1/(\ell-1)^2$。由 Mertens 乘积公式，全体 $2<\ell\le z$ 的相应乘积为 $(2e^{-\gamma}C_2+o(1))/\log z$，其中 $\gamma$ 为欧拉常数，$C_2=\prod_{\ell>2}(1-1/(\ell-1)^2)\ge\prod_{n\ge2}(1-1/n^2)=1/2$。该主系数大于 $1/3$。除去其中 $\ell\mid Nb$ 的因子，正好乘上 $\prod_{\ell\mid Nb,\,2<\ell\le z}F(\ell)$。该乘积与 $F(Nb)$ 的比值趋于 1，因为剩余 $\ell\mid Nb,\ \ell>z$ 的因子乘积的对数为 $O(\log(Nb)/(z\log z))=o(1)$。故对每个固定 $\eta>0$ 最终 $V\ge c_0F(Nb)/(\eta L)$，可取 $c_0=1/8$，并有同阶上界。

设 $U_{b,z}(M)$ 为 $B_{b,z}(x)$ 中 $m\le M$ 的部分。固定 $\eta\le\delta\le2/5$。用[固定余因子上界 (12a)](T17-small-cofactors.md) 乘 $bL$，只对 $m\le N^\delta,\ P^-(m)>z$ 求和。由非负性放开每个素因子的幂次限制，得

$$
 \begin{aligned}
 U_{b,z}(N^\delta)&\ll\frac{NF(Nb)}{L}
             \sum_{\substack{m\le N^\delta\\ P^-(m)>z}}\frac{F(m)}m,\\
 \sum_{\substack{m\le N^\delta\\ P^-(m)>z}}\frac{F(m)}m
 &\le\prod_{z<\ell\le N^\delta}\left(1+\frac{F(\ell)}{\ell-1}\right)
 =\prod_{z<\ell\le N^\delta}F(\ell).
 \end{aligned}
$$

两个乘积均取素数。$F(\ell)(1-1/\ell)=1+O(\ell^{-2})$ 在 $\ell>z$ 的尾乘积最终至多为 2。Mertens 乘积公式的两端比值对 $N^\delta\ge z\to\infty$ 最终给 $\prod_{z<\ell\le N^\delta}(1-1/\ell)^{-1}\le 2\log(N^\delta)/\log z$。故最后的素数乘积至多为 $4\delta/\eta$。用 (12a) 的常数 $10^4$，可取 $K_2=4\cdot10^4$，使 $U_{b,z}(N^\delta)\le K_2 NF(Nb)\delta/(L\eta)$。

取 $\delta_0=10^{-9},\ \eta_0=10^{-10}$。此时 $\eta_0\le\min(10^{-5},1/(4000(4K+4)))$，且 $6K_2\delta_0/c_0<1/60$。于是 $U_{b,z}(N^{\delta_0})\le HV/60$。从 $B_{b,z}(x)\ge HV/30$ 扣去它仍有 $HV/60$。每个素补数都通过预筛且有 $m=1$，所以这也推出 (16) 第二式。最后每个命中的 $q$ 唯一且 $(3/5)L<\log q\le L$，在 $b=1$ 时质量上下界除以相应的对数即得所述计数。∎

**障碍检查。** B1 下得到的是 $F(N)N/L^2$ 尺度上真素数首端与通过预筛的补数的逐点计数。B2 可由 (16) 第二式直接检验。删除全部 $m=1$ 后下界仍在。对引理四中 $b\asymp L^2$ 的 Liouville 假端零配对表，(16) 的扣后下界也仍在。此时最终 $b<z$，其归一化因子满足 $V_{Nb}(z)/V_N(z)=F(b)=1+O(L^{-2})$。B4 把 $br\in[X_0,2X_0)$ 的补数改成 $br+2$，(17) 的指定类为 $-2b^{-1}\bmod h$，筛掉的素模取 $\ell\nmid2b$。中段上取 $qm_0\equiv2\bmod b$，$r=(qm_0-2)/b+qt$。两根重合的奇素模条件由整除 $N$ 改为整除 2。总长度换为 $X_0$，$x=X_0^{3/5}, z=X_0^\eta$，(18) 至 (20) 及扣后下界同样成立，允许窗中没有孪生对。B3 没用 GRH。B6 中形式独立只用来计算系数乘积，(17) 给真实算术和的误差。B5、B7 没有复杂度假设或定维余因子读出。 [Liouville 零配对表](T17-deleted-columns.md)
