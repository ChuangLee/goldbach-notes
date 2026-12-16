# 单侧真素数　超出固定对数幂任意慢的乘子窗，固定因子数和巨素模

2026-12-16 [B]。状态 [推过]。输入为 [MARKS (M1)](MARKS.md) 与 QRH$(7/8)$，或该稿所列反射行列式前件及其变参推导。沿用 [X60 FULL-QUOTIENT](FULL-QUOTIENT.md) 的短长项与 [SPARSE §4](SPARSE.md) 的逐乘子上筛。外部来源见 [one_sources.json](one_sources.json)。以下结论允许先指定一个偶数，随后选择乘子短区间，最后在该区间的全部配对表上考察巨素模的误差绝对和。

## 1　主结论

设 $N$ 为偶数，$L=\log N,\ H=\log L$。固定 $A>0,\ 0<c<1/2$ 和 $(0,1)$ 内的光滑紧支撑 $w$。可取固定整数 $K=K(A,c)$，使每个**固定** $k\ge K+1$ 具有以下性质。取实数 $D,\delta$，
$$
       H=o(\log D),\qquad \lambda=\log D\le L^c,\qquad
       L^{-A}\le\delta\le1,\qquad W=\log(\lambda/H).
$$
特别允许 $D=(\log N)^{f(N)}$，其中 $f(N)\to\infty$ 任意慢，$W=\log f(N)$。记
$$
 \mathcal M=\{D<m\le(1+\delta)D:\Omega(m)=k,\ P^-(m)>L,\ (m,N)=1\},
 \quad
 \mathfrak S(N)=2\prod_{p>2}(1-1/(p-1)^2)
                  \prod_{p\mid N,\ p>2}\frac{p-1}{p-2}.
$$
$p,q,r$ 始终表示素数。令
$$
 C_q=\sum_{\substack{m\in\mathcal M\\p=N-mq\ {\rm prime}}}w(p/N),
 \qquad
 \mathcal V=\frac{\mathfrak S(N) \,D W^{k-1}}
                    {(k-1)!\,L\lambda}.
$$
则有
$$
  \boxed{
    \sum_{q\ {\rm prime}}
      \left| C_q-\mathcal V\int_1^{1+\delta}w(1-vDq/N)\,dv \right|
             =o\!\left(\mathcal V\delta\,\frac{N}{DL}\right).
       }                                                             \tag{O1}
$$
该误差沿任何允许的 $D,\delta$ 序列成立。对固定的、在所取 $q$ 区间上使内积分 $\gg\delta$ 的非负 $w$，故除了 $o(N/(DL))$ 个巨素模 $q\asymp N/D$，同余类 $p\equiv N\bmod q$ 内、满足给定精确因子数和粗指数条件的乘子 $m=(N-p)/q$，其加权数与显示主项之比趋于一。这里的例外只针对 $q$，没有例外中心 $N$。

将 $q$ 求和，
$$
      \sum_q C_q=
         \frac{\mathfrak S(N)N}{L^2}\,
         \frac{\log(1+\delta)}{\log D}\,
         \frac{W^{k-1}}{(k-1)!}
                   \left(\int w+o(1)\right).                        \tag{O2}
$$
所有 $q\asymp N/D$，均大于 $N^{1-o(1)}$ 的相应下界，且 $N-p=mq$ 的总素因子数恰为 $k+1$。全部结论也可仅计平方自由。任意固定内窗 $w=1_J$ 也成立。

**不筛小素数的版本。** 若
$$
                   \log H=o(\log\log D),                             \tag{O3}
$$
则可去掉 $P^-(m)>L$，改用 $W=\log\log D$。例如对于每个 $0<c_0<c<1/2$，在 $L^{c_0}\le\log D\le L^c$ 上一致成立。粗筛版中的 $W$ 按扣除小素数后的真实调和长度确定；只有在 (O3) 下才可改用这里的 $W$。

## 2　更强的地址

令 $r=P^+(m)$。所有 $m$ 的素数因子分布在以自然对数计的带上。下面将给出一个删去恰 $K$ 枚较小因子的规则。代表性的观测是 $(q,r)$ 本身，两个真素数可**联合任意赋权**，也可读未删小因子的准确整数。写该观测为 $\mathcal O(m,q)$。在后文定义的例外集合上它可任意定义。

对 $h_p=(p-1)/(p-2)$（$p>2$），令 $h(m)=\prod_{p\mid m}h_p$，且
$$
    \sigma_N(n)=1_{(n,N)=1}\mathfrak S(N) h(n),
$$
不互素时直接取零。对任意 $|G|\le1$，
$$
 \begin{split}
  &\sum_q\sum_{m\in\mathcal M}w(1-mq/N)G(\mathcal O(m,q))
       \left[1_{N-mq\ {\rm prime}}-\frac{\sigma_N(mq)}L\right]\\
  &\hspace{28mm}=o\!\left(\frac{\mathfrak S(N)N}{L^2}
                      \frac{\delta W^{k-1}}{\lambda}\right).          \tag{O4}
 \end{split}
$$
权可在看完全表后选择。因而对非负 $w$ 且 $\int w>0$，观测的全分布与显示的整数模型相距 $o(1)$，按总变差计。取 $G$ 为各个 $q$ 处误差的共轭相位，即可从 (O4) 推 (O1)。未声称逐个 $(q,r)$ 各有相对渐近。允许读真值的两枚素数都位于 $N-p$ 一端，源素数 $p$ 只取预定光滑窗。若同时允许任取 $p$ 权，见 [ROUGH §8](../X69/ROUGH.md) 的单侧函数图反例。

## 3　最大素数吸收窄区间

以下粗筛与 (O3) 两种口径同时证明。粗筛令 $z=L$，另一种令 $z=1$。在 $z<s\le 2D,s\nmid N$ 的素数上取调和权 $h_s/s$，其总和
$$
       W_0=W+o(W).
$$
粗筛时 $\sum_{p>L,p\mid N}1/p\le1/\log L$，且 $\sum_{p>L}(h_p-1)/p=O(1/L)$，用 Mertens 即得。无粗筛时 $\sum_{p\mid N}1/p=O(1+\log H)$，由 (O3) 吸收。$2\mid N$，所以从不对 2 使用 $h_s$。

对每个 $m$ 作唯一分解 $m=ur$，$r=P^+(m)$。$\Omega(u)=k-1$。先在上述集合独立抽取 $k-1$ 枚素数，每次以 $h_s/(sW_0)$ 为概率。对互异者推到乘积得到 $h(u)/u$ 归一化后的精确权。重复概率 $O_k(W^{-2})$，因为 $\sum_s(h_s/s)^2\ll1$。对重复乘积的原权也有同一上界，可按重数分拆或使用
$$
   h(u)/u\le\prod_{s^a\Vert u}(h_s/s)^a .
$$
固定 $k$ 时有序重排仅付常数。因此所有 $u$ 的总调和权为
$$
                    \frac{W^{k-1}}{(k-1)!}(1+o(1)).
$$
调和抽样下 $\mathbb E\log u\ll_k\lambda/W$，是由 $\sum_{s\le2D}(\log s)/s\ll\lambda$ 得到的。故可只留 $u\le D^{1/\sqrt W}$，其余总权 $o(W^{k-1})$。

**这个最后的舍去在很窄的乘子窗口上仍然成立。** 若存在合格的 $r$，必有 $r>D^{1/k}$ 且 $u\le2D^{1-1/k}$。对每个这样的 $u$，
$$
      \sum_{\substack{D/u<r\le(1+\delta)D/u\\r\ {\rm prime}}}\frac1r
                              \ll_k \delta/\lambda .                 \tag{O5}
$$
因为 $D/u\ge D^{1/k}/2$，$\log(D/u)\gg_k\lambda$ 而 $\delta\ge L^{-A}$，QRH$(7/8)$ 下 $O(x^{15/16}L^{O(1)})$ 的素数定理余量除以 $x\asymp D/u$ 小于每个固定 $L$ 负幂。该论断仅需 $\lambda/H\to\infty$。若窗口再缩至相对宽 $\delta/W$ 也成立。$h(ur)\le2h(u)$，所以例外 $u$ 在窄窗口中的调和权 $\ll_k(\delta/\lambda)o(W^{k-1})$。对 $u\le D^{1/\sqrt W}$，所得 $r$ 自动唯一最大且与 $u$ 互素，$r>D^{.75}$，$h_r=1+o(1)$。删去 $r\mid N$ 的代价 $\ll L D^{-.75}$。素数定理给出
$$
 \sum_{r\ \rm allowed}\frac{h_r}{r}
       =(1+o(1))\frac{\log(1+\delta)}{\lambda},\qquad
 \sum_{r\ \rm allowed}h_r=(1+o(1))\frac{\delta D}{u\lambda} .
$$
加上有界光滑因子 $w(1-urq/N)$ 时，第二式改成
$$
         \frac{D}{u\lambda}\left(\int_1^{1+\delta}w(1-vDq/N)\,dv
                                +o(\delta)\right)
$$
在 $q\asymp N/D$ 上一致，由一次分部求和即得。例外 $u$ 的无倒数版本只需对 (O5) 乘 $2D/u$。所以
$$
 \begin{split}
 \sum_{m\in\mathcal M}\frac{h(m)}m
   &=(1+o(1))\frac{W^{k-1}}{(k-1)!}
                           \frac{\log(1+\delta)}{\lambda},\\
 \sum_{m\in\mathcal M} h(m)w(1-mq/N)
   &=\frac{D W^{k-1}}{(k-1)!\lambda}
      \left(\int_1^{1+\delta}w(1-vDq/N)\,dv+o(\delta)\right).
 \end{split}                                                         \tag{O6}
$$


## 4　只在其余 $k-1$ 枚上选标记

令 $w_0=H W$，把 $w_0<\log s\le .05\lambda$ 分成整条
$$
             \mathcal B_i=\{s\nmid N:2^i w_0<\log s\le2^{i+1}w_0\},
                       \qquad i=0,1,2,\ldots
$$
只留上端 $\le .05\lambda$ 的带。对任意两枚入选素数，要求其带号之差绝对值至少 $g=\max(2,\lceil\log_2 W\rceil)$。共有 $O(W)$ 条带，每条调和质量 $O(1)$。粗筛时首尾遗漏的调和质量为 $O(1+\log W)$，无粗筛时另多 $O(1+\log H)$，按 (O3) 仍为 $o(W)$。两个独立抽样的带号相距太近的概率 $O(g/W)=o(1)$。因此除去总调和权 $o(W^{k-1})$ 的 $u$，其 $k-1$ 枚因子全部分处上述充分分离的带上。

定义好乘子为 $m=ur$，$r>D^{.75}$，且 $u$ 的 $k-1$ 枚素数具有上述分带条件。无需在好乘子定义中强制 $\log u\le\lambda/\sqrt W$，该不等式只用于证明坏集小。按 (O5)，坏乘子总调和权
$$
                     o(\delta W^{k-1}/\lambda).                     \tag{O7}
$$
每个好乘子从小到大删掉最前 $K$ 条带上的各一枚。记其积为 $a$。观测为
$$
   \mathcal O(m,q)=\big(q,r,\text{全部 } k-1\text{ 个带号},u/a\big).
$$
$w_0/H=W\to\infty$，不同被选带的下端相差至少因子 $2^g\to\infty$。所以 [MARKS (M5)](MARKS.md) 可一致使用，不需逐带再取对角极限。任何固定分带向量仅用一次，全部向量至多 $O_k(W^{k-1})=L^{o(1)}$。

## 5　实际坏集与窗口边缘

对给定 $(m,N)=1,\ m\le3D$，以 $q$ 为变量同时筛两个线性式 $q,N-mq$。由 [Aquila 第 17 页 Lemma 4.1](https://hexagonmath.org/pdf/2612.00985v1#page=17) 或 [SPARSE (U)](SPARSE.md)，有
$$
       \#\{q\le N/m:q,\ N-mq\text{ 都为素数}\}
                           \ll\frac{\mathfrak S(N) h(m)N}{m L^2}.    \tag{O8}
$$
这里 $\log(N/m)\sim L$，$p\mid Nm$ 的素数只有一个筛根，其余有两个。模型中即使仅强制 $q$ 为素数，由素数定理同样有
$$
          \sum_{q\le N/m}\frac{\sigma_N(mq)}{L}
                     \ll\frac{\mathfrak S(N) h(m)N}{m L^2}.
$$
因此 (O7) 所丢掉的两种实际质量都是 (O4) 右边的小量。平方自由限制自动在好乘子上满足，$q>\sqrt N$ 唯一且不整除 $m$。

将 $D<m\le(1+\delta)D$ 换成 $\Phi(m/D)$，$0\le\Phi\le1$，与原指示只在宽 $\rho=\delta/W$ 的两条端带上不同，支撑包含于 $[1-\rho,1+\delta+\rho]$，第 $j$ 阶导数 $O_j(\rho^{-j})$。同 (O5) 与 (O8)，端带的两种质量均 $\ll_k \mathfrak S(N)N \rho W^{k-1}/(L^2\lambda)$。好乘子定义在扩大窗口上沿用原 $D$，$r>D^{.75}$ 保证分解唯一。所有平滑误差均已按 (O4) 的正确尺度估计。

## 6　窗口可以在共同商上恢复

固定一组分离带号，$a$ 在最前 $K$ 条带各一枚。设 $v=(N-p)/a$，从 $v$ 本身恢复 $q=P^+(v)>\sqrt N$、$r=P^+(v/q)>D^{.75}$，并令 $v/(qr)$ 在剩下的 $k-1-K$ 条带各有一枚且无其他因子。空列表要求 $v/(qr)=1$。把不满足的 $v$ 置零，另限 $(v,N)=1$，这是因为真实目标若 $q\mid N$ 则 $p=q$，与源正内窗和 $q/N\ll1/D$ 矛盾。模型也在 $q\mid N$ 时为零。所有被删带都与留存带分离且远小于 $r$。所以 $v$ 和带号确实恢复了整个观测，且每个合格的 $m,q$ 被表示恰一次。

$\Phi(m/D)$ 不能直接并入 $v$ 上的权，因为 $m$ 含被删乘积。用
$$
          m/D=(1-p/N)\,N/(qD).
$$
把 $\Phi(e^u)$ 按 $u$ Fourier 反演，每个频率 $\xi$ 只使源权增加 $(1-p/N)^{i\xi}$，其余的 $(N/(qD))^{i\xi}$ 是 $v$ 上单位相位。升高窗口精度时，$\rho^{-1}\le L^{A+1}$，截在 $|\xi|\le L^{A+3}$ 后，尾的一范数小于任意固定对数负幂，用足够多次分部积分。保留段的积分范数 $\ll L^{A+3}$。在截断尾上，可按固定 $N-t$ 的约数数目和 $O_K(L)$ 个二倍档付绝对和；$\sigma_N(n)\ll(\log L)^{O(1)}$ 来自局部乘积，$t$ 必在固定正内窗。故尾可忽略。

选 [MARKS (M5)](MARKS.md) 的 $C_4=A+3$，精度例如 $E=3A+30$。固定带号、乘积二倍片和频率，对任意 $G$ 代入 (M5)，给 (O4) 的 $\Lambda_{\mathbb P}$ 加权版本。所有二倍片、频率和向量的代价 $\ll L^{A+4+o(1)}$。主尺度小至 $\mathfrak S(N)N\delta W^{k-1}/(L\lambda)$，而 $\delta\ge L^{-A},\lambda\le L^c$，故误差足够。因 $\log p=L+O_w(1)$，按 (O6)、(O8) 的总量上界除去此权只付相对 $O_w(1/L)$。得到 (O4)。

## 7　从模型算出巨素模上的主项

取 $G$ 只依赖 $q$。支撑限制 $q\asymp_w N/D$，此时 $\sigma_N(mq)=\mathfrak S(N)h(m)(1+O_w(D/N))$，除非 $q\mid N$。后者至多一枚，漏掉的期望主项 $O_w(\mathcal V\delta)$。由 (O6) 的第二式和 $q$ 数目 $O_w(N/(DL))$ 得模型的总绝对误差 $o(\mathcal V\delta N/(DL))$。结合 (O4) 即得 (O1)。

按素数定理，在 $1\le v\le2$ 上一致有
$$
      \sum_{q\ {\rm prime}} w(1-vDq/N)
                 =\frac{N}{DL}\left(\frac1v\int w+o(1)\right),
$$
因为 $\log(N/D)\sim L$。先积分再求和给 (O2)。对固定内窗用两侧非负光滑函数作上下界，其积分差可任意小；真实和模型上的差由 (O2) 及 (O6) 控制，所以 (O1)、(O4) 也能恢复内窗。以上只定出足够大的绝对常数 $K$，没有给出 $k=1$ 或 $m=1$。

## 8　真值复算

在本目录运行 `python3 -B one_test.py`，结果见 [one_test.json](one_test.json)。每行以整数除法和素因子筛读取真 $p,q,r$，模型保留 $h(mq)$ 的有理数值，公共 $\mathfrak S(N)/L$ 留在外面。基准 $N=4194304$ 和另外两个中心 $4790722,5242886$，每个四组参数，$N/5<p<3N/5$。有限玩具以 $\{3,5\},\{7,11\}$ 作为两条可见带；$k=2$ 用 $r>D^{3/4}$，$k=3$ 为让小表有重叠改用 $r>D^{1/2}$。这些参数只测删因子和还原代数，未代入 (M1) 的极限。

直接遍历 $m,q$ 与反向先给 $v$ 的因子、从 $v$ 还原 $q,r$ 后枚举 $a$，57032 个观测组的真素计数和模型有理权逐组相同，共计 10998 个真命中。去掉 $m$ 窗口读取时每组参数都出现相同 $v$ 和相同带号的两行，一行合格、一行越界。例如 $N=4194304,D=181,\delta=1$，固定 $q=5279,r=113,v=596527$。隐藏素数 3 给 $p=2404723,m=339$，隐藏素数 5 给 $p=1211669,m=565$。两个 $p$ 均为真素数，后者不在乘子窗。这是 §6 不能只用 $G(v)$ 识别窗口的直接反例。
