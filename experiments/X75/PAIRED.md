# 两端都保留真实形状时的折线、指数尾和临界校准

[B] 2026-12-16。[推过]。直接出发点是 [ENDPOINT](../X61/ENDPOINT.md) 的连续二频平方、TILT 和 WIDE 的相反权。此处在整数上先把两个因子数都限制到同一量级上界。这样可以把反面的全部小素因子乘积放进一条短模同余，再在本面的最大素因子上筛。没有预设两张形状表的乘积结构。§§1–6 的绝对估计不用分布定理。§7 的真配对校准另用 CROSS §§2–3 的 CRT 和普通 Bombieri–Vinogradov。

## 1　整数上的结论

$N$ 逐个取充分大的偶整数，$I$ 为 $(0,1)$ 内的固定闭区间，$|I|>0$。写
$$
 x+y=N,\quad x/N\in I,\qquad L=\log N,\quad H=\log L,\quad
 S=\prod_{p\mid N}\frac p{p-1}\prod_{p\nmid N}(1-(p-1)^{-2}).
$$
给平方自由 $x$ 的 k 枚素因子任意排序，$t_i=\log p_i/\log x$。记
$$
 D_k f(t)=\sum_{J\subseteq[k]}(-1)^{|J|}
               f\Big(1-2\sum_{i\in J}t_i\Big).
$$
反面的层和形状为 $\ell,w$。取
$$
 \mathcal M_N(F)=\frac{L^2}{S|I|N}\sum_{x/N\in I}\mu^2(x)\mu^2(y)
                            F(k,t,\ell,w).
$$
两个有序素因子表各均匀随机排序后取平均。以下核可取
$$
       f_a(v)=(v-a)_+,\qquad |a|\le 1-\delta,\quad\delta>0\text{ 固定}.
$$
也可取任意固定的光滑核，或上述核的固定有限线性组合。记 $P(k,t)=1_{k=1}$。有
$$
   \sup_N\mathcal M_N\!\left(b^{k+\ell}|D_k f(t)D_\ell g(w)|\right)<\infty,
                 \qquad 1\le b<\frac3{2\sqrt2}.                       \tag{1}
$$
允许把任一项或两项换成相应的 P。允许只计任意子表。

**尺度也可变。** 取 $0<\alpha\le1$，令
$$
    f_{\alpha,a}(v)=\alpha\phi((v-a)/\alpha),\qquad
   |\widehat\phi(u)|+|u\widehat\phi'(u)|\le C(1+|u|)^{-2}              \tag{2}
$$
其中 $\phi$ 紧支撑，$\widehat\phi(u)=\int\phi(v)e^{-iuv}dv$。例如固定光滑紧支撑函数，或 $v_+$ 乘固定光滑截止。若第一项取 (2)，则 (1) 的右边可乘 $\alpha^\sigma$，任意
$$
                        0<\sigma<\frac{3-2\sqrt2 b}{2}.
$$
两项分别按 $\alpha,\beta$ 缩放就可乘 $(\alpha\beta)^\sigma$。常数可依赖 $\delta,I,b,\sigma,C$。尤其 $b=1$ 时，$\sigma$ 可取到 $.0857864\ldots$ 以下。这里的窄带宽为**相对整条对数轴的比例**。整数上取 $\alpha=L^{-\eta}$ 对应原始对数宽 $L^{1-\eta}$。全篇在整数界中只对平方自由行求和，不要求 x 与 N 互素。

## 2　按层数选筛限

对 $k,\ell\le 100H$ 按二倍整数 K 分块，使
$$
             K\le\max(k,\ell)<2K,\qquad
       \rho=(1000K^2)^{-1},\quad Y=N^\rho,\quad Y_0=\exp(H^4).
$$
固定 $1\le b<b'<3/(2\sqrt2)$，写 $z=\sqrt2 b'$，$c=(b')^2/z$。对 $U\ge1$ 置
$$
   W_U(x)=\prod_{\substack{p\mid x\\p\le Y}}
                   z\min(1,U\log p/L).
$$
所有权均正。先去掉含某 $p\mid N,\ p>Y_0,\ p\mid x$ 的行。§6 统一归还这些行和高层。设 $x=AP$，P 是其最大素因子。所有给定 k 的有效格均有 $P\ge N^{1/(3K)}$。令
$$
                 d=\prod_{\substack{p\mid y\\p\le Y}}p .
$$
由于 $\ell<2K$，必有 $d\le N^{1/(500K)}$。又 $r=(A,N)$ 由 $A$ 中 $\le Y_0$ 的素因子组成。对 $p\mid N,\ p\le Y$，$p\mid y$ 恰等价于 $p\mid A$，因为 $P>Y$。故
$$
                    d=r d',\qquad(d',AN)=1 .
$$
即使在 $N$ 有许多小素因子时，这一步也确定了共同部分 r。记 A 中 $\le Y_0$ 的素因子个数为 j。

固定任意充分大的常数 D，取 $\epsilon=L^{-D}$。把 P 限制在一个 $\log P$ 长 $\epsilon$ 的格，左端对应 $P_0$。给定 $A,d'$，有
$$
 \#\{P\text{ 满足本格及上述条件}\}
              \ll \frac{K^C S\epsilon P_0}{d' L^2}.                  \tag{3}
$$
确实 P 须在 $AP\equiv N\bmod d'$ 的一类中，再排除每个 $p\le Y,\ p\nmid A d'$ 处的 $P\equiv0$ 和 $AP\equiv N$ 两类。若 $p\mid N$，两类重合。$N$ 偶，绝不排尽。以 W 表示所筛区间长 $\asymp\epsilon P_0/d'$。[Ford 上界筛定理 2.4 及 $(\Omega_0)$，第 18 页](https://ford126.web.illinois.edu/sieve2023.pdf#page=18) 给
$$
 \ll W \prod_{\substack{p\le Y\\p\nmid A d'}}
                \big(1-(2-1_{p\mid N})/p\big)
                          +O\left(\sum_{v\le Y}2^{\omega(v)}\right).
$$
各素数排除比例至多 $\min(2/p,2/3)$，平方自由 v 的地板余项至多 $2^{\omega(v)}$。余项 $O(Y\log(2Y))$ 由 $W\ge N^{1/(4K)}$ 吸收。局部主项至多 $C S/(\log Y)^2$ 再乘被跳过素数的损失。略去 2、3 的常数后，每个损失至多 $(1-1/p)^{-4}$，$A d'$ 共至多 $4K$ 个素因子。据第 i 个素数至少为 $i+1$，总损失 $\le(4K+1)^4$。即得 (3)。

按 $W_V(y)$ 取权，r 所有素因子代价至多 $z^j$。对 $d'$ 放开体积限制后由
$$
        \sum_{\substack{d'\ {\rm squarefree}\\P^+(d')\le Y}}
               \frac1{d'}\prod_{p\mid d'} z\min(1,V\log p/L)
                  \ll V^z
$$
可知固定 A 与 P 的格时，有
$$
                   \sum_P W_V(y)\ll
                        K^C z^j V^z\frac{S\epsilon P_0}{L^2}.         \tag{4}
$$
上式的素数积界在 $\log p=L/V$ 分段，前半用 $\sum_{p\le T}\log p/p\ll\log T$，后半用 Mertens。若 $L/V<\log2$，总倒数和已够。式 (4) 已合计反面的所有 $\ell<2K$。给 y 额外的正条件，仍用同一上界。

## 3　只在足够大的素数上换成连续变量

写 $k=j+h$，把 $x$ 的 $j$ 枚 $\le Y_0$ 素因子记 $q_i$。余下 h 枚大素因子中最后一枚为 P，其余 h−1 枚任意有序。$h\ge1$ 因 $k\le100H$。每行重复 $j!(h-1)!$ 次。大素数按 $\log p$ 长 $\epsilon$ 分格。对左端 $p_0\ge Y_0$ 的格，有
$$
 \#\{p\text{ 在格内}\} \le (1+O_D(L^{-2}))\epsilon p_0/\log p_0 .
$$
由经典带 $\exp(-c\sqrt{\log p_0})$ 误差的素数定理，因为 $e^{-cH^2}$ 比任何固定负 L 幂小。格从 $Y_0$ 开始。对 h−1 个格相乘，额外常数有界。这是避免每个因子多出固定乘数的原因。最后 P 的格用 (4)。

以 $\mathcal M_N^K$ 表示当前 K 块且已去掉 §2 所述例外的大和。记 $u_i$ 为 h 个大素数的连续对数，$a_0=\sum_{i=1}^j\log q_i$，
$$
       s=\sum_{i=1}^h u_i,\quad r_i=u_i/s,\quad
       \gamma=\frac{s}{a_0+s},\qquad \tau_i=\frac{\log q_i}{a_0+s}.
$$
在积分范围内 $a_0+s=L+O_I(1)$，$\gamma=1-O(H^5/L)$。若非负检验 $F(x)$ 在一格上界于该格内**每一个**连续点的 $F^+(q,s,r)$，则
$$
\begin{split}
 \mathcal M_N^K(F(x)W_V(y))
  \ll K^C V^z
  \sum_{j,h}\frac{z^j}{j!}\sum_{q_1,\ldots,q_j\le Y_0}^{\rm prime}
      \frac{1}{q_1\cdots q_j}
   \int_{a_0+s=L+O_I(1)}\!\!ds
        \int_{\Delta_h} F^+(q,s,r)\,d\nu_h(r),\\
 d\nu_h(r)=\frac{dr_1\cdots dr_{h-1}}{h!r_1\cdots r_h},
                  \qquad \Delta_h=\{r_i>0,\ \sum r_i=1\}.
\end{split}                                                        \tag{5}
$$
$\nu_1$ 为 $r_1=1$ 的单位质量。右边只取 $h\ge1,\ j+h<2K$，允许小素数重复。推导时合并 (4) 及其余格素数计数，乘积里的 $P_0\prod p_0\ll N/(q_1\cdots q_j)$。P 的格缺少一个 $\log P$ 分母，补齐至多损失 L。各格体积 $\epsilon^h$ 换成积分，分母从格左端换到格内的比值至多 $(1+O(\epsilon/H^4))^h$。再用 $\prod du_i/u_i=(ds/s)\prod_{i<h}dr_i/(\prod r_i)$，$s\asymp L$，抵掉这个 L。$h!/(h-1)!=h$ 吸收进 $K^C$。删去排序、格内可行性及各坐标下限只增加最后的非负积分。

## 4　含微小素因子的二频平方

按 (2) 的核作 Fourier 反演，在正频率以光滑二倍分解取 $U=1,2,4,\ldots$，低频 $[0,2]$ 归到 $U=1$。负频率另取共轭或独立估计。频块的形式是
$$
 T_U(t)=\int K_U(u)e^{-iau}\prod_i 2i\sin(u t_i)\,du,\qquad
 |K_U(u)|+|u K_U'(u)|\ll U^{-2}m_U,\qquad
 m_U=\min(1,(\alpha U)^2).
$$
除第一块外，$u\in[U/2,2U]$。$K_U$ 已含 $1/(2\pi)$。普通折点 $f_a$ 可把 $(v-a)_+$ 在离原点 3 以外光滑截断，取 $\alpha=1$。任意固定光滑核也是这种形式。

先固定 $q,s$，令
$$
 B_q=\prod_{i\le j}\min(1,U\log q_i/L),\qquad
 W^*(r)=\prod_{i\le h}
     \left[z\min(1,U r_i)z^{-1_{r_i\ge\rho/2}}\right].
$$
对 h 枚大素数作如下连续积分，
$$
 \sum_{h\ge1}(b')^{2h}
 \int_{\Delta_h}\frac{|T_U(\tau,\gamma r)|^2}{W^*(r)}\,d\nu_h(r)
      \ll K^C C_0^j B_q^2 m_U^2 U^{2c-3}.                            \tag{6}
$$
$C_0$ 固定。证明的关键是 $r_i\ge\rho/2$ 部分的附加费用只在指数中多 $O(1+\log K)$。

**先固定微小相位。** 对 $U\tau_i\le1$ 用
$$
  2i\sin(u\tau_i)=iu\tau_i\int_{-1}^1 e^{iu\tau_i v}\,dv ,
$$
对其余用两枚指数函数之差。于是可按总变差 $O(C^j)$ 的测度平均，将这 j 个因子写为相移 $\exp(iu\theta)$ 与核的乘子。$|\theta|\le\sum_i\tau_i=O(H^5/L)$，乘子及其 $u\,d/du$ 导数在该块上均 $\ll C^j B_q$。将 $u$ 改变量为 $\gamma u$，所得 h 个正弦仅含 r，相移参数改为 $a'=(a-\theta)/\gamma$，故 $|a'|\le1-\delta/2$。按三角不等式，只须在上述核界多出 $C^j B_q$ 的代价下研究这一固定相移。这里的 q 和 s 在变动 h 前就固定，核不随 h 而变。

**增加一个径向自由度。** 写 $\xi_i=Rr_i$，$1\le R\le2$，按 $dR/R$ 平均。对固定 r 的被积式，再把频率变成原频率除以 R，使原来核改成 $R K(Ru)$，把相移吸收到乘积
$$
              \prod_{i\le h}2i\sin(u\xi_i)e^{-ia'u\xi_i}.
$$
上行 K 代表已含微小乘子和 $\gamma$ 变换的核，与分块整数 K 区分。实际点 $R=\sum_i\xi_i$ 下等式精确。把核中的 R 换成自由参数 $v\in[1,2]$，对积分作一维 Sobolev，取 $v=R$ 的平方由参数积分中函数和一阶导数的平方控制。两种核均 $\ll C^j B_q m_U U^{-2}$。又
$$
       \frac{1}{W^*(r)}\le
          \prod_i\frac{z^{1_{\xi_i\ge\rho/2}}}{z\min(1,U\xi_i)}
                        \ R^{\#\{i:\ U r_i<1\}} .
$$
此处不可把最末 R 直接换成每一维的常数损失。改用更简单的逐点支配
$$
             \frac1{W^*(r)}\le
        \prod_i\frac{z^{1_{\xi_i\ge\rho/2}}}{z\min(1,U\xi_i/2)}.         \tag{7}
$$
新分母与通常分母只在 $\xi_i<2/U$ 时不同。放开径向范围至整个方体 $0<\xi_i\le2$ 是在平方与 Sobolev 之后进行的。

**二频。** 对新的非负积分按 h 累加，加入 $h=0$，每个 v 下展开。由 $1/h!$ 得到指数函数 $\exp(c B(u,v'))$，其中 $v'$ 表示第二个频率，
$$
 B(u,v')=\int_0^2
       \frac{4\sin(u x)\sin(v'x)e^{-ia'(u-v')x}}
                   {\min(1,Ux/2)}\ z^{1_{x\ge\rho/2}}\frac{dx}x .
$$
每个固定 U 下用绝对值正弦乘积即可交换。$\xi<2/U$ 费用有界。因 $|a'|\le1-\delta/2$，在同一正频块的其余积分中，两枚低频为 $(1\pm a')(u-v')$，两枚高频为 $u+v'\pm a'(u-v')\gg_\delta U$。对 $x\ge\rho/2$ 的附加部分取绝对值，代价 $O(1+\log K)$。故
$$
 \Re B(u,v')\le 2\log\!\left(\frac{U}{1+|u-v'|}\right)
                                   +O_\delta(1+\log K).
$$
对于 $U=1$ 直接作有界估计。由于 $2c>1$，两频积分代价
$$
       U^{-4}\iint_{u,v'\asymp U}
             \left(\frac U{1+|u-v'|}\right)^{2c}du\,dv'
                    \ll U^{2c-3}.
$$
这证明 (6)。上文把 $K^C$ 放在指数外，微小相位总变差也只以 $C_0^j$ 记。

## 5　网格误差和微小因子费用

取 $U,V\le L^{20}$。若实形状 t 和连续点 $(\tau,\gamma r)$ 属于 §3 同一大素数格组，全部坐标的相对差 $\ll k\epsilon$。对实际分母有
$$
                   W_U(x)\gg z^j B_q W^*(r).
$$
因为 $p>Y$ 必有对应 $r_i\ge\rho/2$，而实对数与大因子对数之和 s 的比值为 $1+O(H^5/L)$，连乘 $k\le100H$ 项只付绝对常数。即使一个格穿过 Y，(7) 仍有余量。

逐项替换正弦因子，每个未换因子用 $C\min(1,U t_i)$，变化的一个用相对差乘 $CUt_i$。因此
$$
 |T_U(t)-T_U(\tau,\gamma r)|
   \ll C^k k^2\epsilon(1+U) m_U U^{-1}
                         B_q\prod_i\min(1,U r_i) .                  \tag{8}
$$
取 $F(x)=(b')^{2k}|T_U(t)|^2/W_U(x)$。在 (5) 中可用 (6) 的平方项加 (8) 的平方项，各乘 $C(b')^{2k}/(z^j B_q W^*(r))$ 作 $F^+$。在实际盒上成立后，用同一表达式无条件放开至全单纯形。网格误差除去 $m_U^2\epsilon^2$ 后合计至多 $L^{C_1}$，这里 $C_1$ 不依赖 D。具体地，$C^k k^4$ 至多固定对数幂，微小素因子绝对和用 $\sum_{q\le Y_0}1/q\ll1+\log H$，而
$$
    \int\prod_i\min(1,U r_i)\,d\nu_h
                \le (1+\log U)^{h-1}/(h-1)! .
$$
最后一式在分子插入 $1=\sum r_i$，去掉一个因子再放开余下坐标。按 h 求和给 U。取 D 足够大即使误差在 $V^z m_U^2$ 之外小于 $L^{-100}$。

由 (6)，只剩微小素因子的总费用，至多
$$
  \sum_{j\ge0}\frac{C^j}{j!}
            \left(\sum_{q\le Y_0}^{\rm prime}
                    \frac{\min(1,U\log q/L)}q\right)^j
    \ll \exp\{C'\min(UH^4/L,1+\log H)\}
    \ll_{\epsilon'} U^{\epsilon'}
$$
对任意固定 $\epsilon'>0$。这里按 $U\le\sqrt L$ 或更大分开，最后一个下标只指 $\epsilon'$。综上得到
$$
 \mathcal M_N^K\!\left((b')^{2k}
               \frac{|T_U(t)|^2 W_V(y)}{W_U(x)}\right)
       \ll_{\epsilon'} K^C V^z m_U^2 U^{2c-3+\epsilon'}.              \tag{9}
$$
若第一项是 $P(k,t)$，取 $U=1,m_1=1$。这时可直接用 (3)、(4)，因为 $k=1$ 只有最大素因子。

## 6　两端合并与极限形状

记反面的对应频块为 $T'_V$，尺度权为 $m'_V$。用 (9) 和对换版本作 Cauchy，得
$$
 \mathcal M_N^K\!\left(b^{k+\ell}|T_U(t)T'_V(w)|\right)
   \ll_{\epsilon'}(b/b')^K K^C m_U m'_V
                        (UV)^{(2\sqrt2 b'-3+\epsilon')/2}.            \tag{10}
$$
这一步只用 $k+\ell\ge K$，以及 $z+2c=2\sqrt2 b'$。K 可直接求和。先取 b' 充分靠近 b，再取 $\epsilon'$ 充分小，使右端指数小于 $-\sigma$。

**极大层、极大频率和例外地址。** 逐行 $|T_U|\ll m_U 2^k/U$。对任意固定 $A\ge1$，
$$
 \sum_{n\le N}\mu^2(n) A^{\omega(n)}
   \le N\prod_{p\le N}(1+A/p)\ll_A N L^A .
$$
故全表 Cauchy 给不带 K 的粗上界
$$
       \ll L^{2+4b^2}\frac{m_U m'_V}{UV} .
$$
若 $\max(U,V)>L^{20}$，该式远小于 $m_Um'_V(UV)^{-\sigma}$，还可把 $\sigma$ 略增。若 $\max(k,\ell)>100H$，只在超过的那一侧把 $2b$ 换成 $4b$，再付 $2^{-100H}$，则 $L^{2+10b^2}2^{-100H}=O(L^{-50})$。最后，含某个 $p\mid N,\ p>Y_0,\ p\mid x$ 的行至多 $O(N L/Y_0)$，用前式高矩与 Hölder，得到任意负对数幂乘 $m_Um'_V/(UV)$。这些论证对素数指示 P 的约定完全相同。于是在全部频率上都有
$$
      \mathcal M_N(b^{k+\ell}|T_U T'_V|)
                       \ll m_Um'_V(UV)^{-\sigma}.                   \tag{11}
$$
对二倍 U 求和，$\sum U^{-\sigma}\min(1,(\alpha U)^2)\ll\alpha^\sigma$。反面同理。由绝对求和得 (1) 及其尺度版。

**取极限。** 沿任意无界偶数列，可进一步取子列，使每个固定 $k,\ell$ 的实际配对测度在 $\Delta_k\times\Delta_\ell$ 的内部依紧支撑连续检验收敛，记为 $\mu_{k\ell}$。只要固定内盒，§2 取 $V=1$，$W_1(y)$ 在反面内盒上有正下界，§3 给局部有限性。第一层按单点处理。还可得到下述边际上界。对 $\rho$、K 如 §2，若 $k<2K$ 且 F 非负连续内支撑，则
$$
 \sum_{\ell<2K}\int F(t)
       \prod_{i\le\ell}\left[\min(1,Vw_i)
                    z^{1_{w_i<\rho/2}}\right]\,d\mu_{k\ell}
          \ll_I K^C V^z\int F\,d\nu_k.                               \tag{12}
$$
确实 (3)–(5) 可在所有 $k,\ell<2K$ 同时用，固定内盒最终没有微小素因子。实际的 $W_V$ 对右端实对数的换算如 §5。非负下半连续权从下面取紧支撑逼近即可。两个方向都成立。这里给的是带权边际，不要求联合密度对 $\nu_k\otimes\nu_\ell$ 有界。

在上述子列上，
$$
 \lim_N\mathcal M_N(D_k f\,D_\ell g)
         =\sum_{k,\ell}\int D_k f\,D_\ell g\,d\mu_{k\ell}.            \tag{13}
$$
允许乘任意有界的层数函数，亦可把任一项换成 P、取绝对值或乘 $b^{k+\ell}$，b 仍取 (1) 范围。先用略大的 b 去高层，用 (11) 去高频。固定 k 和固定频块，$|T_U|\ll_{k,U}\prod t_i$。要排除第一端有坐标 $<\eta$ 的行，按 (9) 的一侧平方再令另一侧保持不变。有微小因子的部分在 §5 的指数级数中只留 $j\ge1$，代价 $O_{U}(H^4/L)$。无微小因子的部分用 (5)，$|T_U|^2/W_U\ll_{k,U}\prod r_i$，在 $\min r_i<2\eta$ 上积分为 $O_{k,U}(\eta)$。故可先取极限再令 $\eta\downarrow0$。另一端同理。由此有 (13)。同样可插入任何固定的 $P^-(xy)>L^B$ 粗筛或 $P^-(xy)>Y_0$，因为每个内盒最终不受影响。有限含筛测度和全体平方自由测度在式 (13) 上给相同极限。

## 7　临界校准

定义 $\mathcal B(f,g)$ 为 (13) 右边，允许在任一位置写 P 或写一个已经做过 $D$ 的层函数。以下归一使
$$
 G=\mathcal B(P,P)
$$
为子列上真实有序素数对数目乘 $L^2/(S|I|N)$ 的极限。请留意此处以 S 归一。

对 $|a|,|b|<1$，
$$
\begin{aligned}
     \mathcal B(f_a,f_b)&=4  &&(a+b\ge0),\\
     \mathcal B(f_a,P)&=\mathcal B(P,f_a)=2 &&(a\ge0).
\end{aligned}                                                       \tag{14}
$$
两端的 a、b 可取负，但首式仅用和非负的方向。证明从 CROSS §§2–3 的通常校准出发。先取 $a+b>0$。在每一端用 $R_z$，$z=L^B$ 且 B 为足够大的固定数，以
$$
    \frac{\log x}{2}\sum_{d\mid x}\mu(d)
              f_a(1-2\log d/\log x)
        =\sum_{\substack{d\mid x\\d\le x^{(1-a)/2}}}
                     \mu(d)\left(\frac{1-a}{2}\log x-\log d\right)
$$
为实际权。两个模的乘积 $\le N^{1-(a+b)/2}$，小筛展开模数的乘积 $\le\exp(O_B(H^2))$。每组同余用部分求和，随 x 的截点是单调条件，系数总变差 $O(L^2)$。CROSS (6) 的 CRT 误差有幂余量。Euler 计算中截点是固定正幂，若它小于 $N^{1/4}$，把该处的 $1/8,1/4$ 换成更小固定常数即可。常数项 $\tfrac{1-a}2\log x$ 仍为 $O(L)$，主项仍为 $|I|NS$。真素数一侧在 $a>0$ 时用 CROSS (5) 的通常 BV。粗筛后含某 $p^2\mid xy,\ p>L^B$ 的贡献用除数矩和大 B 删除。此处 $p^2\mid xy$ 还可包含两边各一个 p，此时必 $p\mid N$，另按 $\sum_{p\mid N,\ p>L^B}N/p\ll N L^{1-B}$ 处理，或只删各自的平方。$\log x/L,\log y/L=1+O_I(1/L)$，(1) 允许恢复归一。故 (14) 的开区间版本成立。

令 a 或 b 从上方趋于原值。§§4–6 对折点位置在紧内部一致，固定频块按位置连续，可由 (11)、(13) 去尾。故临界 $a+b=0$ 及 $a=0$ 也成立。不用将绝对值取在未经展开的长长区间里。取 $a=b=0$，由 $D_k(v_+)$ 在奇层只剩 P，就得到 EVEN (4) 的子列式。由于 (14) 对任意子列的极限都成立，也有原始偶中心序列的归一 $o(1)$ 版本。

**更一般的等式。** 若 f、g 在 $[-1,1]$ 上为分段光滑连续折线或光滑，分别在 $v<a,\ v<b$ 为零，$a+b\ge0$，仍有
$$
    \mathcal B(f,g)=4 f'(1-)g'(1-),
    \qquad
    \mathcal B(f,P)=\mathcal B(P,f)=2f'(1-)\quad(a\ge0).              \tag{15}
$$
先考虑支撑端点严格在 $(-1,1)$ 内、折点及曲率支撑距 1 有正余量的函数。把二阶导数作为有限测度，即为 $f_u$ 的叠加，应用 (14)。对一般固定光滑 f，可在 x 足够大时直接作 CROSS 校准。按 $\log d/L$ 在零处 Taylor 展开，用 ENDPOINT §三的有号对数矩，额外常数项由 $\sum\mu(d)/d$ 的任意负幂抵消。最后临界由把函数向右平移、(11) 一致尾及连续性取得。这里假定 $a,b\in(-1,1)$，折点在同一区间，光滑函数可在两端延拓。

## 8　输入和后续

[Ford 筛讲义](https://ford126.web.illinois.edu/sieve2023.pdf#page=18) 实读第 17–19 页定理 2.3、$(\Omega)$、$(\Omega_0)$、定理 2.4 及相邻推导，另对照第 19–21 页定理 2.5 和双素数筛例。实用定理为 2.4。其余固定输入沿 [ENDPOINT](../X61/ENDPOINT.md) 与 CROSS。这里的 (14) 和 (15) 记录低模已定的边际；由它们挤出的有限层约束另列，见 [GATE](GATE.md)。
