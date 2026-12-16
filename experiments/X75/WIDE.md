# 光滑窄带可到任意小的固定对数幂差

2026-12-16 [B]。[推过] 依赖 [TILT §§3–7](TILT.md) 的同侧平方与经典输入。此处加入 X18 的最小素因子分层，另取两侧互为倒数的倾斜权。可替换 [CROSS §4](CROSS.md) 中的过渡带。$\eta>0$ 固定，以下取 $\eta<1/2$。

## 1　两种绝对配对

沿用 TILT 的 $x+y=N,L,H,I$。令 $1\le s\le S=L^{1-\eta}$。取
$$
 D_s(x)=R_z(x)\sum_{d\mid x}\mu(d) F_s(x,d),
$$
其中 $z=1$ 或 $L^b$，$b>0$ 固定，$\log d$ 支撑在 $[\delta L,(1-\delta)L]$ 中某长 $O(s)$ 区间内，$\delta>0$ 固定。$F_s$ 在坐标 $(\log(x/N),\log d)$ 中连续，关于第二坐标的 $i=0,1,2$ 阶导数为 $O(s^{1-i})$；对第一坐标再求一次导后同样成立。对不同的 $s$ 允许不同的带中心。若 $F_s$ 的 $x$ 支撑由 $I$ 硬截，导数只在窗内要求。给定另一组 $D'_r$，$1\le r\le S$。则
$$
 \begin{split}
    \sum_{x/N\in I}\Lambda(y)|D_s(x)|&\ll N L^{-.05\eta},\\
    \sum_{x/N\in I}|D_s(x)D'_r(y)|&\ll N L^{-.12\eta}.              \tag{W1}
 \end{split}
$$
若 $1\le s\le (b+2)H$，以下不剥最小素因子，直接取 $\lambda=s$，用原粗筛或空筛，损失若干 $H$ 幂。该处理也允许这一类核分段且只满足 TILT 的条件，大小与变差各乘固定 $H$ 幂。

## 2　按最小因子分层，在两端使用不同权

令 $\mathcal P=\{p\nmid N:\ e^S<p\le Z\}$，$Z=\exp(L^{1-\eta/4})$，$V=\exp(L^{1-\eta/100})$，$w(n)=t^{\Omega_{\mathcal P}(n)}$，$t=.7$。记
$$
      u=\tfrac{3\eta}4(1-t)=.225\eta,\qquad
      v=\tfrac{3\eta}4(1/t-1)=.321428\ldots\,\eta.
$$
给 $s>(b+2)H$ 时的每个 $x$ 写
$$
 \lambda_s(x)=\min(\log P^-(x),s),\qquad
 U_s(x)=\frac{\lambda_s(x)^{3/2}}{\sqrt{s}\,w(x)}.
$$
小尺度按前述约定把 $\lambda_s=s$。将 $x$ 分成 $q=1$ 或 $q=P^-(x)\le e^s$ 两类，前者是 $x$ 无 $\le e^s$ 的因子。粗筛 $R_z(x)$ 使 $q>1$ 时总有 $q>z$。小尺度仅有 $q=1$，无额外筛。写 $x=q n$，$\lambda=s$ 或 $\lambda=\log q$。若 $q>1$，在对应层恰有
$$
 D_s(qn)=\sum_{d\mid n,\ (d,q)=1}\mu(d)\,[F_s(qn,d)-F_s(qn,qd)].   \tag{W2}
$$
即使 $q^2\mid x$ 也成立，因只把含一枚 $q$ 的平方自由除数配对。$n$ 无小于 $q$ 的素因子。若 $q=1$ 取原来的核，$n$ 带这一层的完整粗筛。新核的高度和一阶 $\log d$ 导数分别为 $O(\lambda),O(\lambda/s)$，由中值定理，支撑长 $O(s)$。

反面权用以下两种。第一种 $Q(y)$ 只要求对 $p\le V,\ p\nmid N$ 有 $p\nmid y$，故 $\Lambda_{\rm pr}(y)\le L Q(y)$。第二种取 $1\le B\le S$，
$$
 Q(y)=\frac1{w(y)}1_{\forall p\le e^B,\ p\nmid N:\ p\nmid y}.
$$
还允许 $B=0$ 表示完全不预筛。为上界 $U_r(y)$，将 $\lambda_r(y)$ 放入对数尺度 $(B,2B]$，$B=r/2,r/4,\ldots$，最后一组包含 $\lambda_r\le 2$，用 $B=0$。各组乘 $O((1+B)^{3/2}/\sqrt r)$。小尺度直接用 $B=0$ 和 $O(\sqrt r)$。于是若写
$$
         K_Q=L^{-1+\eta/100}\quad\text{或}\quad
         K_Q=L^v/(1+B),
$$
第二种按这些系数求和后不超过 $H^C L^v$。

## 3　同侧平方在每层的估计

对固定 $q$，层内有
$$
 \sum_{x=q n,\ x/N\in I}^{\rm 层} |D_s(x)|^2 w(x)Q(y)
          \ll \frac Nq H^C\,\frac{\lambda^2}{s} L^{-2u} K_Q ,
                                                                        \tag{W3}
$$
以及
$$
 \sum_{x=q n,\ x/N\in I}^{\rm 层} w(x)^{-1}Q(y)
          \ll \frac Nq H^C\,\frac1\lambda L^v K_Q .                 \tag{W4}
$$
(W4) 只需第一种 $Q$。以下给出相对于 TILT 的全部参数变化。

1. TILT §3 的两绝对卷积截断将 $V$ 换成上述值，仍有 $V^{H^2}=N^{o(1)}$。可按固定 $n\asymp N/q$ 和 $y=N-qn$ 计尾。对 $y$ 的截断，若 $p=q>1$ 在 $Q$ 中出现，因 $q\nmid N$ 才会允许，$p$ 永不整除 $y$；直接删掉。于是对所有其余截断积 $d$，$d\mid y$ 只选一个模 $d$ 的类。为说明长尾一致性，若 $d>V^{H^2}$ 为 $V$-光滑且 $d\mid y$，则有因子 $d'\mid y$ 在 $(V^{H^2},V^{H^2+1}]$。对这样 $d'$ 使用 $O(N/(qd')+1)$ 即可，$V^{H^2+1}=N^{o(1)}$，用 $1-1/\log V$ 的调和尾。绝对卷积和的固定高矩在这些 $y$ 上也只有固定对数幂。可直接对 $\tau_k(y)$ 用至少一个最长因子的估计，在 $q>1$ 且 $q\mid N$ 时先写 $y=q(N/q-n)$。$w^{-j}$ 的大素数幂因子如下处理。在所有 $p\in\mathcal P$ 的部分，$t^{-j\Omega_{\mathcal P}(y)}$ 的固定次矩可在 $y$ 上按小因子截断。若带内部分 $\le N^{1/4}$，按所有 $d\mid y,\ d\le N^{1/4}$ 展开，上界为完整绝对 Euler 乘积。若带内部分 $>N^{1/4}$，其总对数为 $\le L$，逐个乘入素数直到超过 $N^{1/8}$，重复分组，每组在 $[N^{1/8},N^{1/4}]$，最后一组可能更短，组数至多 9。至少一组的 $\Omega$ 不小于全数的 $1/9$，故原权至多某个 $d\mid y,\ d\le N^{1/4}$ 的 $t^{-9j\Omega_{\mathcal P}(d)}$。总平均仍被 Euler 积控制。$\tau_k$ 在 $q\nmid N$ 时可直接按 $y\equiv N\bmod q$ 和固定除数矩估计；$q\mid N$ 时用 $\tau_k(qm)\le k\tau_k(m)$。这些估计也给绝对截断尾和任意固定除数幂的乘积误差。与 $n$ 有关的截断按普通倍数，长度 $\asymp N/q$ 足够。总误差可取每层 $O_A((N/q)L^{-A})$。
2. 在 $n=gabc$ 做 (T5)。筛掉 $g,a,b$ 的 $q$ 因子，$c$ 不须筛 $q$，因为 (W2) 只要求除数避开 $q$。大 $a,b$ 类照 TILT §4，单位条件换为 $qgc$ 与模互素。粗筛的素数最多到 $e^s\le e^S$，$Z<V$，所以 (T4)、Siegel–Walfisz 前的光滑卷积调和尾和导子分组仍有任意负对数节省。小 $a,b$ 类仍有两个普通长变量 $g,c$，因 $q=N^{o(1)}$，可适当缩小 TILT 中的 $\delta$。
3. $c$ 的积性权是 $w(c)$ 乘本层预筛。按 TILT §5 取平均，将 $G$ 换成 $qgab$。局部因子 $R(q)$ 有界，若预先在 $Q$ 删去了 $q$ 则为 1。小素数 $p<e^\lambda$ 在 $c$ 一侧的删筛贡献 $1/\lambda$，反侧 $y$ 的预筛贡献 $1/(1+B)$ 或 $1/\log V$，即使两段重合也可相乘，因为同一素数去两类的密度 $1-2/p\le(1-1/p)^2$；$p\mid N$ 在反侧被放宽，代价 $H^C$。$\mathcal P$ 在 $w$ 一侧给 $L^{-u}$，第二种 $Q$ 的 $1/w$ 给 $L^v$，局部交叉的误差仅 $O(1/p^2)$。小尺度把 $1/\lambda$ 的损耗放入 $H^C$。故 $M(1)\ll H^C L^{-u}K_Q/\lambda$。同理把 $w$ 换成 $1/w$ 就得到 (W4)。$g$ 的正调和质量在每个 $\log$ 长 1 的桶内由 TILT (T9) 同法得 $O(H^C L^{-u}/\lambda)$。
4. 短区间的 Möbius 块如下节。它产生 $O(H^C\lambda^2/s)$ 的 $L^2$ 平方根代价。两核在 $g$ 上合用一个长 $O(s)$ 的对数桶。代入 (T10) 后，总因子为
$$
 \frac{L^{-u}K_Q}{\lambda}
     \frac{s L^{-u}}\lambda \left(\frac{\lambda^2}s\right)^2
                    =\frac{\lambda^2}{s}L^{-2u}K_Q,
$$
即 (W3)，省去共同的 $H^C$。

## 4　平滑卷积的 $1/s$

在 TILT (T10) 中不对 $a',b'$ 作硬桶截断来应用 (T8)。原先区分长短使用的 $a\le N^{\delta/4},b\le N^{\delta/4}$ 上界改为各自光滑乘 $\chi(\log a/L),\chi(\log b/L)$，$\chi=1$ 于 $[0,\delta/5]$，$\chi=0$ 于 $[\delta/4,\infty)$。其补集仍有两个长 Möbius 变量，按 TILT §4 处理。于是对于固定 $x,k,g$，只需估计一个完整光滑和
$$
             \sum_{d\ge1}\frac{b_M(d)}d\,F(\log d-u_0),             \tag{W5}
$$
其中 $b_M=\mu*\lambda_M$ 的定义跟随 TILT §6，$M$ 可再包含 $q$；$u_0$ 为原带中心减 $\log(gk)$，$F$ 支撑 $[-C s,Cs]$，$|F|\ll\lambda,\ |F'|\ll\lambda/s$。光滑切换因子也满足此界。小尺度有额外 $H^C$，直接用 (T8) 分长 1 的桶即可。

现对每个 $i\ge0$，
$$
   \sum_{i s\le\log d<(i+1)s}\frac{|\lambda_M(d)|}d
                      \ll H^C\lambda(1+i)^{-t}.                    \tag{W6}
$$
证明是 (T8) 的尺度化。截至 $e^{(i+1)s}$ 的绝对 Euler 积为 $O(H^C\lambda(1+i)^{1-t})$，因 $\le e^\lambda$ 的粗筛损失 $\ll\lambda$，$\mathcal P$ **从 $e^S\ge e^s$ 才开始**，故其倒数和至多 $\log(1+i)+O(1)$。模 $M$ 和 $N$ 的额外素因子只付 $H^C$。再用 $\log d$ 分解，长度 $s$ 内素数幂内和 $O(s)$，当 $i\ge1$ 除以 $is$ 得 (W6)。

对完整 $\mu$ 和，可直接用 $\sum_{m\le e^v}\mu(m)/m\ll_A(1+v)^{-A}$ 在 $v\ge0$ 上部分求和，得到
$$
 \left|\sum_m\frac{\mu(m)}m F(\log m-u)\right|
          \ll_A\frac{\lambda}s(1+\max(u/s,0))^{-A}.
$$
$u<-Cs$ 时为零。这个 $1/s$ 要求完整的光滑支撑，若另插入一个任意硬区间就不成立。将 (W6) 与此式卷积，(W5) 为零（$u_0<-Cs$）或
$$
       O\!\left(H^C\frac{\lambda^2}s
                    (1+\max(u_0/s,0))^{-t}\right).
$$
(T10) 中两个和的 $u_0$ 可取相同原带中心，乘积按 $\log g$ 的长 $s$ 桶求和，因 $2t>1$ 收敛。$k$ 的调和平方权与 TILT 相同。

## 5　反向配对

除 (W3) 以 $\lambda^{3/2}/\sqrt s$，再对层求和。$\sum_q q^{-1}\sqrt{\lambda/s}\ll1$ 来自 $q=1$ 及素数倒数的部分求和。故
$$
     \sum_{x/N\in I} |D_s(x)|^2\,Q(y)/U_s(x)
                     \ll N H^C L^{-2u}K_Q.
$$
(W4) 乘 $\lambda^{3/2}/\sqrt s$ 再求和给
$\sum U_s(x)Q(y)\ll N H^C L^{v}K_Q$。取第一种 $Q$，两式 Cauchy 和素数幂误差后得到单真素侧上界 $N H^C L^{\eta/100+v/2-u}$，指数小于 $-.054\eta$。取第二种 $Q$，按 §2 各 $B$ 求和，
$$
        \sum_{x/N\in I}|D_s(x)|^2 U_r(y)/U_s(x)
                     \ll N H^C L^{v-2u}.
$$
反面同样，故双侧上界为 $N H^C L^{v-2u}$，指数小于 $-.128\eta$。吸收 $H^C$ 后得到 (W1)。

## 6　平滑越界的真实长短方程

取固定光滑单调 $\psi$，$0\le\psi\le1$，$t\le1$ 取 0，$t\ge2$ 取 1。置 $S=L^{1-\eta}$，
$$
  B_S(x)=R_z(x)\sum_{mn=x}\mu(m)
       \log(\sqrt x/m)\,\psi(\log(m/\sqrt x)/S),\quad
  A_S=R_z\Lambda-B_S.
$$
在 $A_S$ 中，除去 $m\le\sqrt x$ 的半截，余下是 $\sqrt x<m<\sqrt x e^{2S}$ 的平滑斜坡。按 $\log(m/\sqrt x)$ 的二倍尺度分解，每段都满足 §1，原点附近长度 1 用 TILT。于是与 $\Lambda$ 的配对可从 [EVEN](EVEN.md) 的半截替换成 $A_S$，误差 $o(N)$。对 $[A_S,A_S]$，把两端都分成 $\log(m/\sqrt x)\le-4S$ 留 1、到 $-3S$ 平滑降至 0 的远短段及其余。远短段相乘仍按 [CROSS §2–3](CROSS.md) 的 CRT 校准。若一端远短，另一端整个 $A_S$，也有相同校准，因为两个模数乘积上界 $O(N e^{-S})$，且远短及 $A_S$ 的开关均可表示为正测度平均截点，局部 Euler 估计一致。余下两端都在 $O(S)$ 的斜坡上，计 $O(H^2)$ 对切片，用 (W1) 第二式即得。故
$$
       G=|I|N S(N)+[B_S,B_S]+o(N).                                \tag{W7}
$$
后者是 (CROSS 4) 加上两个 $[0,1]$ 开关，保留正对数权，$m>\sqrt x e^S,\ r>\sqrt y e^S$。短端 $n,s$ 满足 $N/(ns)\gg e^{2S}$。这只把阈值推进到远离平衡区的有号直线和，(W7) 本身没有给出它的必要单边界。

## 7　勘误

§2 小尺度约定 $\lambda_r=r$，故 $U_r=r/w(y)$，以 $B=0$ 上界的因子应为 $O(r)$。这里 $r\le(b+2)H$，该因子吸收于 $H^C$。这不改变 (W1) 的指数。
