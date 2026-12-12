# T33　固定筛深的伸缩协方差

**分级**　以下各编号结论均为 `[猜想]`（完整证明草稿，待独立审稿）。对象是固定有限筛的有序表示数。平移、窗口和增长筛深见同目录 `T33-windows-and-shifts.md`。

## 1　对象与极限

设实数 $w\ge2$，$P=\prod_{p\le w}p=2Q$，$A(n)=1_{(n,P)=1}$，自然数从 1 起，$r(N)=\sum_{a=1}^{N-1}A(a)A(N-a)$。记
\[
 m(N)=\prod_{p\mid P}(1-\rho_p(N)/p),\qquad D(N)=r(N)-Nm(N),\qquad \delta=\varphi(P)/P.
\]
每模 $p$ 排除 $0,N$ 两类，重合时只排除一类。中国剩余定理给出每周期恰有 $Pm(N)$ 个可取的 $a$。由于 $A(0)=0$，可在 $0\le a<N$ 计数。于是 $r(N+P)=r(N)+Pm(N)$，$D(N+P)=D(N)$。下文 $E$ 是均匀取模 $P$ 的偶类，记 $a_p=(p-2)/(p-1)$（$p\mid Q$），$A_0(N)=\prod_{p\mid Q,\ p\nmid N}a_p$。在偶数上 $m(N)=\delta A_0(N)>0$。

定义 $B(x)=\{x\}-1/2$（$x\notin\mathbb Z$），$B(x)=0$（$x\in\mathbb Z$）。它是奇的 1 周期函数。下文得到 $D(-N)=-D(N)$，故 $ED(N)=ED(kN)=0$，分层到 $p\mid N$ 或 $p\nmid N$ 也成立。对每个固定正整数 $k$，有界周期序列的初段平均收敛到一周期平均。因此题中的 $C_w(k)=E[D(N)D(kN)]$、$V_w=E[D(N)^2]$ 都存在。正确的 Pearson 分母是 $\sqrt{V_w W_w(k)}$，其中 $W_w(k)=E[D(kN)^2]$。方差为零时相关无定义，例如 $w=2$ 时 $D\equiv0$。

## 2　端点锯齿与消去

`[已知定理+出处]` 上节的 $Pm(N)$ 是 Nagell totient $\theta(N,P)$。Salazar 的 Prop. 4.3 将无序计数转为有序计数，Prop. 4.4 给出同一仿射周期性，均读到原文。下文的二变量端点计算是 Popoviciu 公式的半权形式，Beck–Robins 书中 Thm 1.5 读到原文，Popoviciu 原论文没读到。[Salazar](https://arxiv.org/pdf/2609.22305) · [Beck–Robins](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/beckrobins2.pdf)

用 $A(a)=\sum_{d\mid P,\ d\mid a}\mu(d)$ 展开两因子。在闭区间 $[0,N]$ 上给两端各半权，总计数等于 $r(N)$。写 $d=tu,e=tv$，$t=(d,e)$。因 $P$ 平方自由，$t,u,v$ 两两互素。须有 $t\mid N$，记 $M=N/t$。设 $r_0=u(M\bar u\bmod v)$，则 $a/t\equiv r_0\pmod {uv}$，横线是相应模数下的逆。模 1 的 $B$ 项一律取零。将等差数列在 $[0,M]$ 上的两个取整端点相减，得半权个数
\[
 M/(uv)+B(-r_0/(uv))-B((M-r_0)/(uv))
 =M/(uv)-B(M\bar u/v)-B(M\bar v/u).
\]
具体地，$\lfloor x\rfloor=x-B(x)-1/2+1_{x\in\mathbb Z}/2$，端点的半权正好消去两个指示项。$(M-r_0)/v\equiv M\bar v\pmod u$。线性项之和等于 $Nm(N)$，因为每个相容的同余类密度为 $1/(tuv)$，对这组密度作同一次容斥就得到上一节的 CRT 密度。

两锯齿交换 $u,v$ 后相等。对分母 $u$ 固定，令 $s=tv$，其逆在模 $u$ 意义取值。对每个 $s\mid P/u$，系数为 $\mu(u)\sum_{t\mid(s,N)}\mu(s/t)$，即 $\mu(u)\mu(s)1_{(s,N)=1}$。故对一切 $N\ge1$
\[
 D(N)=-2\sum_{u\mid P}\mu(u)\sum_{s\mid P/u}\mu(s)1_{(s,N)=1}B(N\bar s/u).\tag{1}
\]
这也证明了奇性，给出完全有理的逐点除数公式。将 (1) 代入一个偶周期里的任意两个线性统计量即可得到有理二阶矩。

## 3　乘法特征展开

固定 $g=(N,P)$，写 $Q'=P/g$，$n=N/g\in(\mathbb Z/Q')^\times$。将 (1) 的 $u$ 写成 $u=eb$，$e\mid g, b\mid Q'$，此时 $s\mid Q'/b$。令 $T_hF(n)=F(hn)$。写 $B_b(n)=B(n/b)$，把 $e$ 换成 $g/e$，则
\[
 D(gn)=-2\mu(g)\sum_{b\mid Q'}\mu(b)
 \prod_{p\mid g}(1-T_p)\prod_{p\mid Q'/b}(1-T_{p^{-1}})B_b(n).\tag{2}
\]
所有乘子均为模 $b$ 的单位。由 CRT，把单位群的特征按非平凡的局部特征所在素数组成的导子 $f$ 分类。对平方自由 $b$，各特征唯一来自 $f\mid b$ 上的本原特征 $\chi$。约定 $\chi$ 在与 $f$ 不互素的数上为零，在其余整数上按模 $f$ 取值。令
\[
 S_f(\bar\chi)=\sum_{1\le x\le f,\,(x,f)=1} B(x/f)\bar\chi(x).
\]
按 $x\leftrightarrow -x$ 配对可知偶特征的系数为零。若 $p\nmid b$，在模 $bp$ 的单位上求此和，先把模 $b$ 同一类的所有 $p$ 个提升相加，再减去 $p\mid x$ 者。由 $\sum_{j=0}^{p-1} B((y+j)/p)=B(y)$（小数部分直接相加，整数处用奇性），所得和是原和乘 $1-\bar\chi(p)$。因此 $B_b$ 的 $\chi$ 系数为
\[
 \frac{S_f(\bar\chi)}{\varphi(b)}\prod_{p\mid b/f}(1-\bar\chi(p)).
\]
把它代入 (2)，$T_h$ 的特征值为 $\chi(h)$。$p\mid Q'/f$ 的两组因子合并，余下 $b$ 的和为 $\mu(f)\prod_{p\mid Q'/f}a_p/\varphi(f)$。在所取的偶类上 $2\mid g$，故这里的 $a_p$ 都已定义。最后用 $\chi(n)=\chi(N)/\chi(g)$ 和恒等式 $-(1-z)/z=1-\bar z$（$|z|=1$），将 $p\mid g$ 的因子并入同一乘积。得到
\[
 D(N)=A_0(N)\sum_{f\mid Q}\ \sum_{\chi\bmod f}^{\rm prim,odd} b_\chi\chi(N),\qquad
 b_\chi=\frac{-2\mu(f)S_f(\bar\chi)}{\prod_{p\mid f}(p-2)}\prod_{p\mid P/f}(1-\bar\chi(p)).\tag{3}
\]
在 $f\nmid Q'$ 的项里 $\chi(N)=0$，故扩充求和合法。$p=2$ 始终出现在末乘积。复共轭的特征成对，(3) 取实值。

`[已知定理+出处]` 写 $P=6R$、$R>1$，取 $N=2tR$。式 (3) 只可能留下实特征 $\chi_3$，其 $S_3=-1/3$、$\chi_3(2)=-1$。若 $3\mid t$ 则 $D=0$，否则 $A_0=1/2$，故统一有 $D(2tR)=(2/3)\chi_3(t)\prod_{p\mid R}(\chi_3(p)-1)$。这正是 Salazar Thm 4.7 的有序余项，因 $R>1$ 对角表示不存在。该子列及相位乘积已有，全文式 (4)(5) 则保留所有导子并作二阶平均。[Salazar, Thm 4.7，读到原文](https://arxiv.org/pdf/2609.22305)

## 4　闭式、素数幂和分层

统一取 $X_\gamma=D$（$\gamma=1$）或 $D/\sqrt{m}$（$\gamma=1/2$）。则 $X_\gamma=\delta^{\gamma-1}A_0^\gamma\sum b_\chi\chi$。对每个 $p\mid Q$ 记
\[
 l_p=a_p^\gamma,\qquad v_p=(p-1)l_p^2/p,\qquad t_p=v_p+1/p,\qquad u_p=(1+(p-1)l_p)/p.
\]
在下式的求和中，$(f,\chi)$ 遍历 (3) 的同一张表。定义非负的能量权重、总能量和期望
\[
 T_\chi=\delta^{2\gamma-2}|b_\chi|^2\prod_{p\mid f} v_p\prod_{p\mid Q/f}t_p,\qquad V=\sum_\chi T_\chi,\qquad \langle F\rangle=\sum_\chi T_\chi F(\chi)/V.\tag{4}
\]
记 $R_k=\{p:p\mid(k,Q)\}$，$M_k=\langle\Re\chi(k)\rangle$，$I_k=\langle1_{(k,f)=1}\rangle$。闭式为
\[
 C(k)=V M_k\prod_{p\in R_k}u_p/t_p,\quad W(k)=V I_k\prod_{p\in R_k}1/t_p,\quad
 f_w^{(\gamma)}(k)=\frac{M_k}{\sqrt{I_k}}\prod_{p\in R_k}\frac{u_p}{\sqrt{t_p}}.\tag{5}
\]
取 $\gamma=1$ 就是题定的原始二阶矩。证明如下。偶类均匀等价于奇素数 $p\mid Q$ 的余数独立均匀。权只区分零与非零类，因此内积中只要有一个素位的两特征不同，就在该位单位群上求和为零。若其中一者非平凡，该位的零类也无贡献。对角项上，非平凡位的 $E[l_p^{2\cdot1_{p\nmid N}}|\chi_p(N)|^2]=v_p$，平凡位为 $t_p$。这给 $V$。伸缩时 $\chi(kN)=\chi(k)\chi(N)$。若 $p\mid(k,f)$ 整个右变量的该项消失。其余 $p\in R_k$ 上，$kN\equiv0$ 恒成立，局部因子在交叉矩中从 $t_p$ 变成 $u_p$，在右方差中从 $t_p$ 变成 1。即得 (5)。

令 $B_p=u_p/\sqrt{t_p}$（仅此处用作标量），$B_2=1$。对素数 $p\le w$ 和 $j\ge1$，
\[
 f_w^{(\gamma)}(p^j)=B_p\langle\Re(\chi(p)^j)\rangle/\sqrt{I_p},\qquad
 f_w^{(\gamma)}(pq)=B_pB_q\langle\Re(\chi(p)\chi(q))\rangle/\sqrt{I_{pq}}\quad(p\ne q).\tag{6}
\]
特别地，平方改变相位的次数，不改变右方差。对奇素数 $p\mid Q$、$k=p^j$，令 $I=I_p,M=M_{p^j}$，两层的相关为
\[
 f_{p\mid N}=M/I,\qquad f_{p\nmid N}=M\big/\sqrt{I\,[I+(1-I)t_p/v_p]}.\tag{7}
\]
在 $p\mid N$ 层仅存 $p\nmid f$，左右方差同为 $VI/t_p$，协方差为 $VM/t_p$。在另一层，左右方差分别为 $V[I l_p^2/t_p+(1-I)p/(p-1)]$、$VI/t_p$，协方差为 $VMl_p/t_p$，证明了 (7)。在两层方差均非零时符号相同，$p\mid N$ 层的绝对值至少一样大，若 $M\ne0$ 且 $0<I<1$ 则严格较大。$p=2$ 只有整层。

## 5　有限余切和与数值积分

为避免显式遍历 $\varphi(Q)$，可以在 (4) 上作重要性抽样。下面写出程序实际积分的**有限**表达式。对原始奇特征，诱导到模 $h$（$f\mid h\mid P$）后记 $\chi_h(n)=\chi(n)1_{(n,h)=1}$，
\[
 L_h=\frac{\pi}{h}\sum_{1\le n<h/2}\chi_h(n)\cot(\pi n/h),\qquad
 |S_f|^2=\frac f{\pi^2}|L_f|^2,
 \qquad L_P=L_f\prod_{p\mid P/f}(1-\chi(p)/p).\tag{8}
\]
为证明第一等式，对 $B(n/f)$ 作离散 Fourier 变换。在非零频率 $j$，$\sum_nB(n/f)e^{-2\pi ijn/f}=i\cot(\pi j/f)/2$，由有限等比级数求导即得，零频为零。逆变换后乘 $\bar\chi(n)$ 求和，出现 $\sum_n\bar\chi(n)e^{2\pi ijn/f}=\chi(j)\tau(\bar\chi)$。$j$ 为单位时由换元得到，非单位时 CRT 在 $p\mid(j,f)$ 的非平凡素位求和为零。对 $j$ 求平方和，用 Parseval 得 $|\tau|^2=f$。合并 $j$ 和 $f-j$，即得 (8) 中的模长公式。为证明最后一式，将半和写成全和的一半。由 $\prod_{a=0}^{p-1}\sin(x+a\pi/p)=\text{常数}\cdot\sin(px)$ 的对数导数，模 $h$ 的 $p$ 个提升的余切和为 $p\cot(\pi n/h)$。删去 $p$ 的倍数，得到 $L_{hp}=(1-\chi(p)/p)L_h$。余切的极点从未进入单位求和。这里无需对无限级数截断。

(8) 给出能量中每一遗漏素数的相位因子
\[
 F_p(z)=\frac{|1-z|^2}{|1-z/p|^2},\quad |z|=1.\tag{9}
\]
其余相位依赖仍包括 $|L_P|^2$、奇性及导子约束。若将单个相位按均匀圆周积分，几何级数给出 $K_p=\int F_p=2/(1+1/p)$，且 $\int z^j F_p/K_p=-(1-1/p)/(2p^{j-1})$（$j\ge1$，圆周测度归一）。这是单个积分的恒等式。将实际特征当成独立圆周相位是另加的猜想。

每个奇素位有 $p-2$ 个非平凡选择。对 $\gamma=1$，提议将 $p$ 放入 $f$ 的权取 $s_p=pv_p/(p-2)=a_p$，留在外面的权取 $t_pK_p$，局部抽取后在内部的非平凡特征中均匀选择。总常数 $Z=(4/\pi^2)K_2\prod_{p\mid Q}(s_p+t_pK_p)$。由 (3)(4)(8) 逐项相消，样本权恰为 $Z1_{\chi\ \rm odd}|L_P|^2\prod_{p\mid P/f}F_p(\chi(p))/K_p$。$\gamma=1/2$ 只需乘以 (4) 两种 $\gamma$ 的局部权比。积分实现及不确定度见实验记录。

## 6　只含除数和 Dedekind 和的等价闭式

`[猜想]`（完整证明草稿，待独立审稿）。以下一式可直接用有理算术求 $V_w,C_w,W_w$。取 $R=Q/(k,Q)$、$\beta_p=1/[p(p-1)]$。对 $C_w(k)$ 取 $z=k$，$p\mid Q/R$ 时 $\tau_p=u_p$。对 $W_w(k)$ 取 $z=1$，这些素位改取 $\tau_p=1$。其余奇素位均取 $\tau_p=t_p$（本节 $\gamma=1$）。$k=z=1$ 的结果给 $V_w$。置
\[
 s_d^*(z)=\sum_{x\in(\mathbb Z/d)^\times} B(x/d)B(zx/d),\qquad
 \mathcal L_p=2-T_p-T_{p^{-1}},\quad T_hF(z)=F(hz)\quad(\bmod d).
\]
则所求二阶矩等于
\[
 4\sum_{d\mid R}\varphi(d)\prod_{p\mid d}\beta_p
 \prod_{p\mid R/d}(\tau_p-\beta_p)\prod_{p\mid Q/R}\tau_p
 \left(\prod_{p\mid P/d}\mathcal L_p\right)s_d^*(z).\tag{14}
\]
$z$ 是模 $d$ 的单位。$s^*_1=0$。对 $d>1$，容斥给 $s_d^*(z)=\sum_{b\mid d}\mu(d/b)s(z,b)$，其中 $s(z,b)=\sum_{x\bmod b}B(x/b)B(zx/b)$ 是经典 Dedekind 和。

证明从 (4)(5) 展开。每个允许的导子 $f\mid R$ 给出素位权 $\prod_{p\mid f}\beta_p\prod_{p\mid Q/f}\tau_p$，乘上 $4\sum_{\chi\bmod f}^{\rm prim}|S_f|^2\chi(z)\prod_{p\mid P/f}|1-\chi(p)|^2$。偶特征贡献零，取实部由共轭对称自动完成。把本原限制写成 $\sum_{d\mid f}\mu(f/d)\sum_{\eta\bmod d}$，每个 $\eta$ 诱导到模 $f$ 再代入被加数。导子为 $a\mid f$ 的特征总系数是 $\sum_{a\mid d\mid f}\mu(f/d)=1_{a=f}$。由第 3 节的提升公式，$|S_f|^2$ 多出的因子是 $\prod_{p\mid f/d}|1-\eta(p)|^2$，并入其余相位因子后恰为 $\prod_{p\mid P/d}|1-\eta(p)|^2$。固定 $d$ 求和，$p\mid R/d$ 的两种选择产生 $\tau_p-\beta_p$。在单位群上展开 $|S_d|^2$ 再用特征正交，有 $\sum_{\eta\bmod d}|S_d|^2\eta(z)=\varphi(d)s_d^*(z)$。每个 $|1-\eta(p)|^2$ 对应一次 $\mathcal L_p$，得到 (14)。

---
## 裁决与勘误（Levent 第 21 轮，2026-12-11，依据独立审稿 codex-tasks/R14-report.md）
**升级**：式 (1)–(14) 在审稿报告列明的前件下、固定筛深的窗口极限、频谱公式、投影下界、w=3 平移反例、比较引理 (13)（固定 K、H、共同平方根筛深）——由 `[猜想]（完整证明草稿，待审）` 升为 `[本工程已证，证明在 proofs/]`（R14 独立重算：式 (1) 32,580 点、式 (3) 16,290 个偶类、394 组整周期矩、168 组分层矩全部精确相等）。
**不升级**：相位模型（边际分布与跨素数独立性未证；R14 反例：γ=1、k=6 模型给 +0.0609，w=11、13 的精确值为 −0.0096、−0.1434）仍为 `[猜想]`；比较引理的 Pearson 推论另需共同中心、尺度与样本标准差的一致正下界，未补前为 `[猜想]`。
**勘误**（原文不删，以此为准）：
1. 「任意两个线性统计量均有有理二阶矩」错。应限定为有理系数的线性统计量（反例：w=3，D 与 √2·D 的交叉矩 8√2/27）。
2. γ=1/2 的绝对抽样权若只乘 v_p、t_p 的局部权比会漏掉 δ^{-1}（w=3 时差三倍）；凡用到绝对权处须补该因子。
3. 「w≤13 时该滤波消掉全部频率」缺步长条件（反例：w=3、H=2，𝓗X(8)=√6）；须加 P | H 之类的条件后才成立。
4. 「乘数 1.5」的方向：在所列条件下滤后 Pearson 等于原值的 2/3，由滤后值回推原值才乘 1.5。
5. 缺可核材料的项（两个窗口的端点与最大值、既有实验的实现与误差、素数匹配窗口的实测比较）保持 `[数值证据]`，不随本次升级。
