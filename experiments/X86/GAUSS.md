# 前缀上的低秩三次式，按任意对数精度恢复 Gauss 相位

[B] 2026-12-16。[推过] 采用 Dirichlet GRH。与 [QUARTIC](QUARTIC.md) 的精确四次式互补。这里计入实际用到的短线性读数，展开每个单项则有另一条下界。

## 1　形式

令 $q\to\infty$，$l=\log q,\ h=q/\varphi(q)\ll\log l$。固定 $A>0$，取 $K=\lceil l^{A+8}\rceil$。只用特征的 $\xi(n),\,n\le\lfloor\sqrt q\rfloor$，存在复线性形式 $U_j,V_j$ 和系数 $c_j$，依赖 q 和 A，不依赖特征，且
$$
 \begin{split}
 E(\xi)&=\sum_{|j|\le C K} c_j U_j(\xi)^2 V_j(\xi),\\
 \|U_j\|_{\ell^2}&=\|V_j\|_{\ell^2}=1,\qquad
        \sum_j|c_j|\ll\sqrt{\log K},\\
 \frac1{\varphi(q)}\sum_{\xi\bmod q}
      \left|E(\xi)-\frac{\tau(\xi)}{i\sqrt q}\right|^2
                  &\ll_A l^{-A}.                                   \tag{1}
 \end{split}
$$
$\ell^2$ 指线性形式的系数平方和开根。实际只需奇本原特征，故右下角可直接限制求和范围，保留分母。每份 U 与 V 的输入长度分别至多 $\sqrt q$ 与 K，系数只用短整数区间及一个多对数长度的确定素数表，后者可由 K 直接筛得。没有任何长度 q 的相位输入或 q 项 Gauss 求和。全部 $O(K)$ 份读数的直接求值需 $O(K\sqrt q)$ 次复乘加。

## 2　先用三个短因子逼近每个单位的等概率

令
$$
   \mathcal A=\{a\in[\sqrt q/2,\sqrt q]\cap\mathbb N:(a,q)=1\},
   \qquad \mathcal B=\{p\in[K/2,K]\text{ 素数}:p\nmid q\}.
$$
分别取均匀概率，记其特征平均为 $\alpha_\rho,\beta_\rho$，$A_0=|\mathcal A|\asymp\sqrt q/h,\ B_0=|\mathcal B|\asymp K/\log K$。第一个计数由容斥误差 $O(\tau(q))$，第二个由素数定理及 $\omega(q)\le \log q/\log2$。

有
$$
            \sum_{\rho\bmod q}|\alpha_\rho|^4\ll h^3 l .             \tag{2}
$$
正交后，两个乘积均小于 q，同余等于整数相等。不加区间下限和单位限制，取 $a_1a_2=a_3a_4$，写 $a_1/a_3=a_4/a_2=u/v$ 为既约比，则余下两枚倍数各有至多 $\sqrt q/\max(u,v)$ 个选择。故样本数 $\ll q l$，乘 $\varphi(q)/A_0^4$ 即得。由标准 GRH 显式公式，非主特征的 $\sum_{n\le t}\Lambda(n)\rho(n)\ll\sqrt t\log^2(qt)$，非本原者只需删去 $p\mid q$ 的幂，误差 $O(\omega(q)\log t)$。分部求和给
$$
                 \max_{\rho\ne1}|\beta_\rho|\ll K^{-1/2}l^2 .        \tag{3}
$$
这是本篇唯一使用 GRH 的一步。

独立取 $a,b\in\mathcal A,\ c\in\mathcal B$，令 $P(r)=\Pr(abc\equiv r\bmod q)$。用单位群 Parseval，
$$
   \frac1{\varphi(q)}\sum_{r\in\mathcal G_q}|\varphi(q)P(r)-1|^2
      =\sum_{\rho\ne1}|\alpha_\rho|^4|\beta_\rho|^2
                     \ll h^3 l^5/K .                               \tag{4}
$$
从而置
$$
          E^*(\xi)=\frac{\varphi(q)}{i\sqrt q}
             \mathbf E_{a,b,c}\,\xi(a)\xi(b)\xi(c)e(abc/q).
$$
再用一次特征正交，(1) 的平均平方误差对 $E^*$ 恰为 (4) 左侧乘 $\varphi(q)/q$。

## 3　相位只依赖三个短对数之和

写
$$
    z=\log(a/\sqrt q)+\log(b/\sqrt q)+\log(c/K)
                 \in[-3\log2,0].
$$
则 $e(abc/q)=e(K\exp z)$。固定二阶 Gevrey 函数 $\omega$，在此段恒一，支撑在 $(-4,4)$，以周期 10 展开
$$
      \omega(z)e(K\exp z)=\sum_{j\in\mathbb Z} b_j e(jz/10).
$$
由 Parseval 有 $\sum |b_j|^2\ll1$，且充分大常数 C 下
$$
               \sum_{|j|>CK}|b_j|\ll e^{-c\sqrt K}.                 \tag{5}
$$
确实第 m 阶导数一致 $\ll C_1^{m+1}(K+m^2)^m$。对解析因子用半径 $\min(1,m/K)$ 的 Cauchy 估计给 $C_2^{m+1}(K+m)^m$，与截断的 $(m!)^2$ 界相乘按 Leibniz 合并。分部积分 m 次并取 $m=\lfloor c_1\sqrt{|j|}\rfloor$，$c_1$ 足够小、$C$ 足够大，即得 (5)。乘上外系数 $\varphi(q)/\sqrt q$ 后仍能省任意 q 幂。

取
$$
 \begin{split}
 U_j(\xi)&=\frac1{\sqrt{A_0}}\sum_{a\in\mathcal A}\xi(a)e(j\log(a/\sqrt q)/10),\\
 V_j(\xi)&=\frac1{\sqrt{B_0}}\sum_{c\in\mathcal B}\xi(c)e(j\log(c/K)/10),\\
 c_j&=\frac{\varphi(q)b_j}{i\sqrt q\,A_0\sqrt{B_0}} .
 \end{split}
$$
截断式正是 (1) 的 E。由 Cauchy，$\sum_{|j|\le CK}|b_j|\ll\sqrt K$，而 $\varphi(q)/(\sqrt q A_0\sqrt{B_0})\ll\sqrt{(\log K)/K}$。这证明总权及 (1) 的平均误差。若要求生成 Fourier 系数也无大求和，在周期 10 上取 $J>4 CK$ 个等距点，用离散 Fourier 系数替代。混叠总误差由 (5) 同一上界控制，J 只需 $O(K)$。

## 4　放回同一输入，及一条必需的下界

在 [SHORT](SHORT.md) 使用 $q\ge Q^{3/4}$。为分开两个精度，给定其目标 $A_1$，先定其 (1)–(4) 证明所需的例外比例、端点函数值和高度近似精度。对各高度，将 theta 第二列去掉根数的线性读数用特征正交及 Markov 同时限在 $(\log Q)^{C_3}$ 内，例外比例可取任意负对数幂。这只用 (8) 的系数平方和、$O(LH^3)$ 个高度及 $\sum_{q\mid Q}\varphi(q)=Q$。再将本篇 A 取足够大，(1) 经 Markov 及各导子求和后，除同样小的例外比例外，相位误差乘 $(\log Q)^{C_3}$ 小于预留的高度近似精度。余下步骤照旧。故所有高度可共用这一份低秩三次式，分式前的复数读数至多四次，最后有界分式数与目标精度保持。额外短线性读数总数为 $(\log Q)^{O_{A_1}(1)}$，本篇没有使这个额外指数也等于一。

若逐个**单项式**计数，素数 q 时任何由 $\xi(n)$、$\overline{\xi(n)}$ 作出的 t 个单项式线性组合，在奇特征均值下逼近 $\varepsilon_\xi$ 的平方误差至少
$$
                             1-4t/q .                               \tag{6}
$$
因为每个单项式都退化为一个特征值乘常量，按 $\pm$ 成对后，$\xi(r),\ 1\le r\le(q-1)/2$ 在奇特征上正交归一。$\varepsilon_\xi$ 在此基的系数为 $2\sin(2\pi r/q)/\sqrt q$，每项平方至多 $4/q$，总平方为一。(6) 说明 (1) 的节省来自保留短线性形式的乘积，并不意味着展开式只有多对数个单项。

**所用输入。** 标准 Dirichlet GRH 的短素数和形式同 SHORT §5。其余为有限特征正交、初等计数与 Gevrey 截断。数值复演见 `phase_check.py`。
