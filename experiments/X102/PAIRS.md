# 两条同向直线上的合数上界，可以只在短差与小斜率上索取

[B] [推过，条件证明]。前件为 Dirichlet GRH 和 (P)。未知输入里只计数至少四枚大素因子的两个合数，两个线性式的斜率同号，斜率之差小于 $\log^{12}N$，自变量 b 遍历普通连续整数。只用超过局部主项的正部，不要求负部小。对应的单式、小素数修正、对角和未筛 b 的代价在下文计算。

## 1　输入的实际地址

固定 $I=[1/3,2/3]$，令 N 遍历充分大偶数，$L=\log N,\rho=\varphi(N)/N$，$H=\lceil L^{12}\rceil$。用 [RECTANGLE](RECTANGLE.md) 的 $S_N,[F,G],g_N$。固定 $k\ge4$ 及非负的光滑函数 $g$，紧支撑在 $\sum t_i=1,\ t_i>0$ 的内部。对 $y\ge2$ 取有序素因子列
$$
 G(y)=\sum_{q_1\cdots q_k=y}^{\rm distinct}
     g\left(\frac{\log q_1}{\log y},\ldots,\frac{\log q_k}{\log y}\right),
 \quad \mathcal G(y)=\log y\,G(y),\quad
 c_g=\int_{\sum t_i=1}g(t)\frac{dt_1\cdots dt_{k-1}}{\prod_i t_i}. \tag{1}
$$
其他输入取零。采用 $\log y$ 是为了将短进程主项写成常数乘长度，在 $1/L$ 的误差尺度上不宜先改成 L。

取任意固定充分小的 $\eta>0$。以二的幂 A、B 划分档对，满足
$$
       N^{2\eta}\le A\le N^{.34},\qquad
                      N/12\le AB\le 2N/3.
$$
只取 $a,a'\in[A,2A)$，$P^-(aa')>N^\eta$，$(aa',N)=1$，$0<|h|=|a'-a|<H$。于是 $(a,a')=1$，因为公因子必须整除 h。定义实区间
$$
        J=J(a,a')=[B,2B)\cap NI/a\cap NI/a'.
$$
这里只须按实长度 $|J|$ 取主项，求和时 b 取其中所有整数。令
$$
 D(N;a,a')=
 \prod_{p\mid Naa'h}\frac p{p-1}
      \prod_{p\nmid Naa'h}\left(1-\frac1{(p-1)^2}\right).            \tag{2}
$$
两条直线 $N-ab,N-a'b$ 模 p 的联合零点数是 1 或 2，等于 1 恰在 $p\mid Naa'h$。故 (2) 就是普通两线性式的局部密度。

**未知的合数上界 (P)。** 取如下非负读数
$$
 E_{A,B}=\frac{L^3}{ABH}\sum_{a,a'}
     \left[\sum_{b\in J\cap\mathbb Z}
         \mathcal G(N-ab)\mathcal G(N-a'b)
                   -c_g^2|J|D(N;a,a')\right]_+ ,
 \qquad [u]_+=\max(u,0).
$$
只假设
$$
          \boxed{\displaystyle
          \frac1L\sum_{A,B} E_{A,B}=o(1).}                          \tag{P}
$$
量词为每个固定的 $k,g,\eta$。在通常的 $AH/L^2$ 个斜率对尺度上，(P) 索取的是超过主项部分的均值 $o(B/L)$，再平均 $O(L)$ 档。无需逐对渐近、无须下界。对已经遍历全部 b 的正部才取斜率平均。$y'=N-a'b$ 与 $y=N-ab$ 都在 NI，$|y'-y|\ll NH/A$。也可对更普遍的同向直线、不同因子箱或短区间提出同一上界。这里用的两式有共同截距。

**条件结论。** 取 (P) 与 Dirichlet GRH。
* 由 [X89 DIRECT (1)](../X89/DIRECT.md)，$\liminf g_N\ge .020415992$，故充分大偶数有素数表示。
* 使用 [X93 PAIRGAIN](../X93/PAIRGAIN.md) 的加强归约，$\liminf g_N\ge .899201495316$。
* 若 (P) 对 $k=3$ 也成立，则只用 DIRECT §§2–3 即得 $g_N\to1$。

后两行分别改变已知归约或增加未知层的范围。

## 2　先证明单式主项

设固定 $\tau>0$ 足够小，G 非零时每个素因子 $\ge N^\tau$。对单位类 $r\bmod q$，$q\le N^{.36}$，任意实区间 $K\subset NI$，有
$$
    \sum_{y\in K,\ y\equiv r\bmod q}\mathcal G(y)
       =\frac{|K|}{\varphi(q)}c_g
          +O_g\left(N^{1/2+o(1)}+
                      \frac{N^{1-\tau/3+o(1)}}{\varphi(q)}\right).      \tag{3}
$$
同理对不带 $\log y$ 的 G，可把主项的 $|K|$ 换为 $\int_K dy/\log y$。此处 (3) 也对任何固定阶 $k\ge2$ 成立。

分解到每枚素数的二倍档 $[P_i,2P_i)$，只须 $\prod_i P_i\asymp N$，$P_i\gg N^\tau$。由 [WINDOW (5)–(6)](WINDOW.md) 的 GRH 移线及 [CAP2 (5)](CAP2.md) 的尖端点处理，给定任意固定 C，$|t|\le N^C$，有
$$
     \sum_{P_i\le p<2P_i}\chi(p)\log p\,p^{it}
       =1_{\chi=\chi_0}\int_{P_i}^{2P_i}v^{it}dv
                                    +O_C(P_i^{1/2}L^{O(1)}).
$$
将 $\log y\,g/\prod_i \log q_i$ 在各 $\log(q_i/P_i)$ 坐标上作 Fourier 分离，先光滑延拓到固定紧盒，各阶导数至多固定对数幂。$1_K(y)$ 在 $\log(y/N)$ 上用宽 $N^{-2}$ 的光滑核平滑，两端各只改 $O(1)$ 个整数，每个至多固定种分解。变换界为
$O_J((1+|t|)^{-1}(1+|t|/N^2)^{-J})$，故一范数只损对数幂，$|t|>N^4$ 可任意省幂。空 K 可略去。先对角色正交，再将各项主积分和误差相乘。全部取误差时，总价 $N^{1/2+o(1)}$，仍有归一的角色平均。只要保留一个主积分，就只剩主角色。混合项至少节省 $N^{\tau/2}$，还可除以 $\varphi(q)$。全主项将 $v_i$ 换成 $y=\prod v_i,t_i=\log v_i/\log y$，有
$$
       \frac{\log y}{\prod_i\log v_i}\prod_i dv_i
                        =dy\,\frac{dt_1\cdots dt_{k-1}}{\prod_i t_i},
$$
故积分精确给出 (3) 主项。若有重复素数 $p\ge N^\tau$，则 $p^2\mid y$，且 $p\nmid q$，数量至多
$O(\sum_{N^\tau\le p\le\sqrt N}(1+N/(qp^2)))\ll\sqrt N+N^{1-\tau}/q$，吸收在误差中。主积分不受连续对角影响。单式估计完成。

## 3　中心化后，正部就够用

置 $z=H$，$P_z=\prod_{p\le z,\ p\nmid N}p$，$W_z=P_z/\varphi(P_z)$，
$$
   w(y)=W_z1_{(y,P_z)=1},\qquad
   R(a,b)=1_{ab/N\in I,\ (b,N)=1}
                       (\rho\mathcal G(N-ab)-c_gw(N-ab)).
$$
只在规定的粗 a 上用 R。定义
$$
       D_z(h)=\prod_{p\le z,\ p\nmid N}
            \left(\frac p{p-1}\right)^2
                    \left(1-\frac{2-1_{p\mid h}}p\right).
$$
当 $0<|h|<H$ 时，
$$
       D_z(h)=\rho D(N;a,a')+O_\eta(L^{-10}).                      \tag{4}
$$
确实所有 $p\mid h$ 已包括，a、$a'$ 的素因子全大于 $N^\eta$，个数有界。其余尾部的相对误差 $O(1/H)$。$D_z(h)\le W_z\ll\log H$。

### 3.1　两次小筛只用一次单式估计

下面固定 a、$a'$，令 $y=N-ab,y'=N-a'b$，求和均在 $b\in J\cap\mathbb Z$。有
$$
 \begin{aligned}
 \sum_{(b,N)=1} \mathcal G(y)w(y')&=c_g |J|D_z(h)+O_g(B L^{-10}),\\
 \sum_{(b,N)=1} w(y)w(y')&=\rho |J|D_z(h)+O_g(B L^{-10}).
 \end{aligned}                                                     \tag{5}
$$
第一行的 $(b,N)=1$ 可先去掉。若某 $p\mid(b,N)$，则 $p\mid y$。出现 G 必有 $p\ge N^\tau$，排除这些行只损 $O_\tau((B N^{-\tau}+1)L W_z)$。保留 $d\mid P_z$ 的单个条件 $d\mid y'$，则 $b\equiv N\overline{a'}\bmod d$，因此
$$
       y\equiv N\bmod a,\qquad y\equiv N h\overline{a'}\bmod d.
$$
若 $(d,h)>1$，G 在该条件下恒零。其余为模 $ad$ 的单位类，按 (3) 主项为 $c_g a|J|/(\varphi(a)\varphi(d))$。用 $a/\varphi(a)=1+O_\eta(N^{-\eta})$。所以第一行的局部乘子是
$W_z\prod_{p\mid P_z,\ p\nmid h}(1-1/(p-1))=D_z(h)$。

第二行在模 p 上排除 $2-1_{p\mid h}$ 个 b 类。对 $d\mid P_z$ 计所有指定的坏类交，再用容斥排掉 $p\mid(b,N)$，误差至多 $2^{\omega(d)}\tau(N)$，主项为
$\rho |J|\prod_{p\mid d}(2-1_{p\mid h})/p$。两份 $W_z$ 即得第二行。

两处容斥均只须各取相邻一奇一偶两次 Bonferroni 截断，取到 $2\lceil\log L\rceil+1$ 次。全部出现的 d 满足 $d\le\exp(O((\log L)^2))=N^{o(1)}$，个数也 $N^{o(1)}$。所以 $ad\le N^{.36}$，由 $B\gg N^{.66}$ 及 $N/\varphi(a)\ll B$，(3) 的误差总和节省固定幂。Euler 乘积截断尾按
$(\sum_{p\le z}2/(p-1))^r/r!$ 在 $r\asymp\log L$ 计，任意省对数。乘回 $W_z^2$ 仍足够。使用 Bonferroni 时的被筛权均非负。

### 3.2　按一条短边作 Cauchy

展开 $\sum_b R(a,b)R(a',b)$。双 G 项可直接去掉 $(b,N)=1$ 作上界，混合项和模型项使用 (5)。由 (4)，
$$
 \left[\sum_{B\le b<2B} R(a,b)R(a',b)\right]_+
 \le \rho^2\left[\sum_{b\in J}\mathcal G(y)\mathcal G(y')
                       -c_g^2 |J|D(N;a,a')\right]_+
                       +O_g(BL^{-9}).                             \tag{6}
$$
这一步只用正部。对角 $a=a'$ 粗计 $O_g(BL^2)$。

对 $0\le u_a\ll1$ 支持在规定粗 a，$v_b$ 任意且 $\sum_b|v_b|^2\ll B/L$。将 a 轴按连续 H 个整数一段 U 划分，先对 U、再对 b 用 Cauchy。得
$$
 \begin{aligned}
 \left|\sum_{a,b}u_av_b R(a,b)\right|^2
  &\ll \frac AH\frac BL
     \sum_U\sum_{a,a'\in U}u_au_{a'}\sum_bR(a,b)R(a',b)\\
  &\ll_g \frac AH\frac BL
      \left(\frac{ABH}{L^3}E_{A,B}
                         +ABH L^{-9}+AB L^2\right) .
 \end{aligned}
$$
故单档绝对误差
$$
      \ll_g \frac{AB}{L^2}\left(E_{A,B}+O(L^{-6}+L^5/H)\right)^{1/2}. \tag{7}
$$
一般实 $u_a$ 分正负使用即可。条件在全体粗斜率上求和，允许实际应用只选其中稀疏子集。

## 4　从两直线到两端形状

取另一端固定 $\ell\ge3$ 的非负紧形状 F，如 [RECTANGLE (7)](RECTANGLE.md)，对整数 x 先用分母 L。选择第一个因子 a 时可令 $a\le N^{.339}$。确实最小片不超过 $1/3$。取光滑 $\chi$ 在 $[0,1/3]$ 为一、$.338$ 起为零，以 $\chi(t_i)/\sum_j\chi(t_j)$ 分配被选因子，再将其余权在紧域上一致逼近为有限个分离函数。可预先把各自支撑截在 $(3\eta,1)$，并把被选因子的支撑截在 $.339$ 以下。分母 $\log x$ 换 L 改变 $O_F(1/L)$。紧内总质量由 [DIRECT (2)](../X89/DIRECT.md) 有界。先固定逼近，再取 N 极限。

令 $b$ 为其余 $\ell-1$ 枚素数的积。$u_a$ 有界，$\sum |v_b|^2\ll_F B/L$ 见 RECTANGLE §3。重复素数、大素数整除 N 的行同样以固定负幂误差删去。由 (7) 和 (P) 在 $O(L)$ 档上求和，有
$$
      \sum_{x/N\in I} F(x)
           (\rho\mathcal G(N-x)-c_g w(N-x))=o(N/L).               \tag{8}
$$
对 F 的有限分离函数先逐项使用此式。若需放开逼近，在最终的两端形状极限上用紧内质量上界即可。

计算 (8) 中小筛主项。可将 F 定义为使用 $\log x$ 分母的同一形状，有限分离函数在模型总和中的 $O_F(1/L)$ 变化，直接乘 $W_z\ll\log H$ 和一侧紧内行数 $O_F(N/L)$ 即可。逐项要求 $x\equiv N\bmod d$，使用 (3) 的不带对数版本，$d\mid P_z$，截断与 §3.1 相同。因此
$$
       \sum_{x/N\in I} F(x) w(N-x)
           =\frac{|I|N}{L}
                 \left(c_F\prod_{p\nmid N}(1-(p-1)^{-2})+o(1)\right).
$$
对有号光滑函数，可写为两个非负光滑紧支撑函数的差。再用 $\log(N-x)=L+O_I(1)$ 与紧内总质量界，得
$$
                           [F,G]\longrightarrow c_F c_g .          \tag{9}
$$
这给全部 $\ell\ge3,k\ge4$ 的紧内形状弱收敛，包含两侧互换，因为 I 对称。对有序分解取 $1/\ell!$ 和 $1/k!$ 归一即可回到原参考测度。

[X89 DIRECT (1)](../X89/DIRECT.md) 与 [X93 PAIRGAIN](../X93/PAIRGAIN.md) 的待估余项均从总层七起、两端至少三片。故每个余项至少一端可用 $k\ge4$。两个归约的固定有限层权在紧内分段连续，间断面有零参考质量，(9) 可用于这些权。小片尾由 DIRECT (2) 和各归约对固定核的绝对包络控制。于是两个余项都趋零，得到 §1 所列下界。若 k 从三开始，则 DIRECT (6) 中三项都可按 (9) 恢复，先截高层与小片，再按 [RECTANGLE §5](RECTANGLE.md) 令 $h\downarrow0$ 即得渐近。

## 5　前件可从哪里继续分开

(6) 以前的单式估计只用 GRH。未知的 (P) 针对同一非负形状 g 在两条同向直线上的联合上界。将 $h$ 取正并交换斜率即可避免重计。该式中的真整数满足
$$
                     a'y-ay'=hN .
$$
因此也可沿固定行列式、短斜率差、两个粗合数的角度定价。截距 N 可以高度合成，(2) 保留它的全部素因子，不能只保留小素数的局部因子。

若已有较弱的绝对上界，可先单列 $p\mid h$ 的同根修正，再对每个固定非负 g 的正偏差计算 (7) 的价格。相对 $o(1)$ 的普通均值本身仍差一份 L，来自 Cauchy 后放开 b 端。保留 b 粗筛的方案见 [RECTANGLE](RECTANGLE.md)，那里未知量是四点有号和。对 (P) 的定量强度和相关前例见 [来源表](SOURCES.jsonl)。
