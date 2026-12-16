# 固定一个只在奇数层合数上取值的函数，近邻小矩形四阶矩推出二元渐近

[B] [推过，条件证明]。未证输入仅是下文 (R) 的近邻相关。取 [X89 DIRECT](../X89/DIRECT.md) §§2–3 的整数归约为已知。结论逐个充分大偶数。四阶矩到双线性估计是经典技巧，前例与实际差别在 §7。

## 1　一条固定的算术函数

固定 $I=[1/3,2/3]$，$N$ 为偶数，$L=\log N$，
$$
 S_N=\frac{N}{\varphi(N)}\prod_{p\nmid N}(1-(p-1)^{-2}),\quad
 [F,G]=\frac{L^2}{S_N|I|N}\sum_{x+y=N,\ x/N\in I} F(x)G(y).
$$
固定 $\alpha=1/100$，取一条光滑非增函数 $\psi_\alpha$，在 $t\le1/2-\alpha$ 时为 1，在 $t\ge1/2-\alpha/2$ 时为 0。为完全确定它，可取 $E(v)=1_{v>0}\exp(-1/v)$，$v=(t-1/2+\alpha)/(\alpha/2)$，令
$\psi_\alpha(t)=E(1-v)/(E(v)+E(1-v))$，约定 $E(v)=0$ 于 $v\le0$。置
$$
 \phi(t)=(\psi_\alpha(t)+1-\psi_\alpha(1-t))/2,\qquad
 Df(n)=\sum_{d\mid n}\mu(d)f(\log d/\log n).
$$
对 $n\ge2$ 定义
$$
 T(n)=-1_{\mu^2(n)=1,\ \Omega(n)\ge3}\,D\phi(n),\qquad
 T_N^*(n)=\max(-L,\min(L,T(n))).                                \tag{1}
$$
其余 n 取零。因为 $\phi(t)+\phi(1-t)=1$，在平方自由的偶片数上，用 $d,n/d$ 配对即得 $D\phi(n)=0$。所以 T 只涉及三、五、七等奇数层。它可以先枚举三个以上不同素因子的乘积再填表。若三素因子各长低于 $.49$，则 $T=2$。函数如果取素数输入或半素数输入一律为零。

取固定实数 $z\ge3$，令
$$
 w_{N,z}(y)=\prod_{p\le z,\ p\nmid N}\left(\frac p{p-1}\,1_{p\nmid y}\right),\qquad
 R(a,b)=1_{ab/N\in I,\ (ab,N)=1}
       \left(\frac{\varphi(N)}N L T_N^*(N-ab)-w_{N,z}(N-ab)\right).       \tag{2}
$$
这里乘积中每个 p 都贡献一个指示。$p\mid N$ 时，$(ab,N)=1$ 已确保 $N-ab$ 不被 p 整除，它的局部因子放在第一项的归一化中。$z$ 在 $N\to\infty$ 后才放开。

## 2　只用两条短边

固定任意充分小的 $\eta>0$，取二倍档 $a\in[A,2A), b\in[B,2B)$，$A,B$ 都是二的幂，
$$
 A,B\ge N^{2\eta},\qquad N/12\le AB\le 2N/3.
$$
只保留 $P^-(a),P^-(b)>N^\eta$ 的行列。这里的预检只查小因子，$a,b$ 至少比预检上界大一个幂。将两轴各自分成连续的
$H=\lceil L^{20}\rceil$ 个整数一小段，最后一段可以不足 H。对每个小矩形 $U\times V$ 按 (2) 取矩阵 $R_{UV}$，被去掉的行列可全填零。定义
$$
 B_{A,B}(N,z,\eta)=
   \frac{L^4}{ABH^2}\sum_{U,V}
                  \mathrm{tr}((R_{UV}R_{UV}^{\mathsf T})^2).          \tag{3}
$$
记 $\mathcal D_{N,\eta}$ 为上述档对的集合。唯一的待证输入可取下述平均版本
$$
 \boxed{\displaystyle
 \lim_{z\to\infty}\limsup_{N\to\infty,\ 2\mid N}
       \frac1L\sum_{(A,B)\in\mathcal D_{N,\eta}} B_{A,B}(N,z,\eta)=0
        \quad\text{对任意固定充分小 }\eta>0.}                        \tag{R}
$$
两档之积在固定区间，档对数 $O(L)$。不要求最差小格、最差尺度或预先给定的节省速度。

展开一小格的迹，得到
$$
    \sum_{a,a'\in U,\ b,b'\in V}
               R(a,b)R(a',b)R(a,b')R(a',b').                       \tag{4}
$$
四个输入是
$$
    y=N-ab,\quad y-hb,\quad y-ak,\quad y-hb-ak-hk,\qquad
                        h=a'-a,\quad k=b'-b .
$$
$|h|,|k|<H$。每一项都在真整数上作乘法，四个位置的直径 $O((A+B)H+H^2)\ll N^{1-2\eta}L^{20}$。假设不使用 $x$ 端的素数检测，$x=ab$ 总是合数，也不使用 $y$ 端素数指示或任何双素计数。$w_{N,z}$ 只要求有限多个整除检验。四个 $y$ 可以共用一个局部短窗，$x+y=N$ 在每个角上分别精确成立。

**条件定理。** (R) 蕴含
$$
        \#\{p+q=N:\ p,q\text{ 素},\ p/N\in I\}
              \sim \frac{S_N |I|N}{L^2}.                            \tag{5}
$$
对其他固定正长内窗，把 (R) 的 I 和反射区间分别代入，并相应放宽档对范围即可。这里取对称 I 以便只说一个输入。

## 3　小矩形怎样控制真实的两端配对

任意系数 $u_a,v_b$ 支持在保留的行列。对每个小矩形，算子范数至多为 (4) 的四次根。对小格使用 Cauchy 两次，有
$$
 \begin{aligned}
 \left|\sum_{a,b}u_av_bR(a,b)\right|
 &\le \|u\|_2\|v\|_2
      \left(\sum_{U,V}\|R_{UV}\|_{\rm op}^2\right)^{1/2}\\
 &\ll\|u\|_2\|v\|_2
       \left(\frac{AB}{H^2}\right)^{1/4}
       \left(\frac{ABH^2}{L^4}B_{A,B}\right)^{1/4}
   = \|u\|_2\|v\|_2\frac{\sqrt{AB}}L B_{A,B}^{1/4}.
 \end{aligned}                                                       \tag{6}
$$
这里用 $\sum_{U,V}\|u|_U\|_2^2\|v|_V\|_2^2=\|u\|_2^2\|v\|_2^2$。沿小格取独立奇异向量的强化版不必使用。

试验函数取 $\ell\ge2$ 固定，$f_1,\ldots,f_\ell$ 固定光滑，紧支撑在 $(3\eta,1)$，令
$$
 F(x)=\sum_{p_1\cdots p_\ell=x}^{\rm distinct}
                       \prod_{j=1}^\ell f_j(\log p_j/L).            \tag{7}
$$
素因子有序。将 $a=p_1$，$b=p_2\cdots p_\ell$，得到 $u_a=1_{a\ {\rm prime}}f_1(\log a/L)$，$v_b$ 由其余因子按同一规则生成。它们自动落在指定的粗行列与尺度。在每个档中
$$
             \|u\|_2^2\ll A/L,\qquad \|v\|_2^2\ll B/L.
$$
确实，每个整数只有固定种排列，指定前 $\ell-2$ 枚素因子后，末枚按素数计数上界支付 $O(B/(p_2\cdots p_{\ell-1}L))$，各已指定因子的倒数和均 $O_\eta(1)$。仅有一枚时直接用同一上界。若 a 与 b 有共同因子，$x$ 有大于 $N^{3\eta}$ 的素数平方因子，其总数 $O(N^{1-3\eta})$。同样，若 $(x,N)>1$，只能来自 N 的至多 $1/(3\eta)$ 个大因子之一，行数也 $O_\eta(N^{1-3\eta})$。各行 $R$ 的上界为 $O_z(L^2)$。这两类可一并丢掉。

由 (6) 每对档的误差至多 $O_F(N B_{A,B}^{1/4}/L^2)$。取所有档求和，应用 Hölder，得
$$
 \begin{split}
 &\frac L N\left|\sum_{x/N\in I} F(x)
          \left(\frac{\varphi(N)}N L T_N^*(N-x)-w_{N,z}(N-x)\right)\right|\\
 &\qquad\ll_F
       \left(\frac1L\sum_{(A,B)\in\mathcal D_{N,\eta}}B_{A,B}\right)^{1/4}
            +o_{F,z}(1).                                           \tag{8}
 \end{split}
$$
第一行中 $x$ 表示逐个真整数。重复数的处理使用 (2) 括号内同样的上界。至此只用了 (R) 的定义，未让双素指示进入矩形。

## 4　只剩固定模的主项

设 $c_F$ 为 (7) 的连续参考值
$$
        c_F=\int_{\sum t_i=1}\prod_i\frac{f_i(t_i)}{t_i}
                                      \,dt_1\cdots dt_{\ell-1}.
$$
对任一固定正整数 d 和任一单位类 r，素数定理在固定进程上给
$$
       \sum_{x/N\in I,\ x\equiv r\bmod d}F(x)
           =\frac{|I|N}{\varphi(d)L}(c_F+o_{F,d}(1)).               \tag{9}
$$
固定前 $\ell-1$ 枚素数之积 m 后，末素数处于 $IN/m$ 的指定单位类，尺度至少 $\gg N^{3\eta}$ 才有贡献。其主项为
$|I|N f_\ell(1-\log m/L)/(m\varphi(d)L(1-\log m/L))$，分母与分子整体在支撑外取零。将其他各素数按倒数求和，用分部求和得到上述积分。允许末枚与前面重复的总误差由 §3 的平方行计数支付。支撑和分母均有固定的正余量。

对 $w_{N,z}$ 展开有限容斥。对固定 z，出现的 d 只有有限多个，均与 N 互素。由 (9)，
$$
 \frac{L}{|I|N}\sum_{x/N\in I} F(x)w_{N,z}(N-x)
   =c_F\prod_{p\le z,\ p\nmid N}\left(1-\frac1{(p-1)^2}\right)
       +o_{F,z}(1).                                                \tag{10}
$$
因为 $\frac p{p-1}(1-1/(p-1))=1-1/(p-1)^2$。N 偶，右侧乘积一致远离零，放开 z 时尾部为 $1+O(1/z)$。合并 (8)–(10) 与 (R)，得
$$
                               [F,T_N^*]\longrightarrow c_F .        \tag{11}
$$
(11) 中 $T_N^*$ 可换成 T。由 DIRECT (2) 及其 Fourier 绝对包络，$[|F|,|T|^2]=O_F(1)$。具体说，F 非零时所有片长都超过固定正数，故 F 由一个固定参数的 $H_U$ 控制。T 的每个 Fourier 变量带来一份 $H_{C(1+|\xi|)}$，两份相乘仍由 $B=4$、参数取较大者的包络控制，光滑函数的 Fourier 尾可积。因此裁剪损失为 $O_F(1/L)$。若 (7) 中微调坐标为 $\log p_j/\log x$，各点改变 $O_F(1/L)$，支撑仍在固定紧内，同一包络支付误差。

## 5　只需矩形一端为这个固定函数

写 $P(n)=1_{n\ {\rm prime}}$，$g_N=[P,P]$。取 $0<h<\alpha/2$，令
$Z_h=D\psi_h$，同 §1 的光滑规则。只在平方自由表上置
$$
          B_h=1_{\Omega=2}Z_h,\qquad Y_h=1_{\Omega\ge3}Z_h .
$$
在其余整数上 $B_h,Y_h$ 取零。由 [DIRECT (4)–(7)](../X89/DIRECT.md)，
$$
 \begin{aligned}
       g_N&=-[T,T]-[T,Y_h]-[Y_h,T]+O_\alpha(h)+o_{N,h}(1),\\
       \int T\,d\nu&=1,\qquad
       \int Y_h\,d\nu=-1+O(h).                                    \tag{12}
 \end{aligned}
$$
这里 $d\nu_k=dt_1\cdots dt_{k-1}/(k!\prod_i t_i)$ 在未排序单纯形，$\nu_1$ 是素数形状的单位原子。第一式可由 $J=P-T$、$Z_h=P+B_h+Y_h$，$[J,J]=[J,Z_h]=[P,Z_h]=o(1)$ 展开。非平方自由项用 DIRECT §2 丢掉。$B_h$ 只在半素中较小片接近半长的窄带出现，DIRECT §3 给 $[|T|,|B_h|]\ll_\alpha h+o_{N,h}(1)$。积分式来自 $\int Df\,d\nu=-f'(0)$ 和核在零附近恒一。该部分用 Bombieri–Vinogradov、Bettin–Chandee 和普通上界筛，量词沿用 DIRECT。未用 X93 的 K、F 或 PAIR 校准。

对 $F=T,Y_h$，(11) 仍成立，右侧换为 $\int F\,d\nu$。证明先固定 h，借 DIRECT (2) 丢掉 $\Omega>D$ 的尾和任一片长小于 $4\eta$ 的部分。这两项在实际的 $[|F|,|T|]$ 和参考积分上均可任意小。留下固定层的连续函数，可先在小片处光滑截断，再用有限个对称分离函数 (7) 一致逼近。排列重数按 $1/\ell!$ 归一。误差由同一个包络和 (11) 的裁剪说明支付，先固定逼近再取 N 极限。由于 (R) 对每个固定充分小 $\eta$ 都成立，可最后放开。I 对称，故 (12) 给
$$
                        g_N=1+O_\alpha(h)+o_{N,h}(1).
$$
令 h 降到零即得 (5)。证明中用于定义 (R) 的 $\alpha$ 和 T 一直没有改变。

## 6　四个不同位置与一个逆向判据

固定 z。若在 (4) 中 $a=a'$ 或 $b=b'$，总项数 $O(ABH)$，每项 $O_z(L^8)$，故 (3) 的代价 $O_z(L^{12}/H)=o(1)$。若两条边均非零而一对斜角相等，则必有
$ka+hb+hk=0$ 或 $ka-hb=0$，其中 $0<|h|,|k|<H$。给定 h,k，a 后 b 至多各一个，故贡献 $O_z(L^{12}/B)=o(1)$。因此只看四个不同真实位置的有号和也可以。求平均前恢复全部对角可保证 (3) 非负。

$ABH^2/L^4$ 是经预筛的四元组计数尺度。在每一轴上，同段存活数平方的和至少为常数乘 $AH/L^2$，由素数定理和 Cauchy。上界可按差 $0<|h|<H$ 对 $a,a+h$ 作二类上界筛，给 $O_\eta(A L^{-2}\prod_{p\mid h}(1+C/p))$。筛限可降到 $N^{\eta/4}$，$A\ge N^{2\eta}$ 使余项可吸收。对 h 的乘积均值有界，直接展开为平方自由约数和即可。$h=0$ 粗计 $O(A)$，故该尺度也给上界。另一轴同理。该计数解释归一化，证明 (5) 只需 (6)。

若 (5) 沿某列偶数失效，则存在固定 $\eta$ 和固定 $c>0$，对每个足够大的固定 z，同列的某个子列上有
$$
       \frac1L\sum_{(A,B)\in\mathcal D_{N,\eta}}B_{A,B}\ge c .
$$
事实上先在 (12) 固定 h，再在 §5 取误差足够小的有限逼近。在 (8) 中只出现固定多个常数，(10) 的尾一致趋零。故可先选 z 的统一下界，再逐个 z 取 N 足够大。逆向陈述把缺少双素质量变为一个只有合数的、在普通邻近矩形上必须出现的四点偏差。

## 7　前例与未知输入

* [Conlon–Fox–Zhao，§5.1，引理 5.2](https://www.its.caltech.edu/~dconlon/sparse_counting.pdf#page=36) 用两次 Cauchy 从四循环控制矩形偏差。这里只在每个短矩形单独应用，并整体平均。
* [Sai，Square-Root Barriers for Binary Prime Problems，§8](https://doi.org/10.20944/preprints202612.0162.v1) 的预印本讨论 $N-mn$ 的素数矩阵、四阶矩和条件性两仿射式相关。另见项目 [R27](../R27/RESULTS.md)。本文用 (1) 的奇数层复合函数、两条多对数长度的短边与先预筛后平均的计价，直接接 DIRECT (6)。
* [Bettin–Chandee，定理 1](https://arxiv.org/pdf/1502.00769#page=2) 用途限于 DIRECT 的短权校准。该文未提供 (R) 所需的四个合数取值。
* (R) 是额外假设。GRH 的单个进程素数定理只会便利 (9)，不能据此给 (4) 的非对角平均。上面也没有从所有厚窗短标记可估计推断这种相关。选择同一短格使四个位置都落在同一厚窗里，新的算术内容是同时读出四个角。
