# 两端均为合数、各项非负的有限层公式

2026-12-16 [B]。[证过] §§2、4 的实变估计。[推过] §1、3 的数论结论用 [PAIRED](../X75/PAIRED.md) 的 (12)、(13)、(15)。高次截断权属于 [Goldston–Pintz–Yıldırım (2.12)、(2.13)](https://arxiv.org/pdf/math/0508185#page=7) 的方法。这里取一个整数的约数，把截点放在自身平方根，保留两边物理配对。重点是各保留项的正性和被丢掉的**绝对**误差。

## 1　公式

沿用 PAIRED 的 $N,I,L,S,\mathcal M_N,\mu$。$\mu$ 在本文表示两端平方自由的形状测度沿某子列的极限，$\mu_{k\ell}$ 对应恰有 $k,\ell$ 枚素因子。$P(k,t)=1_{k=1}$。写
$$
 [A,B]=\sum_{k,\ell\ge1}\int A(k,t)B(\ell,w)\,d\mu_{k\ell},\qquad g=[P,P].
$$
整数上 $[A,B]_N=\mathcal M_N(A(k,t)B(\ell,w))$，其中 $x+y=N,\ x/N\in I$，$t_i=\log p_i/\log x$，$w_i$ 类似。$g_N=[P,P]_N$ 为真实有序素数对数目乘 $L^2/(S|I|N)$。设整数 $j\ge2$，取
$$
 f_j(v)=(v_+)^j,\qquad
 F_j(k,t)=D_k f_j(t)=\sum_{J\subseteq[k]}(-1)^{|J|}
                         f_j(1-2\textstyle\sum_{i\in J}t_i),
 \quad Q_j=1_{2\le k\le j+1} F_j .
$$
则 $Q_j$ **逐点非负**，存在绝对常数 $C$，使
$$
 \boxed{\quad g=[Q_j,Q_j]-4j(j-1)+O_I\big(j^C(4e/j)^j\big).\quad}              \tag{H1}
$$
又有
$$
 \boxed{\quad g=2j-[Q_j,P]+O_I\big(j^C(2e/j)^j\big),\quad}                    \tag{H2}
$$
也可交换左右。上述误差常数与子列和 j 无关。等价地，在 (H1)、(H2) 将所有括号换成 $[\ ,\ ]_N$，误差取沿全体偶中心的 $\limsup_{N\to\infty}$，同界成立。这里先固定 j 取 N 极限。

(H1) 只使用两端均为合数的非负项。设目标精度为 $\epsilon\downarrow0$，每端只需 $(1+o(1))\log(1/\epsilon)/\log\log(1/\epsilon)$ 层。已知扣除量是 $4j(j-1)$，故要证明 $g>0$ 还需要两端和超过这条基线。相较 [GATE (1)–(3)](../X75/GATE.md)，本式允许二枚层，全部保留项同号，误差从指数下降到超指数，只需 PAIRED 的通常 BV 与 CRT 校准。

## 2　最小坐标的正权

在 $\Delta_k=\{t_i>0,\sum t_i=1\}$ 上记 $t_{(1)}\le\cdots\le t_{(k)}$ 和
$$
       d\nu_k=\frac{dt_1\cdots dt_{k-1}}{k!t_1\cdots t_k}.
$$
约定 $\nu_1$ 是单位质量。任意 $0\le m\le\min(k,j)$ 有
$$
 |F_j(k,t)|\le 2^k\frac{j!}{(j-m)!}\prod_{i=1}^m t_{(i)} .                     \tag{H3}
$$
先将最小 m 枚差分写成矩形上的 $f_j^{(m)}$ 积分，边长 $2t_{(i)}$，所有自变量在 $[-1,1]$，余下 $k-m$ 枚直接展开。$m=j$ 时导数为几乎处处定义的 $j!1_{v>0}$，同式成立。若 $k\le j$，将所有差分化成积分，导数非负。$k=j+1$ 时剩下的一个差分作用在递增阶梯函数上，亦非负。$k=j+2$ 时取补得 $F_j=\frac12 D_k(v^j)=0$。第一个可能为负的层为 $j+3$。

对 $k\ge j\ge1$，有
$$
 \int_{\Delta_k}\prod_{i=1}^j t_{(i)}\,d\nu_k
 \le \frac1{(j-1)!^2 j^{k-j+1}},\qquad
 \boxed{\quad \int_{\Delta_k}|F_j|\,d\nu_k
            \le \frac{2^k}{(j-1)!\,j^{k-j}}.\quad}                           \tag{H4}
$$
证明第一式时先把 $t_i$ 放大成 $\xi_i=R t_i$，在 $R>0$ 乘 $e^{-R}dR/R$ 积分。按齐次度得到原积分乘 $\Gamma(j)$。在新变量上按大小排序，取 $\xi_{(j)}=u$，前 $j-1$ 个坐标的分母均被消去，后 $k-j$ 个留在 $u$ 以上。故原积分等于
$$
 \frac1{(j-1)!^2(k-j)!}
 \int_0^\infty e^{-u}(1-e^{-u})^{j-1} E_1(u)^{k-j}\,du,\qquad
       E_1(u)=\int_u^\infty e^{-t}\frac{dt}t .
$$
用 $e^{-t}/t\le1/(e^t-1)$ 得 $E_1(u)\le-\log(1-e^{-u})$。令 $v=1-e^{-u}$，积分至多 $\int_0^1v^{j-1}(-\log v)^{k-j}dv=(k-j)!/j^{k-j+1}$。再用 (H3) 得第二式。

## 3　同一物理地址上的联合尾

取 $1<z<2$ 落在 PAIRED (12) 的允许范围内。该式给每个 $k,\ell<2K$、$V\ge1$ 及任意非负连续 $B$ 的估计
$$
   \int B(t)\prod_i\min(1,V w_i)\,d\mu_{k\ell}
                \ll_I K^{C_0} V^z\int B\,d\nu_k .                           \tag{H5}
$$
由其中的 $z^{1_{w_i<\rho/2}}\ge1$ 直接放宽，逼近去掉内支撑即可。若反面是 $P$，取 $\ell=1,V=1$。不要求 $\mu_{k\ell}$ 对 $\nu_k\otimes\nu_\ell$ 有密度。

在反面令 $V_s=j(1+1/j)^s$，$s=0,1,\ldots$。有
$$
 |F_j(\ell,w)|\le e\,2^\ell\sum_{s\ge0}
           (j/V_s)^j\prod_i\min(1,V_s w_i).                                  \tag{H6}
$$
若 $w_i<1/j$ 的个数 $m\le j$，直接用 (H3) 和 $s=0$。否则置 $V=1/w_{(j)}>j$，则
$$
              \prod_{i=1}^j w_{(i)}
                          =V^{-j}\prod_i\min(1,Vw_i).
$$
取首个 $V_s\ge V$，乘积增加，$V^{-j}\le e V_s^{-j}$，再用 (H3) 和 $j!\le j^j$ 即得。因 $\sum_{s\ge0}(j/V_s)^j V_s^z\ll_z j^z$，(H5) 的右端在反面乘 $|F_j|$ 时只需额外付 $O(2^\ell j^z)$。

从 $k\ge j+3,\ \ell\le k$ 算起，取 $K=k$，(H4)–(H6) 得
$$
 \sum_{\ell\le k}\int |F_j(k,t)F_j(\ell,w)|\,d\mu_{k\ell}
        \ll_I k^{C_1}\frac{4^k}{(j-1)!\,j^{k-j}}.
$$
对 $j\ge8$，右侧按 k 求和由 $O_I(j^C(4e/j)^j)$ 控制。对换两端处理另一半。若反面取 P，则 $4^k$ 换成 $2^k$。小的固定 j 直接用 PAIRED (1) 并增大常数。由 PAIRED (15)，
$$
    [F_j,F_j]=4j^2,\qquad [P,F_j]=[F_j,P]=2j .
$$
这里 $f_j$ 可由 $j(j-1)\int_0^1 a^{j-2}(v-a)_+\,da$ 表示。$v=0$ 仅有有限阶光滑性，可在小邻域平滑原点，按 PAIRED (11) 与每个固定频块上的连续性过极限，或直接使用上述曲率表示，原点附近的折点一致受控。$v=1$ 附近本来就是多项式。因第一层 $F_j=P=1$，展开 $[F_j-P,F_j-P]$ 后用绝对尾，即得 (H1)。同理 $[F_j-P,P]$ 给 (H2)。PAIRED (13) 允许固定层数限制并在任意子列上再抽取收敛子列，因此得到 §1 的全序列 $\limsup$。

## 4　同一组随机数给全部正项

事实上，$Q_j$ 具有显式的、随 j 嵌套的概率实现。取独立标准指数变量 $E_1,E_2,\dots$，令 $S_n=\sum_{i=1}^nE_i$，定义
$$
     \mathcal H(k,t)=\min\{j\ge k-1:E_i\le2t_i S_{j+1}\ (1\le i\le k)\}.
$$
对第一层有 $\mathcal H=0$。对全部 $k\ge2$，有
$$
        Q_j(k,t)=\Pr(\mathcal H\le j).                                         \tag{H7}
$$
当 $k>j+1$ 时两侧均为零。否则 $(E_i/S_{j+1})_{i\le j+1}$ 在 $j+1$ 维的概率单纯形上均匀，条件中指定某组 $i\in J$ 全部越限的概率是平移后单纯形的相对体积 $(1-2\sum_{i\in J}t_i)_+^j$。容斥即给 (H7)。这里也允许 $j=1$，定义 $Q_0=0$。特别地 $0\le Q_j\le Q_{j+1}\le1$，固定每个合数形状时 $Q_j\to1$。

设 $R_j=Q_j-Q_{j-1}$，$j\ge1$，另取 $R_0=P$。对给定的前 k 个指数变量写
$$
   B=\left(\max_{1\le i\le k}\frac{E_i}{2t_i}-S_k\right)_+ .
$$
若 $B=0$，则 $\mathcal H=k-1$。若 $B>0$，还需等待部分和首次超过 B，故 $\mathcal H$ 的条件分布是 $k+\operatorname{Poisson}(B)$。这是指数间隔的直接计数式，也可对部分和的 Gamma 密度积分验证。因此对 $0\le z<1$，
$$
 \sum_{j\ge0} R_j(k,t) z^j
     =z^{k-1}\Pr(B=0)+z^k\mathbb E(1_{B>0}e^{-(1-z)B}).                         \tag{H8}
$$
两端使用独立随机数时，每个物理地址恰好选出一对整数，非负计数矩阵为 $[R_a,R_b]_N$。$(0,0)$ 的期望正好是 $g_N$，没有赋给合数的误判概率。

可由同证得到不同次数 i、j 的公式。本文仅列 $j-1,j$ 相邻次数。用 $[F_i-P,F_j-P]=4ij-2i-2j+g$，(H5)、(H6) 对任一次数 $j-1$、j 代价仍为 $O(2^k j^z)$。故
$$
 [R_j,R_j]=4+O_I(j^C(4e/j)^j),\qquad
 [R_j,P]=[P,R_j]=2+O_I(j^C(2e/j)^j).                                         \tag{H9}
$$
最后一组等号表示主项相同，误差各自计算。相邻次数的误差中用 $j-1$ 替 j 会多一个多项式因子，已计入 C。

## 5　单端层平均的全部远层符号

对 $k>j\ge1$ 记 $M_{j,k}=\int_{\Delta_k}F_j\,d\nu_k$。若 $k\equiv j\pmod2$ 则 $M_{j,k}=0$。其余有
$$
 \boxed{\quad M_{j,k}=
  \frac{(-1)^{(k-j-1)/2}2^k}{\pi(k-1)!}
                      \int_0^{\pi/2}u^{k-1}\cot^j u\,du.\quad}                \tag{H10}
$$
因此 $k=j+3$ 的层平均严格为负。把 (H1) 的正权多保留两层就会出现真实负项。

取 $e^{-\epsilon v}v_+^j$ 的 Fourier 反演，变换为 $j!/(\epsilon+i\xi)^{j+1}$。施加 $D_k$ 得乘子 $\prod_i2i\sin(t_i\xi)$，令 $\epsilon\downarrow0$，零点处 $k>j$ 使积分可积，无穷远由 $j\ge1$ 控制。把两半合并，异奇偶时
$$
  F_j=\frac{(-1)^{(k-j-1)/2}2^k j!}{\pi}
                \int_0^\infty\prod_i\sin(t_i\xi)\frac{d\xi}{\xi^{j+1}}.
$$
和单纯形一起换元 $x_i=t_i\xi$，用 $\xi^{-j}=(\sum x_i)^{-j}=\Gamma(j)^{-1}\int_0^\infty s^{j-1}e^{-s\sum x_i}ds$。取绝对值后每一项积分 $\int_0^\infty e^{-sx}|\sin x|\,dx/x\ll\min(s^{-1},1+|\log s|)$，故换序合法。取回符号，单因子积分为 $\arctan(1/s)$，于是
$$
 M_{j,k}=
 \frac{(-1)^{(k-j-1)/2}2^k j}{\pi k!}
                \int_0^\infty s^{j-1}\arctan(1/s)^k\,ds .
$$
分部积分后换 $u=\arctan(1/s)$ 得 (H10)。这个符号结论关于单端参考测度 $\nu_k$。真实双端没有使用其乘积为联合密度的假设。

## 6　有限抽查与错位

在本目录运行 `python3 -B high_test.py`，输出 [high_test.json](high_test.json)。全部整数分拆用未归一的整数幂核对。共 $9891$ 个形状、每个次数 $1\le j\le12$，通过点态正性、单调性、相同奇偶消失及 $F_k=2^{k-1}k!\prod t_i$。在六组另取形状上，每组独立抽 $50000$ 次指数变量，(H7) 的最大累计概率偏差为 $.002626$ 以下。另作 (H10) 数值积分，含 $M_{1,2}=2\log2$ 复核和 (H4) 比较。

整数表取 $I=[1/4,3/4]$，局部常数的素数积算到 N。按 $N=8192,65536,200002,294912$ 顺序，真素数对有 $70,408,1096,2754$ 个。右端在同一整数窗上循环平移两个位置，读数变为 $92,876,2392,1373$。以最后一个 N、$j=3$ 为例，$[Q_j,Q_j]_N=6.335392\ldots$，错位为 $4.777983\ldots$。直接用实际 $[F_j,F_j]_N,[F_j,P]_N,[P,F_j]_N$ 展开后，舍去高层的绝对误差是 $.00038673\ldots$。若在这个 N 提前使用渐近常数 $4j(j-1)$ 则得到 $-17.664607\ldots$，真值 $g_N=1.121885\ldots$。因此测试把有限层截断和渐近校准分两列记录。

外部参考与使用范围见 [high_sources.json](high_sources.json)。
