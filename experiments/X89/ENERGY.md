# 标一枚真实除数后的逐偶中心能量校准

2026-12-16 [B]。[推过]。本篇只用 Poisson、有限正交和初等约数界。保留 $x+y=N$，并用同一个素数标记所产生的第二组同余 $h p'\equiv h'p$。在 [EXTEND](EXTEND.md) 中用于校准跨半长轴上的二次误差。

## 1　结论

取固定正数 $u,\alpha,\beta$，满足
$$
 \begin{split}
 u+\alpha+\beta/2&<1,\qquad
 u+\alpha/2+\beta<1,\\
 \alpha+\beta&<1,\qquad \beta<1/2 .
 \end{split}                                                        \tag{E1}
$$
设 $p\le N^u,\ (p,N)=1$，p 可取素数，也可取任意正整数。令 $d\le N^\alpha,e\le N^\beta$。三列复系数 $a_p,b_d,c_e$ 模不超过 1，任意依赖 N。先在**全部展开式**里要求 $(p,e)=1$。则对固定内窗 I，某个 $\delta>0$ 有
$$
 \begin{aligned}
 \frac1N\sum_{\substack{x+y=N\\x/N\in I}}
       \ \sum_{\substack{p d\mid x,\ e\mid y\\(p,e)=1}}a_p b_d c_e
     &=
     |I|\sum_{\substack{p,d,e\\(p,e)=1,\,(d,e)\mid N}}
           \frac{a_p b_d c_e}{[pd,e]_{\rm lcm}}+O(N^{-\delta}).
 \end{aligned}                                                      \tag{E2}
$$
$(p,e)=1$ 恰好是 $(p,N)=1$ 的自动后果，所以两边均不需要额外记录这个条件。若 p 是真素数且 $p\ge N^\eta$，$\eta>0$，可以一开始就删去 $p\mid N$ 的整批行。因为标记总共至多 $1/\eta$ 个，真实表和主项按约数界均只花 $N^{-\eta+o(1)}$。对主项，固定这样的 p，$1/[pd,e]$ 可按 $r=(pd,e)\mid N$ 展开，条件 $r\mid pd$ 要求 $r/(r,p)\mid d$，故对 $d,e$ 的总和 $\ll N^{o(1)}/p$。三列系数只要一致 $N^{o(1)}$ 也可。

这里 p 标记从左模数中真正分离出来。$u=.251,\alpha=.500,\beta=.497$ 是一个例子。长度 $.751$ 的一般系数只用两列任意系数的 Bettin–Chandee 三线性式到不了这组参数。

## 2　证明

先取光滑 $w(x/N)$，支撑在略宽固定内窗内，任意固定阶导数成本允许 $N^{O(\epsilon)}$，第 j 阶至多 $O_j(N^{j\epsilon})$，第一阶导数的 $L^1$ 另取 $O(1)$。写
$$
         r=(d,e)\mid N,\quad d=r m,\quad e=r n,\quad T=N/r .
$$
分二倍小盒 $p\asymp P,m\asymp D,n\asymp E$，变量 1 也含在首盒。$(p,n)=(m,n)=1$。沿 $x=r p m k$ 在 $k\equiv T\overline{p m}\pmod n$ 求和。Poisson 的零频即主项，非零频的每一项为
$$
    \frac{a_p b_{rm}c_{rn}}{r p m n}
       \widehat w\left(\frac{h T}{p m n}\right)
                       e\left(\frac{h T\,\overline p\,\overline m}{n}\right).    \tag{E3}
$$
取 $H$ 为 $|h|$ 的二倍盒长，正负另分，只需
$$
             1\le H\ll (P D E/T) N^{3\epsilon}.
$$
余项按充分多次分部积分任意省幂。对 $\widehat w$ 与分母的光滑因子作分离。具体地，在 $p/P,m/D,n/E,|h|/H$ 的盒上乘固定光滑平台，作四维 Fourier 展开。每坐标至多二阶导数只花 $N^{O(\epsilon)}$，系数绝对和也有同一上界。故只须估计模一加权指数和，最后乘 $N^{O(\epsilon)}/(r P D E)$。

固定 n，令 $g=(n,T)$，$q=n/g$。按 $j=h\overline p\bmod q$ 聚类，系数记为 $A_j$。由整数乘积碰撞
$$
 \begin{split}
 \sum_{j\bmod q}|A_j|^2
     &\le\#\{h p'\equiv h' p\bmod q\}\\
     &\ll N^{o(1)}H P(1+H P/q).
 \end{split}                                                        \tag{E4}
$$
因两边整数积大小至多 $4HP$，每个积的分解数至多 $N^{o(1)}$。此处不需要 p 是素数或 h 与 p 互素。把 m 的权按 $(T/g)\overline m\bmod q$ 聚类，记为 $B_j$。同一余类中的 m 至多 $1+O(D/q)$ 个，故 $\sum |B_j|^2\ll D(1+D/q)$。对这两个类向量用加法正交，得到
$$
    \left|\sum_{j,k\bmod q}A_jB_k e(jk/q)\right|
       \le\sqrt q\,\|A\|_2\|B\|_2 .
$$
$q=1$ 也包括在内。用 $q\asymp E/g$，除去 $PD$ 后，上式由
$$
     N^{o(1)}\left(
       H\sqrt{g/E}+\frac H{\sqrt D}+\sqrt{H/P}
                     +\sqrt{H E/(P D)}\right)                        \tag{E5}
$$
控制。对 n 取平均，$\sum_{n\asymp E}\sqrt{(n,T)}\ll E\sum_{g\mid T}g^{-1/2}\ll EN^{o(1)}$，故可删去 $\sqrt g$。

由 $D\ll N^\alpha/r,\ E\ll N^\beta/r$，代回 H 后，括号四项按顺序至多
$$
  N^{3\epsilon+o(1)}
       \left(\frac{N^{u+\alpha+\beta/2-1}}{\sqrt r}
             +\frac{N^{u+\alpha/2+\beta-1}}{\sqrt r}
             +\frac{N^{(\alpha+\beta-1)/2}}{\sqrt r}
             +\frac{N^{\beta-1/2}}{\sqrt r}\right).
$$
(E1) 给固定幂节省。对 $r\mid N$ 及全部盒求和，耗费 $N^{o(1)}$。取 $\epsilon$ 充分小。光滑内外宽度为 $N^{-\epsilon}$，恢复原窗时真实误差用每行 $N^{o(1)}$，主项误差用 $\sum_{r\mid N}1/r$ 乘三份调和和，得到 (E2)。

## 3　与短线性标记的区别

在 $u+\alpha>1/2$ 时，p 和 d 共用第一端，主项仍精确分离。第二端 e 总短于半长，因此 (E2) 本身仍符合 [COVARIANCE §1](../X78/COVARIANCE.md) 的单端短标记反例。后用 (E2) 控制对一列**真素数**加权后的失配二次型，才出现超过两端短标记的约束。
