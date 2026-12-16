# 两端同时超过 17/33，折入 Poisson 变量的两种估计

2026-12-16 [B]。[推过]。延续 [ENERGY](ENERGY.md)，这次让两端都越过半长。直接前例为 [Irving, Average Bounds for Kloosterman Sums Over Primes](https://arxiv.org/pdf/1301.6372#page=4)，第 4–9 页，引理 2.2、2.3、3.1、3.2。其倒数能量与交换模数技巧在此各用一次。区别在于对 Poisson 频率 h **不逐个取绝对值**，两法分别在 $h/p$ 与 $h/d$ 上作合并。第一法只用初等能量。第二法另用普通 Weil 界。保留任意逐整数 d、p、e 系数和任意特定偶中心 N。

## 1　结论

取 $p\le N^u,d\le N^\alpha,e\le N^\beta$，p 可为任意正整数。不要求任一变量与 N 互素。三列复权 $a_p,b_d,c_e$ 可依赖 N 且统一为 $N^{o(1)}$。固定指数和固定内窗 I，写 $w=u+\alpha+\beta-1$。考虑
$$
 \begin{split}
 \frac1N\sum_{\substack{x+y=N\\x/N\in I}}
       \sum_{\substack{pd\mid x\\ e\mid y}}a_p b_d c_e
   &= |I|\sum_{\substack{p,d,e\\(pd,e)\mid N}}
             \frac{a_p b_d c_e}{[pd,e]_{\rm lcm}}
                  +O(N^{-\delta}) .
 \end{split}                                                         \tag{L1}
$$
以下两组条件取其一，则 (L1) 对某个 $\delta>0$ 成立。可对调 p、d。

* 对某个固定整数 $k\ge1$ 有
$$
 \boxed{\quad (2k-1)w<u,\quad (2k-1)w+\beta<u+k\alpha,\quad
               2kw<\beta,\quad 2w<\alpha .\quad}                     \tag{L2}
$$
* 或者
$$
 \boxed{\quad u+\beta<1,\quad 5u+6\alpha+2\beta<4,\quad
                     2u+2\alpha+3\beta<3 .\quad}                      \tag{L3}
$$

(L2) 的 $k=1$ 就是 ENERGY。两端等长 $u+\alpha=\beta=\theta>1/2$ 时，$k=2$ 只需 $\min(u,\alpha)>3(2\theta-1)$，可到 $\theta<6/11$。例如 $u=\alpha=.27,\beta=.54$。(L3) 可取 $u=4\theta/5,\alpha=\theta/5$，得到 $\theta<5/9$。例如 $u=.44,\alpha=.11,\beta=.55$。两条都需要 p 和 d 上分离的系数。若直接取 Irving 的引理并逐 h 取绝对值，$u=\alpha=\theta/2$ 的第一法仅到 $8/15$，第二法对最佳拆分到 $6/11$。

## 2　公共展开

令
$$
 r_1=(p,e),\quad r_2=(d,e/r_1),\quad r=r_1r_2=(pd,e)\mid N.
$$
作代换 $p=r_1 p',d=r_2 d',e=r n$，$T=N/r$。余下条件 $(p',r_2 n)=(d',n)=1$，其中 $(p',r_2)=1$ 留在第一列。去撇号后，取
$$
 p\asymp P\ll N^u/r_1,\quad d\asymp D\ll N^\alpha/r_2,\quad
 n\asymp E\ll N^\beta/r .
$$
如 ENERGY §2 处理零频、平滑和截断。非零频 $|h|\asymp H\ll(PDE/T)N^{3\epsilon}$ 分正负。只须证明下列式子一致有固定幂节省
$$
 \frac1{PDE}\sum_{p,d,n,h\atop (pd,n)=1}
       a_p b_d c_n v_h\,
         e\left(\frac{T h\overline{pd}}n\right),\qquad |v_h|\le1 .       \tag{L4}
$$
此处三列已重命名并吸收分离后的光滑因子，外面的 $1/r$ 和 $N^{O(\epsilon)}$ 按 ENERGY 处理。所有最终单项在盒长 P、D、E 上均用非负幂，适用于从 1 起的全部盒。

## 3　第一法

固定 n，$g=(T,n)$，$q=n/g$。如 ENERGY (E4)，按 $h\overline p\bmod q$ 聚类的系数 $A_j$ 满足
$$
      \|A\|_1\ll HP,\qquad \|A\|_2^2\ll N^{o(1)}HP(1+HP/q).
$$
任意 $N^{o(1)}$ 系数以下统一并入该类损失。由插值，
$$
      \|A\|_{2k/(2k-1)}
              \ll N^{o(1)}(HP)^{1-1/(2k)}(1+HP/q)^{1/(2k)}.
$$
另一列的 $2k$ 矩按 j 的加法正交至多 $q J_k(D;q) N^{o(1)}$。这里 $J_k$ 计至多 $2D$、与 q 互素的 $2k$ 元分母组，前后两半的倒数和模 q 相等。则
$$
        \sum_{q\asymp Q} J_k(D;q)\ll N^{o(1)}(Q D^k+D^{2k}).
$$
这是 Irving 引理 2.3。短证如下。有理数倒数和不相等时，清分母后的非零整数只有 $N^{o(1)}$ 个模数可整除。相等时每个素数在诸分母中的最高次数至少出现两次，故最小公倍数的平方整除全部分母的乘积。最小公倍数至多 $(2D)^k$，给定它后每枚分母至多 $N^{o(1)}$ 个选择。

固定 $g\mid T$，$Q=E/g$。对 j 用 Hölder，再对 q 用上述均值，(L4) 的相应贡献至多
$$
    \frac{N^{o(1)}H}{g}
       \left[\left(\frac1{HP}+\frac1Q\right)
                              \left(1+\frac Q{D^k}\right)\right]^{1/(2k)} .
$$
求和后可把 Q 换成 E 并删掉 $1/g$，损失 $N^{o(1)}$。上界的 $2k$ 次方只需看四个量
$$
 \frac{H^{2k-1}}P,\qquad
 \frac{H^{2k-1}E}{P D^k},\qquad
 \frac{H^{2k}}E,\qquad
 \frac{H^{2k}}{D^k}.
$$
用 $H\ll(PDE/T)N^{3\epsilon}$，先看 P、D、E 的非负次幂，代满三个盒长。因 $H$ 的满盒上界为 $N^{w+3\epsilon}/r$，$r_1,r_2$ 的净幂均非正。四项的指数恰对应 (L2)。

## 4　第二法

固定 p，把 n 的权用 Cauchy 去掉，平方后出现两组 $d_1,d_2,h_1,h_2$。写
$$
       C_0=p d_1d_2,\qquad \Delta=h_1d_2-h_2d_1 .
$$
若 $\Delta=0$，按相同整数积计数，有 $O(N^{o(1)}HD)$ 组，内和至多 $O(E)$。若 $\Delta\ne0$，对 n 求和的相位为
$$
 e\left(\frac{T\Delta\overline{C_0}}n\right)
   = e\left(\frac{T\Delta}{n C_0}\right)
                  e\left(-\frac{T\Delta\overline n}{C_0}\right).
$$
第一个因子的总变差为 $O(TH/(PDE))=O(N^{3\epsilon})$。第二个因子按模 $C_0$ 完备化，在任意子区间上有
$$
 \left|\sum_{n\in J,\ (n,C_0)=1} e(-T\Delta\overline n/C_0)\right|
 \ll N^{o(1)}
          \left(E\,\frac{(T\Delta,C_0)}{C_0}+\sqrt{C_0}\right).
$$
零频为 Ramanujan 和。非零频 j 用 Weil 界 $\tau(C_0)\sqrt{C_0(j,C_0)}$，乘归一化区间 Fourier 系数 $O(1/|j|)$ 并求和，因 $\sum_{1\le j\le C_0}(j,C_0)^{1/2}/j\ll N^{o(1)}$。这也给出了不要求 $T$ 与这些变量互素的版本。

对零频中的最大公因数，
$$
 \frac{(T\Delta,C_0)}{C_0}
      \le \frac{|\Delta|(T,C_0)}{C_0}\ll\frac{H}{PD}(T,C_0),\qquad
 \sum_{p,d_1,d_2}(T,p d_1d_2)\ll N^{o(1)}PD^2 .
$$
最后一式按整数乘积聚类后用 $\sum_{j\le X}(T,j)\le X\tau(T)$。对 p 的外和使用 Cauchy，含 $1/(PDE)$ 的 (L4) 因而至多
$$
      N^{O(\epsilon)+o(1)} H
          \left(\frac1{HD}+\frac{\sqrt P\,D}{E}
                                +\frac{H}{PD}\right)^{1/2}.
$$
三项平方后代入 H 的上界，所得指数依次为
$$
       u+\beta-1,\qquad
       (5u+6\alpha+2\beta-4)/2,\qquad
       2u+2\alpha+3\beta-3 .
$$
三个条件下均有固定幂节约。$r_1,r_2$ 的幂同样非正，允许任意中心及共同因子。
