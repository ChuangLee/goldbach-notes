# T17 · 在一维大筛的短素模上多禁一个类

等级为 **[猜想]（按章程待独立审稿）**。以下给出完整推导。这个分母用于估计已预筛补数的中间素因子，保留 Brun–Titchmarsh 中的前导常数。

**引理。** 取实数 $R\ge z\ge2$，以及任意奇素数集 $S\subseteq[3,z]$。对每个素数令 $\rho(\ell)=1+1_{\ell\in S}$。写

$$
 V=\prod_{\ell\in S}\left(1-\frac1{\ell-1}\right),\qquad
 G(R)=\sum_{k\le R}\mu^2(k)\prod_{\ell\mid k}
                                  \frac{\rho(\ell)}{\ell-\rho(\ell)}.
$$

则有精确的一侧界

$$
             G(R)\ \ge\ V^{-1}
               \left(\log R-\sum_{\ell\in S}\frac{\log\ell}{\ell-1}\right).
 \tag{15}
$$

**证明。** 在普通素模上，乘积因子为 $1/(\ell-1)$。若 $\ell\in S$，多出的量为
$h(\ell)=2/(\ell-2)-1/(\ell-1)=\ell/((\ell-2)(\ell-1))$。在平方自由数上乘性延拓 $h$，置 $P=\prod_{\ell\in S}\ell$。展开得到

$$
 G(R)=\sum_{\substack{e\mid P\\e\le R}}h(e)
       \sum_{\substack{d\le R/e\\(d,e)=1}}\frac{\mu^2(d)}{\varphi(d)} .
$$

对平方自由 $d$，所有素因子集合恰为 $d$ 的素因子集合的正整数 $n$，其倒数和为
$\prod_{\ell\mid d}\sum_{a\ge1}\ell^{-a}=1/\varphi(d)$，包括 $d=n=1$。故对 $Y\ge1$，内和（上限写作 $Y$）至少为 $\sum_{n\le Y,(n,e)=1}1/n$。再把每个 $n\le Y$ 唯一分为仅含 $e$ 的素因子的部分和与 $e$ 互素的部分，放开前一部分的大小，得

$$
 \sum_{n\le Y}\frac1n
 \le\frac{e}{\varphi(e)}\sum_{\substack{n\le Y\\(n,e)=1}}\frac1n .
$$

因 $\sum_{n\le Y}1/n\ge\log Y$，内和至少为 $(\varphi(e)/e)\log Y$。放回 $Y=R/e$ 后，可以把外和补到全部 $e\mid P$，新增项的 $\log(R/e)$ 非正。记 $u(e)=h(e)\varphi(e)/e$，对 $\ell\in S$ 有 $u(\ell)=1/(\ell-2)$。由有限乘积展开，

$$
 \begin{aligned}
 G(R)&\ge\sum_{e\mid P}u(e)\log(R/e)\\
 &=\prod_{\ell\in S}(1+u(\ell))
     \left(\log R-\sum_{\ell\in S}
                   \frac{u(\ell)}{1+u(\ell)}\log\ell\right).
 \end{aligned}
$$

乘积等于 $V^{-1}$，括号中的系数为 $1/(\ell-1)$，得到 (15)。∎

**障碍检查。** B2、B4 下，(15) 对任何具有这些局部禁类数的集合成立，因而同样适用于 Liouville 假端点上实际产生这些禁类的两线性式，也适用于固定差 2 的两线性式。它给上筛分母的下界，对真实配对的正性没有单独鉴别力。B1、B3 的解析损失在应用此分母时才出现，B5、B6、B7 均未引入相应的模型或读出假设。 [大筛分母怎样上界计数](T17-small-cofactors.md)
