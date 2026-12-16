# [B] TRACE 内审与去留建议

已见 TRACE、PAIRS、KERNEL、SELBERG 的原题面。保留 TRACE 的形状核和同一 b 上的非负平方。下一次先试把每个 b 的全部斜率压成一项，再决定是否要研究短素数间距。

## 原稿

[推过] 未见影响结论的符号或归一错误。

* 独立随机排列给一个相对排列，故核 (1) 只余一个 $1/k!$。字串各位从 1 起，几何级数首项给 $2^{-k}\prod t_it_i'$。
* 对混合项先条件化 $y\ne0\bmod\ell$。余下 $\ell-1$ 类中，$b=0$ 总占一类，$y'=0$ 在 $\ell\mid h$ 时已被排除，故再筛 $2-1_{\ell\mid h}$ 类。两个模型归一中的一份来自 $\rho/\rho_P$。混合两项共减二份，模型平方加一份，(8) 的净号为负。
* 两枚斜率在单位中相同的概率为 $1/(\ell-1)$。局部平均进而为 $(1-(\ell-1)^{-2})^2$。卷积积分给 $H\kappa$，两次卷积的分母为 $H^2$，近邻两区间只有一个公共实长度，故系数 $|I|\gamma=1/8$。有限投影耗尽只需利用 $K$ 非负逐项支配及比较常数尾，足以推出原条件证明。

## 可以先去掉哪一段信息

[推过] 沿用 TRACE §5 对每一个固定紧内坐标的残差 $R_\alpha$。设 $X_b=N/b$，
$$
 M_\alpha(b)=\sum_{p\in{\cal P}}(\log p)R_\alpha(p,b),\qquad
 E^*_\alpha=\frac1N\sum_b\frac{V(b)}{X_b}|M_\alpha(b)|^2 .
$$
只须每一个 $E^*_\alpha=o(1)$。原来的 $\mathcal E_\alpha$ 对应保留每个斜率窗的残差。把该窗先对 x 积分除以 H 正好得 $M_\alpha(b)$。支持长度至多 $|I|X_b+H$，所以
$$
 E^*_\alpha\le(|I|+o(1))\mathcal E_\alpha .
$$
对 TRACE §6 的一项 $u(\log p/L)v_b$，可在 $p\in X_b I$ 上把 $u(\log p/L)/\log p$ 换为 $u(\log X_b/L)/\log X_b$。两者差 $O_F(L^{-2})$。按 $V$ 在所用 b 上的下界及 (4) 的单式上界，对 $\sum_{p,b}(\log p)|v_bR_\alpha(p,b)|$ 只需 $O_{F,\alpha}(N)$。主项用 $\sum_b X_b|v_b|^2/V(b)\ll_F N$ 作一次 Cauchy，正好给 $O_F(N\sqrt{E^*_\alpha}/L)$。这解释了为什么所有左端形状都用不上同一 b 上的短窗位置。原 (T) 给出沿截断极限需要的版本，见末段。没有断言完整正核的远端尾部也随之等价。

[灵感] 相应的正总量把 TRACE (1) 中的 $\kappa/H$ 换成 $b/N$，去掉 $|p-p'|<H$，仍取 $p\ne p'$。参考常数预计为 $C|I|^2\gamma=C/24$。两枚斜率在 $X_b I$ 中独立取，每次给一个 $|I|$。此处应先检验的对象是同一大模 b 上单个余类 $N\bmod b$ 的带素数商权分布。其模长可远过平方根，商 $p=(N-y)/b$ 必须为素数。直接套已有的合数在进程内分布，会漏掉这一层条件。若先做反例，可令同一 b 的两个斜率半段有等量反向偏差，观察短窗超额和整段超额能分开多少。

## 哪个前例能消去外围条件

[灵感] 全段版本固定模斜率平均可直接按素数定理。对混合项，固定紧内形状至少有两片可分，单式模数 $pmN^{o(1)}\le N^{.40}$。可试 [Tao 讲义定理 16](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/) 的一般卷积形式。先将形状细分为盒，以一枚素数作 Siegel–Walfisz 因子，剩下乘积作另一因子。全段的 $b/N\asymp1/p$ 可付清 $\sum_{p'\asymp p}\log p'$，于是对 p 用模数平均。这里还有除数重数与端点归并待写。即使这些全部完成，仍只解决混合项。应把新算术投入集中到 $M_\alpha(b)$ 大偏差所需的素数商偏置。

## 来源

本轮外部实读范围与未命中见 [order_sources.jsonl](order_sources.jsonl)。尤其 DECODE_WORDS §2 的整数行列式和两组三维、二维幂次盒有 [Waldschmidt 第 3 页](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/SixExponentialsIrrationality.pdf#page=3) 的直接前例。应把其使用范围写成对近似约数指数的分离及地址信息审计。

## [B] 主线复核补记

上文的蕴含关系按 [TRACE §5–6](TRACE.md) 的截断极限使用。式 (8) 对固定截断保留常数尾，单凭该式不能把任意一个截断的平方费用直接说成零。先在原坐标上令截断退去，再恢复紧内形状，足以推出所需的线性测试。下一步采用 [DILATE](DILATE.md) 的全段试题。GRH 继续直接用于全群均方，外围假设的替换暂存。
