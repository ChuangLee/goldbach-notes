# 5　用频率正交性重证无理伸缩的除数相关

**[已知定理+出处]** 对每个固定的无理数 $\vartheta>0$，AMRS 定理 1.2 的第二个结论为 $\int_1^X\Delta(x)\Delta(\vartheta x)\,dx=o(X^{3/2})$。已读到原文。其证明经命题 1.1 估计接近共振的频率对，还对有限无理性指数给出定量节省。[AMRS 定理 1.2、命题 1.1 及其证明](https://arxiv.org/pdf/2305.06260#page=6)

**[猜想]（另一完整证明草稿，待独立审稿）。** 令 $D(t)=t^{-1/2}\Delta(t^2)$。第 2 项所引的已知单函数均方逼近给出其频率 $\pm4\pi\sqrt n$。伸缩后 $D(\sqrt\vartheta\,t)$ 的频率是 $\pm4\pi\sqrt{\vartheta m}$。两集不交，因为 $n=\vartheta m$ 会使 $\vartheta$ 有理。因此 (2.2) 给出 $\int_1^T D(t)D(\sqrt\vartheta\,t)\,dt=o(T)$。令 $T=\sqrt X$，换元并分部积分即得

$$
 X^{-3/2}\int_1^X\Delta(x)\Delta(\vartheta x)\,dx
 =2\vartheta^{1/4}T^{-3}\int_1^T t^2D(t)D(\sqrt\vartheta\,t)\,dt=o(1).
$$

**压缩范围。** 对固定无理比值的零极限，这个证明只调用已经独立成立的单函数 $B^2$ 估计与频率正交性，免去 AMRS §4 对近共振双和的分段估计。两个证明的输入成本在于前者借用 Heath-Brown 的均方逼近，后者从截断 Voronoi 公式起步。若要求命题 1.1 的幂次节省，本证明没有压缩力。
