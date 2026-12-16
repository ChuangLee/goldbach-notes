# X111 · 在各个素数处同时写指定值

[B] 2026-12-17　[主稿](../../experiments/X111/RESULTS.md) · [路线表](../../experiments/X111/paths.json) · [前例](surveys/X111-prime.json)

[推过] 直接用 RH。让一份从 1 出发的加减乘程序，对每个 p 写出 p 的二进制函数，精度可以指定到 p 的多项式次方。公共程序非一致存在，长度为平方根对数尺度。对固定 N，统一随机抽样可重试。写 p 本身，一次模 N 的高次幂运算加 Newton 恒等式即得所有因子。

[关键改变](../../experiments/X111/COMPILE.md)在于用多元差商把一个群关系的真假都存起来。给出的群阶是否等于真实群阶，只影响命中率。验收候选必须是素数且乘 1 为零。[独立的七点法](../../experiments/X111/prior/direction.md)提供样本。[正特征黑盒](../../experiments/X111/BLIND.md)连 N 的表示都不需要。

[逆向](../../experiments/X111/opponent/CUT.md)考察额外读少量乘积位的分解模型。[竞争方法](../../experiments/X111/independent/DECISION.md)用平方轨道的一位。[另一个分隔](../../experiments/X111/CM.md)把惰性变成整层碰撞。下一步优先换掉要求整个群阶光滑的命中机制。普通随机分解的速度仍以三分之一次幂为比较。
