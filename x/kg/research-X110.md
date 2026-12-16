# X110 · 用一位判断逐个找回未知素数幂

[B] 2026-12-17　[主稿](../../experiments/X110/RESULTS.md) · [路线表](../../experiments/X110/paths.json) · [前例](surveys/X110-quadric.json)

[推过] 直接采用数域 ERH。用短 Legendre 标签分出各个未知素因子，用小分圆域上的两坐标比较读方向。Kummer 的小素数见证保证所有方向同时独立，公开的乘积补齐每列的倍数。完整分解与判别式为单位的一元根判定、有限自由交换 étale 环同构判定各有确定性多项式时间双向归约。前向的问题可一次列完。

[独立评估](../../experiments/X110/prior/direction.md)比较寻找、计数、纯判断。[大素数阶方法](../../experiments/X110/independent/DECISION.md)以格插值免去跨模数标签，得到有理多范数判定。[四元式](../../experiments/X110/QUADRIC.md)仅问是否存在非零点，底域可以改变。[逆向](../../experiments/X110/opponent/CUT.md)给模环程序与阶乘倍数电路的成本联系。

[灵感] 优先研究如何先在两个余特征取得不同答案。阶乘倍数提供了一种覆盖，直接取总积会丢掉区分。
