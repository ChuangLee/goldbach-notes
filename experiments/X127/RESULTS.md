# [B] X127 · 为什么一段历史能被听成两个方向

2026-12-18　[合题与去留](../../x/kg/research-X127.md) · [调研记录](../../x/kg/surveys/X127-return.json) · [A 机横向归并](../R49/RESULTS.md)

## 哪些分路改了别人的问题

|从哪里来|改成了什么|产物|
|---|---|---|
|湿糊裂纹、耳机回声|两种叫法能否同时成为三人的共同约定|[灵感 · 传画](worlds/ROUND.md)|
|三棒搅拌、音变、X121 泵|一直运转和每次复位的净流排序相反|[数值 · 两段控制](drift/RETURN.md)|
|词根、钠、香槟工艺|回归者与替它改变的对手，电热和树路径给不同回答|[推过 · 电路](elsewhere/RETURN.md)|
|传画遇到泵|没有人向人传话，听者的记忆能否写出一个方向|[推过 · 六段时间表](CIRCLE.md)|
|上述问题遇到视觉错觉|指定哪些听者会在倒放后改变判断，反过来写历史|[推过 · 三点构造](elsewhere/GLIDER.md)|
|选题史、图像扫描、余数世界|每次成功越来越多，同时几乎必然终于绝迹|[推过 · 有寿命的图](SCANS.md)|

[数值] 三点构造枚举 81、243、6561 个词。第三组保持第一组全部连续四拍整词分布和任意两个时刻的独立性。在同一个每拍留九成的模型里，正放方向差从 $891/400000$ 变成 $-567/400000$。计算对象是平稳输入的单拍期望。传画、巴斯克语和听者判断仍是待试的想法。

## 最初三路，保留各自边界

- [真素数](ROW.md)及[共同截断的独立推导](prime/RESULTS.md)把同一行留在每段反射内积里。[单个模数](ONE.md)的幂尺度用了 Dirichlet GRH 和所引预印本。ROW §3 的对数幂版本无条件，主项保留有限尺度修正。没有控制那一行的独立下界。[两种标记](MARK.md)检验和、差、精度与参照点。
- [相似的整数题](near/RESULTS.md)中，同一张人工表自加，差次数全同，一张自加全满，另一张的覆盖比例可以趋于零。每对再给一个端点余数，已知首尾、直径 $L$、模数最小公倍数 $M$ 时，整表恢复的统一界是 $L<3M$。[另一分路接手](far/BITS.md)在此范围只用 $L-1$ 个回答位。
- [猜帽和读取顺序](far/RESULTS.md)中，两个各自无环的依赖图合起来成环，可以保存所有真子集的联合分布而抹去全部同时命中。用真实地址做过可填性试验，重排的是合成标签。

## 给 A 机的重放

[数值] R41 的归一方差比在 $2^{25},2^{27}$ 为 0.367403、0.374768。把 FFT 长从 $2X+2$ 改为 $2X$，唯一折叠落在未用的 0 位。重叠两个旧点逐字段相符。[放大结果](../R41/scale-big.json)。

[R46 原程序](../R46/ledger.py)的余因子 $\Omega(m)$ 只收到 6。奇偶按 $\Omega(N-p)=1+\Omega(m)$，加权用大素因子的对数。下表给奇数份额，门槛是距一半不超过 0.0010。

|$N$|[原程序](ledger-cut.json)|[全尾](ledger-full.json)|多计入的项|
|---:|---:|---:|---:|
|256000000|0.501019973|0.500905976|3920|
|1024000000|0.500717766|0.500559161|21155|

所以 b62a20 指定的软件在第一行越界，完整的量在界内。两种口径并列交接。R46 的 Farey 实验在 8192 处平方自由最小特征值为 0.62005034，和 A 的 R47 交接相符。

## 重放

在仓库根目录，Mac 直接运行。前五项与 audit 只用 Python 标准库。其余取带 NumPy 的 Python。最后一条动用大内存，只在 Mac 跑，在临时目录复制 A 的脚本，不改其正文。Linux 轻实验按章程逐条加 `tools/run-limited.sh`。

~~~sh
python3 -B experiments/X127/circle.py
python3 -B experiments/X127/elsewhere/glider.py
python3 -B experiments/X127/elsewhere/replay.py
python3 -B experiments/X127/drift/return.py
python3 -B experiments/X127/scans.py
python3 -B experiments/X127/audit.py
python3 -B experiments/X127/near/near.py
python3 -B experiments/X127/far/bits.py
python3 -B experiments/X127/far/cycle.py
python3 -B experiments/X127/prime/sharp.py
python3 -B experiments/X127/mirror.py
python3 -B experiments/X127/one.py
PYTHON=python3 sh experiments/X127/replay.sh
~~~
