# X132 独立分路

[B] 推过。主路的起点见[平直环面](../WAVE.md)。这里按可以改变的条件分开读。

* [一条余弦](ONE.md)与[有限维障碍](FINITE.md)配对。固定一张有理解析度量，自由演化。只输入一个有理 Fourier 系数，恰两支与无穷支不可判定。流量仍只张成有限维空间。若把速度也放在固定有限维空间，能用的密度就只有有限种。[有理三角多项式](RATIONAL.md)保留较早的固定速度空间构造。
* [曲率与 Pell](CURVATURE.md)给非负截面曲率的上界、斜格上的单支和无 Killing 场的同模无穷族。[关掉势](FREE.md)追到无 Killing 场的二维环面至多四支、闭曲面与三维的区别、高亏格下的静态两支上界。定向三维的另一条构造见[主路](../ORIENT.md)。
* [球面照片](SPHERE.md)允许零点，用三张照片给 $S^2$ 任意有限带自由波的两支上界。[两处零点](ZERO.md)保留切换后第三阶整场读数仍不能分开的输入。

[数值] 从仓库根执行以下命令，两个程序只用 Python 标准库。第一份核曲率例、切换、球谐与基础有理编码，第二份单独核一条余弦的两个 Pell 参数组和错位对照。

~~~sh
python3 -B experiments/X132/rival/check.py | cmp - experiments/X132/rival/check.json
python3 -B experiments/X132/rival/one.py | cmp - experiments/X132/rival/one.json
~~~

[前例定位](sources.jsonl)记录各步骤的直接来源和量词差别。下一次改动放在各题末尾。最值得继续区分的是有限维的流量与统一有限带宽的流量，及两张球面照片与三张的差距。
