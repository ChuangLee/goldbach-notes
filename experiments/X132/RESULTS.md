# X132 · 同一个位置，下次还留得住吗

[B] 本轮判断与交接见[研究日志页](../../x/kg/research-X132.md)，逐项前例与比对见[图谱调查](../../x/kg/surveys/X132-motion.json)。以下先依原件区分问题。

## 原来的素数表

| 入口 | 得到什么 | 改一个条件会怎样 |
|---|---|---|
| [每一张有限表](NOFIRST.md) | [推过] 每对只写第一名或第二名与唯一替补。有限组可无限次整批重放，全表却连各用一次也不成 | 忘掉替补的位移后，按序各一枚可以全部实现 |
| [全体跨批配对](ALLPAIRS.md) | [推过] 以固定反向位移名单判定任意多角色。单角色没有无限前 k 名团时，厚度迫出固定 k 个同心步长 | [上限反例](ENDPOINT.md)在同一份素数名单上，任一有限记忆都会有损失 |
| [独立名次核算](audit/RANK.md) | [推过] 任意稀疏时的无限团存在可承载无穷枝问题，要求正的对数上厚度时有三层可数判据 | 固定名次只查不同批，查同批时有平方根上限 |
| [同一枚大加数出现在哪些行](ROWS.md) | [推过] 固定搭档的全轴极限可以在密度一的平移名单上读出任意可数图 | 全看时两枚就会无穷多次相遇。结尾关于最小删行量的两点改进依赖 Hardy–Littlewood |
| [任意联合询问](WITNESS.md) | [推过] 闭支撑含无限记录、发生概率为正及精确概率有不同判据 | 每组允许查任意多组中的一位，和每组可合查平方根量级，结论分开 |
| [无穷图](audit/INFINITY.md)与[固定真图](audit/ORDINAL.md) | [推过] 差加一为素的同一张图中，每点所选邻点有限和半数边际相容的判定可达解析完备。任意不可和的允许缺口仍可保留 | 图上选点与真素平移极限分开，ROWS 给后者的另一种实现 |
| [移动搭档](anchors/MOVING.md) | [推过] 任意无限素数名单可抽到一列，整窗内共用真替补 | 固定旧位置的无限反复和指定偏移 1 是两件事 |
| [失败偏移](audit/ROOT.md)与[复核](audit/CHECK.md) | [推过] 去掉有限多个小素因子后，任意平移短窗的坏名单服从全部固定阶碰撞下界。平移多项式名单有稀薄例外 | 末节独立给出有限状态上的多项式指令。周期可重复，长度 1 没有由此给出 |
| [普通 EH](anchors/ROOT.md)、[分出所有真假](anchors/SPLIT.md)、[模 3](anchors/OFFSET.md) | [推过，依赖普通 EH] 指数大于 \(1-e^{-2}\) 时，预定偏移 1 可同时让两列及有序和在素数减一中 | [整轴版本](audit/INFINITY.md)允许另一半轴上有共同有限基底。正负两向分别选中心 |

## 允许更换或扩充的对象

* [删点](audit/ERASE.md)与[数字分拆](SPLICE.md)各走一端。[推过] 前者只取真素数的子集，能让指定稀疏名单的和全空。其余偶数的表示损失一致是 \(o(N/\log^2 N)\)。这个比较以通常主尺度作分母。后者全用最小素因子超过任何预定门槛的奇合数。同一份分布取任意固定次的和都集中，换两份互补来源却能正好覆盖全部大偶数。一次删除可只留一个空位，也可让预存的整串空位同时出现。
* [整张乘法群](FAN.md)与[三次观测](MARKS.md)。[推过] 反复出现的同一商可以传到每个点。实处和有限处都能近似，回到有理原件还有质因子重数的限制。[高阶抵消](anchors/HIGH.md)和[共同积](anchors/LOCAL.md)把两种提问分别算到 \(m+k\) 和 \(m+k-1\) 个样本。
* [混合](AVERAGE.md)、[少量重样](anchors/MIX.md)、[交错判据](ALTERNATE.md)。[推过] 有时知道每一个点的平均仍可认错。若每批都认同同一有理积，两枚因子在 \(r\) 个内部位置控制方差可认到分母第 \(2r\) 阶。三枚时相应上限已有反例。

## 两条独立的现场

* [海岸](far/RESULTS.md)与[疲劳循环](far/CYCLES.md)。[推过] 固定两张全水位曲线，坡度到两倍可让全部旧地形连续转回同一个参考地形。[连续选路](far/MOTION.md)和[三谷例](far/SKELETON.md)区分逐对与全体同时连续。[排列的过去](audit/COAST.md)给出可行性的空间与记忆下界。保留完整循环后，加速到任意倍也可能接不起来。
* [平直环面](WAVE.md)与[切换外势](SWITCH.md)。[推过] 给定共同势和完整正密度，标准平直环面上全部解释按连续对称分组后至多 \(2^r\) 支，恰可达到。改用[定向三维](ORIENT.md)时可精确留下佩尔曲线。[通用构造](UNIVERSAL.md)和[一条有理余弦](rival/ONE.md)给出固定几何、无共同连续等距变换时两支或无穷支的不可判定性。还可从[独立分路](rival/README.md)追到零点、球面、曲率和有限维障碍。

## 重放

[数值] 在仓库根执行，Python 3 标准库。下面最后两份在临时目录运行避免重写记录。

~~~sh
set -e
base=experiments/X132
for name in fan windings alternate witness rows splice rival/check rival/one audit/coast audit/coast_faces audit/coast_memory
do
    python3 -B "$base/$name.py" | cmp - "$base/$name.json"
done
for name in anchors/replay anchors/high audit/infinity
do
    python3 -B "$base/$name.py" --check
done
tmp=$(mktemp -d)
cp "$base/far/replay.py" "$base/far/skeleton.py" "$tmp/"
for name in replay skeleton
do
    python3 -B "$tmp/$name.py"
    cmp "$tmp/$name.json" "$base/far/$name.json"
done
~~~

[真中心与行号](rows.json)保存了两套地址各 16 种取舍和五次共用替补。[联合询问](witness.json)保存两批各 64 枚真素数中心、一批迁移例与有理极值权。[独立图重放](audit/infinity.json)是三批各 29 个真整数点，每批查 406 对。[整窗](anchors/replay.json)查 2904 项。[数字例](splice.json)与[有理数高阶抵消](anchors/high.json)保留构造参数。海岸、波和混合的有限检查使用按题面合成的精确值。它们检验的是文中的等式与反例。无限命题另有各自推导。
