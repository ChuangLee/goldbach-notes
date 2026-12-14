# [B] 从计算过程提取约束

[灵感] 给现有的“规律即压缩”加一个可选动作。机器先造两个算出同一结果的过程，让它们在中途只能分别看某些下标。再问哪一步合并改变了反例还能做的事。高分读数先换基拆一次，寻找已经混在其中的目标量。

## PENG Bo 提醒了什么

[PENG Bo 的知乎回答](https://www.zhihu.com/question/2115273409206694942/answer/2115475267883906488)从 $0,1,2,3$ 上的幂表入手。列换成下降阶乘，行列式仍是 12。沿主对角线得到 $0!1!2!3!$，沿差分解看到所有点对。作者把这个例子接到升维、进位和优先保留加法。最值得借的是让**同一次计算的不同写法暴露不同限制**。作者关于进位与上同调的联想和论文中控制进位代价的具体步骤可以分开使用。

[OpenAI 的发布记录](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md#december-12-2026)把三组手稿分开。[abc](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex)比较高度和不同素因子的乘积，[Schanuel](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Schanuels-conjecture-December-11-2026/build/main.tex)把指数关系送到沿路径的积分与周期估计。下文的数位机制取自 Dedekind ζ 的 ERH 稿。

- [同一整数](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L247-L269)上，模每个 $p$ 都有两列重合。把行列式直接乘方，局部重数和总成本会[同比增加](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L405-L411)。升维的判断标准是能否改变这两个量的相对增长。
- [附加数字](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L763-L814)取 $y=u+q^m v$。已经给出 $u$。再交出 $v$，复制 $y$ 的秩增量为零。若交出 $c=v-b\bmod q$，$b$ 可独立变化，给定 $c$ 后 $v$ 仍有 $q$ 个选择。两种标签都能取 $q$ 个值，留给后续计算的自由度完全不同。
- [算术张量几何](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L76-L99)用下标位置和允许的局部映射标定共享成本。平面上同一标签有 $r$ 种值，成本为凸包周长的一半乘 $\log_2 r$。两点时几何因子取距离。ERH 稿中，[一种假想的素数过剩会压低增量，独立构造又要求它大](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L492-L517)。[前面的进位会污染后面的数字，作者另外支付传递它的成本](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L6974-L7014)。可参照 [Eto 的讲解](https://hexagonmath.org/pdf/2612.01637v1#page=1)。

## 固定和的一个陷阱

[推过] 对 $a+b=N$，越过模 $d$ 边界的进位为 $[a\bmod d>N\bmod d]$。给定 $N$ 和一侧余数就能算出。若 $N=2^k$，两个加数都为奇数，$d=2,4,\ldots,2^k$ 的进位甚至全为 1。单看原加法的进位数，选用哪种观察者会决定它还能带来多少信息。

[项目纲领](../../notes/02-compression-program.md)已问反例在随机模型里有多昂贵。[F09](../../x/ideas/cards/F09.md)保留混合基的中间数字来换序，[R03](../../x/ideas/cards/R03.md)问附加数字的条件增量，[F13](../../x/ideas/notes/places.md)要求同一子式同时付款，[M49](../M49/RESULTS.md)已经试过先相遇还是先汇总。M52 把它们接成一个问题。**给出同样多的数位后，什么操作能让反例失去自由度？** 样本表上用可行权的最坏差额衡量，秩和香农熵各有自己的观察口径。

## 让名字、位数、价格分别变化

[数值] 最想保留[碰撞实验](BLIND.md)的换法。让机器从所有地址上的左右组合中抽票。它只须分别知道两张票在左侧和右侧是否重名。这个观察者看不见左右名字怎样对应，仍能给任意对应的命中数量设下界。现在要估的是两侧同一批地址的 Gram 矩阵内积，目标门槛从一次配对移到了二阶碰撞。汇总时需要共同的地址，独立打乱两侧地址会改变问题。

[数值] [M52](RESULTS.md) 让同一补数的余数不断自加。第 14 位已经给出，改变的是它能跟谁一起被读。三位合计最能抬高下界，换成符号后，原整除目标正好是它在余数反射下的对称部分。独立翻转各素数之后平均为零的跨素数乘积，在中心有效，邻居上留下了同值反号的权。

[灵感] 以后遇到一个好信号，可以从任一端开始。

1. 固定输入，把被合并的下标重新拆开。改动一次相遇的顺序，保留前后两份可执行读数。
2. 固定已经给出的信息，造最会伪装的反例。让它贴着同一个 $N$ 走。记录能让它失效的精度，或者交出仍然可行的一份权。
3. 给新读数找一个便宜的变换，例如换基、反射或交换两端。把其中直接复原旧目标的部分拿掉。拿掉后仍能用的动作优先换材料。

**下一次最想试的变异。** 把 `65528/change.z` 和 `65542/change.z` 当成两份输入。各自的同侧统计已经锁死。只在同一个 $p$ 上比较两个补数的数位，先给出不带方向的两张统计表，再准许传一枚“加上 14 是否越过模 $q^a$ 边界”的进位。比较共用 $p$、各自打乱、允许各自重选权三种情况。如果单靠共用 $p$ 就已定号，保留共用输入这一步。这条分支与 [A] 的 [R19](../../x/il/R19.il) 共用余因子方向分别记录。
