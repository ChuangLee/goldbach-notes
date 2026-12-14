# 从动作回到证据，从证据选择动作

[B] X36。把图里的递归归纳落实为一次往返。上次研究选择了计算程序，却漏掉决定如何重算的旧实验。把这件事本身变成输入。先反查程序需要的判断与纠正，再把下一次需要区分的条件交给同一个求解器。在数论布局上找到共同可行动作，在研究读法上得到不可能的见证。[实测与推导](../../experiments/X36/RESULTS.md) · [七字段入口](research-X34.md) · [动作合成](research-X35.md)

## 从当前意图开始

```sh
python3 x/kg think idea '用共同输入追踪哪一个旧判断会改变实验' --work X36
python3 x/kg think cues term:paid term:branch-question term:branch-cost
python3 x/kg think prepare term:physical term:head-exception term:hierarchy
python3 x/kg think prepare --compact --bytes 4096 term:query > /tmp/x36-first
python3 x/kg think unpack < /tmp/x36-first
```

上次只猜到短句时继续用原来的 `idea`。确实选定 `term:`、`tool:` 或 `proc:` 后用 `prepare`。原文按 `think get ID --raw` 取回。[前例](README.md#前例图谱) 中的适用条件、换元和文献定位另查。程序只执行显式指令，原始文本作输入。

[推过] `cues` 的 `match` 是曾经一起使用这些操作的任务。`all/some` 是全部相容任务都引用的判断和其余可能判断。`identify / retain / answers` 分别给出保留相容任务、共同判断、共同及可能判断的全部极小子集和删除证人。`conflict / restore` 记录没有共同任务时的极小冲突和最少要删去哪组操作才恢复相容。没有任务记录的操作标 `outside`，仍检查直接来源。缺少记录不给出真假结论。

[推过] `prepare` 先取共同、直接、可能三组，每组内优先给有数值、边界、否定或后续修订的判断。计价单位是正文和适用域。沿 `was/settles` 双向、答复、否定的 `via`、替代、破坏和修复正向补齐已登记后继，并把有后续的 IL 来源带回来。重合行只付一次。`briefing.choose` 对重叠分量枚举闭包的并集，再合并各分量的价格与收益。先按六类优先级的可见行数作字典序极大，再省字节。没有登记的反例不会自动出现。

[推过] `--compact` 保留正文，`!B1` 头记录版本、已读位集、剩余计数、动作和相容任务。`unpack` 可离线解码。`remaining` 大于零时，把刚读的页传给 `python3 x/kg think prepare --after /tmp/x36-first > /tmp/x36-next`。不到一页的剩余空间可以先交出完整后继，不能拆环。最小完整块超预算时给出最低字节数。续页会核对原图、已读闭包和逐行内容。完成后在最后一页加 `--adjacent` 可沿明确来源与迁移再走一步。后续仍用 `--after`。输入图变了从第一页开始。

## 把选择问题写成数据

```json
[
 ["term:case","literal",[],"three histories",{"keys":["x"],"rows":[["a",[0],["A","B"]],["b",[0],["B","C"]],["c",[1],["A","C"]]]},null,[]],
 ["term:learn-choice","options",["term:case"],"observed cases",null,"name one winner per row",[]],
 ["term:use-choice","lookup",["term:learn-choice"],"observed cases",{"x":0},"apply outside the table",[]]
]
```

存为数组文件后用 `python3 x/kg think run term:use-choice --program 文件`。三行两两相容，三者交空。观察 x=0 可以取 B。`options` 可用 `{"allow":["x"]}` 限定列。`lookup` 只返回读数齐备的规则，未见的格子返回空候选。`cues` 面向出现过的正观测，`options` 面向预先给定的整张多值表。两者都保留使压缩失败的具体输入。极小集数目本身可能呈指数增长。程序对单次正观测限 32 项，对击中集和交叠并集设显式上限。

|下一动作|执行项|
|---|---|
|恢复冻结时的 X35 任务|`term:recover-task`|
|找出四个可见信号无法选出最佳读法的两条历史|`term:reader-keys`|
|比较完全知道布局和只给先验一位|`term:collision-keys`、`term:low-priority`、`term:other-priority`|
|取规范重数观测的全部极小集|`term:key15869`、`term:key16381`|
|重算六位反例，反向交换选择位的价格|`term:reprice`、`term:borrow`、`term:reverse-price`|
|直接问第一个节省实例的下一地址|`term:query`|

以上均可加前缀 `python3 x/kg think run`。`schedule / profile` 的 `rates` 为 `[分子,分母,单次价]` 或逐位 `[位名,分子,分母,单次价]` 数组，表示位取一的独立概率和正整数价格。`combine` 接受 `{"selectors":[[3,4,1],[1,4,1]]}`，要求两个新地址、共享地址价格一致且满足双价界。`advance` 只读实际支付的转录。

## 取舍

[数值] 等字节下完整读取更多，盲猜动作却降低首次召回。因此保留显式操作入口，停用盲猜加权。在原始地址里改进的是给定公开信息后的执行次序。改变问题次序不改变任何输入上的配对结论。下一次全局取舍要另看得到的新信息、被排掉的解释、被迫改变的决定。选择记录见 [三个实验](../../experiments/X36/RESULTS.md)。
