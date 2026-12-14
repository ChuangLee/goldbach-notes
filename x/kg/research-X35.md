# 在共用前提上组合问题

## X35 · 选择目标的代价

[B] [灵感] 用 [X34](research-X34.md) 的输出字母作下一层程序的输入。每前进一步都问一次，当前要完成的子问题是否还容得下代价最低的下一步？如果所有子问题都容不下，要付出几次未完成就换目标的动作？用[开工返回](../../experiments/X35/entry.json)和[冻结方案](../../experiments/X35/plan.json)保留选题时实际读过的记录与三个角色的冲突。

## 直接执行

[推过] 先写出目标答复和可改变它的最小前提集合。正反两路用同一物理位，读过一次的值留在缓存。把自己准备先做完的目标也作为待检验的变量。若最优首位全部被该目标排除，求第一个必须切换的位置。新问法也按实际用过的前提计费。

```sh
python3 x/kg state interrupt
python3 x/kg think run term:first-site
python3 x/kg think run term:physical
python3 x/kg think run term:break6joint
python3 x/kg think run term:break6
python3 x/kg think run term:break7
python3 x/kg think run term:head-exception
python3 x/kg think run term:hierarchy
```

[推过] [项表](terms/X35.jsonl) 在 [X34 的七字段表示](research-X34.md) 内增加五个运算，登记表在 [operations.json](operations.json)，实现见 [schedule.py](schedule.py)。

|运算|输入|输出与用途|
|---|---|---|
|`advance`|公开布局、按序支付的地址和值|只给下一个应查地址或最终三个答案|
|`schedule`|按题名排列的最小正支撑，额外问题可以原题名为参数|自由、原题、扩展、固定序的总读数，最坏中断数，免中断最小菜单|
|`select`|两个同题名的模型、两个未出现的选择位|00 全零，10 左，01 右，11 全一。生成新的支撑族|
|`profile`|所有单题均非恒定，公平独立原子，允许共享|均价有理数，开工已承接每道题时的中断数，复制首位时可改善哪些项|
|`combine`|两份同题名同菜单摘要，默认两位新选择器|直接合成 `select` 的摘要。可继续做 `combine`|

```sh
python3 x/kg think run term:which --program - <<'JSON'
[
 ["term:input","literal",[],"shared prerequisites",{"a":[[0,3],[2],[3,4]],"b":[[0,3,4],[1]]},null,[]],
 ["term:which","schedule",["term:input"],"fair bits",{"at":[1],"order":["a","b"],"extra":{"both":[["a","b"]]}},"start b",[]]
]
JSON
```

[数值] 先做 a 为 108，先做 b 为 104。`mass` 为 32。以上的底位是研究系统的试验输入。实际命题能否用已读信息决定，需要单独给出支撑和动作。

## 可继续用的结果

[推过] 把“下一步从哪一问开始”压成一个整数向量，最小值给出最少中断，取到最小值的题给出全部可选开局。两位选择器下，均价变成两加两侧均价和的四分之一，受托中断数逐项目取大。条件与例外直接写在 [推导](../../experiments/X35/RESULTS.md) 和 `term:head-exception`。单点例外只需保存到第一次合成。若只要中断代价，可继续把已组合节点任意分组，每一题只留一个达到最大值的来源。

[数值] 在 14,093 个树 36 的前提限制上，三种问题分开。原始问题全能做完再切换。交换两题后与原问题组合，有 170 个必须中断。加入且或后这 170 个又能做完。`term:break6` 是两问即使加入且或仍须中断的最小输入之一。`term:break7` 同时保留四个联合答案。

[数值] 实际算术地址下，合成问法的优势被底层读取抹平。公开信息、付费时机、精确计数、控制和调研见 [结果](../../experiments/X35/RESULTS.md)、[前例](surveys/X35-interrupt.json)。复现 `sh experiments/X35/replay.sh`。

[推过] 上下文编码继续区分字面判断和可逆附属字段。`think pack --tier mind --tokens 120000 --literal-claims` 先查原有字典，装不下再开放重复的两词元片段，必要时从每段头恢复段内 IL 的连续位置。主张、条件、引用、反例及每次重复出现的后缀由 `think unpack` 核对恢复。引文、整篇原文和原始程序仍由地址读取。
