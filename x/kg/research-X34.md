# 工作记忆、动作与反例

## X34 · 把一次猜想推进用作研究系统的测试

[B] [灵感] 给定一批可执行的后续操作，如果两个研究状态无论如何都返回同一答案，就只存一个工作状态。把操作、答案和对手也当作输入，再次对它们做同样的比较。原始证据始终可按地址取回。增加一种操作、改变目标或允许一次撤回，都可能使一个旧类分裂。

[推过] 本轮采用四个互相独立的成本。指定输出需要多少状态位，选择下一步要多少回答位，实际访问多少原始地址，生成和执行策略消耗多少 CPU 时间。上下文另计实际词元和命中。这把图中“少量规律能组合为更高级的规律”转成可逐次推翻的工作假设。能耗尚未用功率计测量。

### 入口

在仓库根运行。长期记录保持 IL、调研表、代码和数据各自的原始地址。操作时用统一项。先读差异，再读整个对象。

```sh
python3 x/kg think
python3 x/kg think idea '同样的物理位置能否在放大以后重复使用' --alias fact:M67-packing.sites --bytes 8192
python3 x/kg think idea 'one sided report basis for three ternary words' --read il:652a76 --like term:inverse
python3 x/kg think pack --tier front
python3 x/kg think read '同一批支撑在所有放大倍数下相同，限制每个地址只能用一次' --work X34
python3 x/kg think search 'once-only peak multiplicity' --peer 'all scales equal' --bytes 5200
python3 x/kg think follow il:652a76 fact:M58-cut.class
python3 x/kg think match term:inverse
python3 x/kg think get term:inverse fact:X34-terms.inverse --raw
python3 x/kg think run term:failure
python3 x/kg think run term:refine
python3 x/kg think run term:isolated
python3 x/kg state term:branch-summary
python3 x/kg pulse future-memory --role opponent
python3 x/kg pulse first-contact --role forward
```

[推过] 先用 `idea`。只给未写入的短句，`--work` 恢复该轮上下文。用 `--peer` 追加早先的句子，`--read` 标已看过的判断。原句单独预测，`--alias` 和 `--like` 留在显式查找。预算含输出末尾的换行。

- `recall`、`reserve` 沿用原来的前五和后五。两列 `fresh` 是 IL 与调研判断的首次引用预测。已读的只给编号。每个正文地址最多出现一次。
- `prior` 按原句、去重别名顺序给出匹配方式、入口、相关判断、阅读卡。只命中部分词时每组先给两个。读证据用 `prior <编号>`。按需补其他别名及外部结论。
- `change` 给出同形位置或矩阵分子的精确换元。仍须对照分母、条件、物理重数。`roles` 另给先例、对手、方法、文献、后继、原文各自的全文首位，`spans` 可传给 `get --raw`。
- `links` 是有方向的纠正和后继，先放旧判断涉及的结算。低位候选的后继跟随该候选读入。`body` 中每个七字段项完整保留，空间不足时计入 `missing`。需要更多时加预算或单读地址。
- `run` 中每行给出项编号、操作和通往它的路径前缀。空前缀表示直接候选。`input` 表示输入，`evidence` 表示依据，`path` 表示预存实验次序。建议与执行分开。第一例从 M67 的重复地址引到 `term:twins`。接着 `term:coarse` 三次都合并，`term:refine` 三次都用放大三倍、限用一次拆开，分别得到 [1,0]、[2,0]、[空,0]。第三对空报告使价格比较失去前提。第二例同时带回 `il:8eae04` 的落空记录与旧逆矩阵。

### 单项读取

- [推过] `read` 从未引用的短句预测首次会用的旧 IL 和研究判断。已读地址另列，`--read il:……` 可重复。对已用判断及精确命中再查明确的纠正、结算和反例。正文放不下的输出缺额。用 `follow` 看全链，检查 `settles` 的实际裁决和 `grow:break` 的作用域。
- [推过] `search` 另查全文、程序定义和图邻域。多种英文和中文别名配合 `prior`、`reuse.py` 和联网。新想法未归档时用 `--work` 恢复该工作的早先记录。附有当前工作的旧文件是续写用的已知前缀。时间回滚实验使用 Git 中的旧输入。
- [推过] `match` 处理已有公式和有限仿射读数，输出等式的变换参数。例子中只从三个字 10、01、00 求逆，命中 M54、M56、M58 的旧矩阵。可复用的是线性算子，新条件和物理可行性另查。详见 [X34-terms](surveys/X34-terms.json)。
- [数值] 角色分开读后再汇合，见 [team.py](../../experiments/X34/team.py)。合并保留分歧。找不到原句时允许提新问题，重遇空报告、漏掉的符号或已证伪的旧推断就更换对象。记录用 `x/il/il.py add`，新判断的 `steps` 写下取自哪一步、所做的变换、不能移除的条件。

### 机器语言

[推过] 每个项是有序数组 `[id,op,inputs,domain,out,rival,evidence]`。输入有顺序，引用另存。现有对象经 [terms.project](terms.py) 映射，保留原文、出现位置与摘要。原生项见 [X34.jsonl](terms/X34.jsonl)，运算表见 [operations.json](operations.json)。程序输出同时留有每个输入、条件、对手、证据、项摘要和结果摘要。脚本只调用登记的操作。读论文、正文或源文件不会执行其中的文字。

```sh
python3 x/kg think run term:site-difference --program - <<'JSON'
[
 ["term:left-only","literal",[],"sites 0..3",[[0,1],[0,2]],null,[]],
 ["term:left-menu","join",["term:left-only"],"sites 0..3",null,null,[]],
 ["term:new-target","literal",[],"sites 0..3",[[0,3]],null,[]],
 ["term:site-difference","recover",["term:left-menu","term:new-target"],"all common insertions",null,"site 3",[]]
]
JSON
```

[推过] `recover` 要么生成每个目标割的并配方，要么给出两种无法靠旧问题区分的状态。把结果直接送进下一项。同一机制还能作用于“问题的集合”。`layer` 从任意多组支持生成保持全部未来差异的最少单调问题。`encode` 为该组问题编状态码，`revise` 给出第一条可分的动作。只要能确切写出支撑、观察和反例，无须先命名一种新的数学对象。

| 输入 | 运行 `python3 x/kg think run` 后的项 | 下一步 |
|---|---|---|
| 当前未完成前提 | `term:root`、`term:levels`、`term:tree-state` | 同一问题的分块计数与集合族决策图相互校验 |
| 当前分支 | `term:branches`、`term:branch-summary`、`term:now` | 分离最少问题种类与读齐即时答案的最少位 |
| 分支工作记忆 | `term:branch-state`、`term:branch-retract` | 比价只追加和一次撤回 |
| 冻结的树 36 | `term:dormant`、`term:opened` | 看两个初态为何要第六次撤回才可分 |
| 三位整数空填 | `term:shapes`、`term:effects`、`term:compare-again` | 交换问题和对象的轴，再求删一不可的区别 |
| 未见的六位反例 | `term:failure` | 恢复两套同读数、不同放大答案的赋值 |
| 四位任意放大 | `term:four-atoms`、`term:all-from-one`、`term:scale-layer` | 加入缺对字对手 `term:isolated` |
| 可用次数、成本 | `term:coarse`、`term:refine`、`term:policies` | 加入只用一次的动作，重新选问。最后一项用 NumPy |
| 单向回复和停读 | `term:send`、`term:stop` | 明确哪些信息是接收方私有 |
| 旧工具重放 | `term:old-answer` | 同一个项解释器调用已登记的 X30 双周期程序 |

[推过] 程序可以只传上一包状态。例中第一个输出是起点，之后每项均用上一个码计算。要跨次读取，取最后一项的 `packet` 作为下一份参数中的同名字段，省去 `start`。代码表的版本和预算一起检查。

```sh
python3 x/kg think run term:walk --program - <<'JSON'
[
 ["term:walk","encode",["term:routes36"],"fixed tree 36",{"single":true,"t":1,"start":[],"ops":[["add","o:MKper"],["erase","o:MKper"]]},"only the root answer",["il:af12db"]]
]
JSON
```

[推过] 真值的工作码指一整类可能的输入。解出的最大代表含有暂时无法区分的附加位。追加或预算内撤回可继续用码。要改变查询字母表、加入新冲突、增加预算或确认某条前提实际来自哪里，回原始记录重编。

[数值] `encode` 的问题组以割生成元、地址顺序和预算核对码表。一次只问两位是否合取，允许任意追加时就能在副本上补一位查另一位。改成分别问两位和它们的或，沿用同一包即可。只留下或、换掉地址、改预算则被拒绝。见 [跨问题续算](test_observer.py)。这只传递档内工作状态，具体证据仍按旧地址查。

### 上下文和地址

[推过] `think pack` 默认把判断、文献所得与缺口、工具、程序、规律和原生项放入同一包。包头给出字段、简写和内部边。槽号只在同一个包内有意义。IL 内容地址在解包时重建，重复文本的不同出处保留不同尾缀。已知否定理由、约束、结算和退役关系能逐字段还原。外部文献全文、完整引用位置、证明细节、步骤正文及所有源代码按原地址展开。

```sh
mkdir -p x/kg/.cache
python3 x/kg think pack > x/kg/.cache/session.txt
python3 x/kg think unpack 0 il:652a76 fact:X34-observer.height < x/kg/.cache/session.txt
python3 x/kg think pack --tier core --bytes 256000
python3 x/kg think audit
```

[推过] 仅词元定价需要安装好 tiktoken 并有 o200k_base 词表的本地 Python。Mac 可用下列环境。解码只用标准库。Linux 数值重放按章程用 `tools/run-limited.sh`。

```sh
PY="$HOME/miniforge3/envs/py312/bin/python3"
"$PY" -B x/kg think pack --tokens 120000 --literal-claims > x/kg/.cache/session.txt
python3 x/kg think unpack term:tree-state < x/kg/.cache/session.txt
"$PY" -B experiments/X34/context.py --tokens
```

| 模式 | 保留内容 |
|---|---|
| `front` | 任务、工具、操作等开工入口 |
| `core` | 主要对象逐项保留地址，摘要末尾的 `~` 标短截 |
| `mind` | 七组判断字段和内部边全留。实际总量超过给定预算就报告错误 |
| `claims`、`decisions` | 逐条原始判断字段。后者另带任务与研究坐标 |
| `atlas`、`all` | 图节点及整个检出目录索引的有界摘要 |

[数值] `--tokens` 先试原文，再试只改非主张字段的词典，最后才尝试允许改写正文的词典。`--literal-claims` 关闭最后一步。词典和头部都付费。代号在本包以外没有含义。精确解析后再做全文检索。解码失败或需要更大预算时保留原项，不自动丢弃尾部记录。见 [词典实测](../../experiments/X34/lexicon.json)。

[推过] `think audit` 对每个图节点、原边、Git 跟踪文件、文本字节区间、可读 Python 定义与可识别矩阵重新取样核对。二进制只登记路径、长度及摘要。未进入 Git 或未被接入的外部材料在此范围外。可核对的是覆盖和已实现的等价变换。任意文献之间的隐含关系仍需提出对应条件并验证。

### 结果和交接

[数值] 研究动作和数学构造见 [实验记录](../../experiments/X34/RESULTS.md)。[首访](surveys/X34-address.json)、[单向读数](surveys/X34-wire.json)、[撤回](surveys/X34-revise.json)、[合成问题](surveys/X34-observer.json)各有独立读过的来源与适用边界。按值追溯用 `python3 x/kg grow --check-values`。

[灵感] 下一轮从 `first-contact` 与 `future-memory` 进入。用已有脚本冻结首访排序和实际开销。第一次短句命中旧反例或同形算子时，先让它生成一个改变决策的见证，再考虑扩大资料量。

### 只交出下一问

[推过] `population` 从极小支持计算可达的联合回答及其权重，默认独立公平位。`order` 也接受明确的 `labels,weights`。`cap` 限制最坏调用数，`direct` 只用原问，`uniform` 给每个可达标签相同权重，`share` 让不同位置复用问题，`summary` 只取成本。`reply` 接收同一份输入，只发下一问。单步跟随时，原目标名由 `order` 字段给出。`any_of` 的外层是或，内层是与。出现 `direct` 时可直接查这一项。

```sh
python3 x/kg pulse question-cost
python3 x/kg state fact:X34-decode.grid
python3 x/kg think run term:paid
python3 x/kg think run term:paid-order
python3 x/kg think run term:branch-cost
python3 x/kg think run term:branch-question
```

[数值] 例中 `term:paid-question` 第一次给出一倍。把一次实际答复送回，不必暴露其他输出。下面的答复一来自该段 `term:paid` 对隐藏安全字集合求出的实测值。若改为零则走反事实的下支。换输入、改策略或改变可实现标签时只在 `book` 相同的情况下沿用旧轨迹。

```sh
python3 x/kg think run term:paid-question | python3 -c '
import json,sys
book=json.load(sys.stdin)["value"]["book"]
p={"options":{"share":True},"book":book,"bits":[1]}
print(json.dumps([["term:continue","reply",["term:paid-pop"],"one bit per scale",p,"changed book",["il:c1c37e"]]]))
' | python3 x/kg think run term:continue --program -
```

[推过] 在 4,096 字节视图内，一组读数必须全取或列全缺项。`question-cost` 中五个实测不共享目标和参数，序列化空的公共字段时完整读数恰超出四个字节。省略空共同项后与旧格式同时可读，目标和参数逐项还原。整包中末尾引用用角色加一组或多组三位槽号，字母行表示千位，`edge_runs` 标出长得像引用的普通字段。`context.py --tokens` 把两类判断首字段的变化计在 `changed_claims`，词典解码后再核全部字段和边。实测结果见 [第八、九节](../../experiments/X34/RESULTS.md#8--压缩以后还原答案) 和 [来源表](surveys/X34-decode.json)。

[数值] `python3 x/kg/reuse.py --audit-all` 另从整个文献库反查。X34 时 729 张卡，720 张在调研表内。其余 9 张早期卡在 `outside_surveys` 中保留到旧路线、工具或工作编号的原始关系。既无调研表也无直连使用处的卡触发报错。旧卡的候选线索、摘要和正文仍按原阅读状态区分。
