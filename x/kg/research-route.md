# M63 · 回溯研究操作与核对实验数值

[数值] 在 `b8f0ea9` 的[操作边快照](../../experiments/M63/history.json)上，有 2449 对不同节点可按方向相达，其中 227 对最短距离超过 16，最长 27。此前指定终点的默认查询在这 227 对上返回空列表。[重放](../../experiments/M63/history.py)逐层扩展对照全部距离，再逐一查较长的节点对。

## 先从目标找来路

```sh
python3 x/kg grow --to fact:M63-words.full
python3 x/kg grow il:3fb93a --to fact:M63-words.full
python3 x/kg grow il:3fb93a --to fact:M59-share.proper --depth 16
python3 x/kg grow il:3fb93a --to fact:M59-share.proper
```

[推过] 只给终点时沿有效操作反查无前驱的起点，按距离排序。若整个祖先集合是没有入边的环，保持空起点列表。给定两端时，用广度优先搜索查完整的可达关系。没有指定终点时仍默认向前展开 16 步。显式深度截断返回 depth_limit 与所需距离，图上无法到达返回 unreachable。

[推过] shortest 计最短路线条数。shared_shortest 给出所有最短路线都经过的中间节点。对满足距离相加等于最短距离的节点，前缀条数乘后缀条数等于经过它的最短路线数。逐步展示一条，保留每一步的 guard、scope 和 locator。长路可能绕过这些节点。参考 [最短路有向无环图](https://www.cs.utexas.edu/~vlr/papers/npr13.pdf#page=3)。只沿 steps 声明的动作，引用、相邻和同现都不产生操作边。勘误退役的判断从两端剔除。

## 再问两个数能否直接比较

```sh
python3 x/kg grow --check-values
python3 x/kg grow --compare fact:M63-cost.old fact:M63-cost.proper
python3 x/kg grow --compare fact:M63-cost.proper fact:M63-cost.strict
python3 x/kg grow --compare fact:M63-cost.strict fact:M63-cost.low
```

[数值] 第一组在相同条件下比较两份具体构造。第二组固定可见目标，改变可选的余数、辅助素数和控制规则。第三组改变可见前缀。只有登记的指标、目标和搜索域逐项相同时才报右减左。两份样本不能互相移植最优性。

[推过] 在调研表的事实中可选填 measure，示例见 [M63-cost](surveys/M63-cost.json)。metric 定义数值的含义和单位，target 写输入、可观察范围与要求，domain 写允许的选择。file 指向仓库内 experiments 下的轮次 JSON，sha256 是完整文件字节摘要，at 依次列出对象键或数组下标，value 是原数值。检查器严格区分整数、布尔值和浮点数。改动文件、被替换的事实、无效路径和符号链接都不能直接沿用旧数值。复核只读文件，不执行实验。约定来源见 [W3C PROV-DM](https://www.w3.org/TR/prov-dm/#component2) 和 [Workflow Run RO-Crate](https://arxiv.org/abs/2312.07852)。文件校验保证来源和数值吻合，域是否列全、证明是否成立分别交给审阅和数学核验器。

[灵感] 下一步把多轮改进串成同一张可比表，按被删改的约束找一对最有价值的互换试验。

[数值] 新例 `python3 x/kg grow --compare fact:M63-boundary.cover fact:M63-boundary.single`。两组末项分别是 44531、71287。后者只看一个 N，还使用费马小定理。输出 `different_target`，保留各自证据，差值留空。
