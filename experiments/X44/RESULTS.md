# X44　自由选模数和固定读数

[研究笔记](../../x/kg/research-X44.md) · [选题与预期](plan.json) · [精确计数](results.json) · [独立重建](checks.json) · [前例检索对照](retrieval.json)

## 复核数值

在仓库根运行。Python 需要 NumPy，编译器需要 C++17。二进制读写在同一台机器上完成。程序只向标准输出写结果。

```sh
d=$(mktemp -d)
c++ -std=c++17 -O3 experiments/X44/count.cpp -o "$d/count"
python3 -B experiments/X44/signs.py > "$d/signs.json"
cmp "$d/signs.json" experiments/X44/signs.json
python3 -B experiments/X44/read.py "$d/count" > "$d/results.json"
cmp "$d/results.json" experiments/X44/results.json
python3 -B experiments/X44/check.py > "$d/checks.json"
cmp "$d/checks.json" experiments/X44/checks.json
```

[数值] 同 X41 的筛余地址、素模数顺序、取核顺序。旧七段逐段核对基向量。新两段合计 393216 个偶数。第一交叉项的最小整数系数为 265、509。七列交叉项在模二下共漏一个 536232。

`read.py` 以奇数地址 2i+1 存第 i 位。和 N 的卷积下标为 N/2−1。每列长 B/2，补到 B 后无循环折返。每项小于 998244353。移除标记、单列、奇偶碰撞与删去同一目标全部表示的对照见 `controls`。每段的 `observed` 是看素性之前的读数，`audit` 用真实素数表作检查和置换。若改用不同 NumPy 版本，置换摘要单独核对。

`check.py` 以试除和独立消元重建全核。用整数移位取并覆盖全部和，四个目标则直接取反射交集、数位、求秩。真素性最后揭开。列号从 1 计。第一列与自己在整数上卷积漏三个目标，第一列与第二列全过。第一组交叉覆盖不要求所有素数都被标记。

## 回放图谱

在完整 Git 仓库内运行。每次从历史提交导出临时目录，只使用各自版本的查询程序。中文和英文对照都以 a64be9e 为底，仅加一条书目和一项定理，挂在 X25，省去 X41 应用、映射和新操作边。两种对照分别运行。

```sh
d=$(mktemp -d)
for v in 08d3b40 6cf4450 a64be9e 154849e afaab77
do
  mkdir "$d/$v"
  git archive "$v" | tar -x -C "$d/$v"
  (cd "$d/$v" && python3 -B x/kg build >/dev/null)
  python3 -B experiments/X44/trace.py "$d/$v" > "$d/$v.json"
done
python3 -B experiments/X44/isolate.py > "$d/zh.json"
python3 -B experiments/X44/isolate.py --english > "$d/en.json"
python3 -B x/kg build >/dev/null
python3 -B experiments/X44/trace.py . > "$d/current.json"
python3 -B x/kg grow fact:X41-words.quotient --to fact:X44-audit.encode
```

`hits` 保留默认 `prior` 的原始命中。`selected` 给出 X41 和 X44 相关结论在 `think idea` 正文数组里的位置，从 1 计。正文由多路材料交错组成，位置不代表概率。空字典只说明这批编号没有出现在正文。只在旧图补入一条已知定理的对照，检验能否将其带入上下文。模型是否会在未知作者名和结论时主动找到文献仍需另测。后续图谱增长会改变当前结果。
