# B M49
> $T := pair of cell-disjoint four-cell exchanges clearing opposite tap changes | src:experiments/M49/fork.py | tool:M49-fork
~ learn($T) @TRF = [price 1, ways 2] | N:16384 | src:experiments/M49/grammar.json | tool:TRF M49-fork
~ count($T) @target = 900 | N:65536 | src:experiments/M49/run.json
> $V := [M46 move minus unit, M47 silent change, M48 C-A] | src:experiments/M49/experiment.py
> net(S) := agree after pooling signed changes within each cell | src:experiments/M49/fork.py
> common(S) := agree on one physical row per cell before pooling | src:experiments/M49/fork.py
~ $W := sole hit of $T across subsets of $V | src:experiments/M49/switch.json | was:1bdfb2
~ net(46,48) ^ common(47,48) = 1 | src:experiments/M49/run.json | tool:M49-fork
~ common(46,48) = net(47,48) = 0 | src:experiments/M49/run.json
~ open($W) = [149,198] | src:experiments/M49/switch.json
~ reply($W) = [106,57] | src:experiments/M49/replay.sh
~ pivot($W) = 2793 | src:experiments/M49/run.json
~ swap[46](41307,53949) => common(46,47,48) = 549780 lifts | src:experiments/M49/run.json | tool:M49-fork
+8 forget[row alignment]($V) >> infer alignment from possible replies
