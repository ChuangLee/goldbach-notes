# B X16 · 196 · price a common cover before looking at the missing row
> X14 high-band slot relaxation ^ budget>=slots => single tickets can cover all slots | if:unrestricted singles | via:67776d | src:x/il/workflow.md x/kg/research-cover.md
> X16 := unordered rough pairs a+b=N marked by q dividing a*b for y<q<=sqrt(N) | src:x/kg/research-cover.md | via:65d616 42dd87
> X16 no representation => one owner label per slot | if:complete label universe, odd 3<=a<b | src:x/kg/research-cover.md | via:8c039e
> X16 rev:CVmix : demand > sum of cheapest one-view budgets => G00(N) | if:one common pool, complete labels, certified bounds | src:x/il/cover.py x/kg/research-cover.md | via:660725 | tool:X16-ring
> X16 rev:CVflat => all projection prices fail | if:constant fractional cover exists | src:x/il/cover.py | via:418fda
> X16 rev:CVring := move a label from two neighboring edges to a hole and the opposite chord | src:x/il/cover.py | via:1e256e 418fda | tool:X16-ring
> X16 grow[ring k,t] : min essential lenses = k+1 for k>=5 and any margin floor t>=0 | why:omit i by wedge move, omit v by g move, meet all omissions by charging zeros | src:x/il/cover.py | via:044c21
~ X16 @ring[5,1] = 28 slots, 33 incidences, 9 demanded, 8 available | src:x/il/cover.py | by:python3 x/il/il.py grow ring 5 --floor 1 | via:cc55d3 | tool:X16-ring
> X16 lift[CRT] => reflected pairs realizing the designated labels | if:different slots across completions | src:x/il/cover.py | via:36bfda
x X16 absence of designated labels => prime pair | by:unlisted divisors, e.g. 9+125 avoids 7 and 11 | via:fb071d
> X16 rev:CVsize ^ no representation => E2 > (31/15)*s^2 | if:y=N^(1/3), E2 ordered off-diagonal only | src:x/kg/research-cover.md | via:660725
> X16 rev:CVsize ^ rev:CVoff => G00(N) | if:same full cube-root pool | src:x/rev/gen/X16/check.py x/kg/research-cover.md | via:afd56c | tool:X16-owner
> X16 split bands : choose owner first, then add band occupancy bounds | src:x/rev/gen/X16/check.py | via:0e958d | tool:X16-owner
~ X16 unmarked lower bounds @synthetic = [0 pooled,40 split] | src:x/rev/gen/X16/bounds.json x/rev/gen/X16/check.py | via:f0d66d
+8 X16 X14 ~> price signed shifts d-e and d+e separately at fixed prime q | if:y=N^(1/3), same unordered pool | need:upper bound on weighted two-slot coincidences without individual D_q | via:afd56c f0d66d
+7 X16 replace CRT labels by a complete interval of factors | if:prices beat constant fractional cover | need:unseen factor budget, same slots | via:fb071d 48987d
+6 X16 transfer one missing view to rev:TRF by a mass-preserving edit | if:flat cover blocks prices | need:joint divisibility with both endpoints fixed | via:48987d 044c21
?5 X16 E2/s^2 -> 4(log(2)+1/2)/(1+log(2))^2 | if:full cube-root pool, reflected local correction cancels in second moment | smell:one-sided rough cofactor becomes prime | via:afd56c | dep:arXiv:2306.03347 | src:x/kg/research-cover.md
