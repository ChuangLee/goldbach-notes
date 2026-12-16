"""Check the fixed-power margins in VISIBLE and scan the joint count mask."""
from math import log, exp
import json

lo, hi, shift, eps, k = .090, .091, .32, .001, 1000
tol = .005
omega_site = 1-2*tol
omega_joint = .26
alpha2 = 2*(1+2*tol)*log(2)
candidate = .5 - .26*log(2) + 1 - 2*omega_site*log(2)
b6 = 1-6*((1-log(2))/2 + tol*log(2))
margins = {
 "JD_site_choices": 1.41-alpha2,
 "JD_root_weight": b6-.05,
 "JD_joined_edge": -candidate-.05,
 "JD_tilt": .5*(1-exp(-.6))-.6*omega_joint-.06,
 "new_prime": shift-3.41*hi,
 "CRT_classes": .78-2*shift-1.41*hi,
 "CRT_length": 1-.84-.092,
 "CRT_records": .84-.78,
 "H5": lo*.048-shift/k-3*eps,
 "CUT": lo*.025-2*eps,
 "real": shift/2-hi-2*eps,
 "P4": 12-(12+14+1+50)*hi,
 "F_window": .02-12*eps-2*eps,
 "F_main": .04-24*eps-2*eps,
 "F_nonprincipal": 32*shift-7.18-36*eps-2*eps,
 "F_mark": 1-.68-.2,
 "F_damping": round(.25-.19-.06, 12),
 "F_step": .4-.25-.02-.12,
}
assert all(v>=0 for v in margins.values()), margins
rows=[]
for i in range(180,381):
    x = i/1000
    p_edge = (2*omega_site+x)*log(2)-1.5
    p_loss = .5*(1-exp(-.6))-.6*x
    rows.append({"x":x,"edge":p_edge,"loss":p_loss})
ok=[r for r in rows if r["edge"]>.05 and r["loss"]>.06]
assert ok and ok[0]["x"]<=omega_joint<=ok[-1]["x"]
results={
 "assumptions":dict(alpha_lo=lo,alpha_hi=hi,shift=shift,eps=eps,k=k),
 "margins":margins, "threshold_scan":rows,
 "accepted_range": [ok[0]["x"],ok[-1]["x"]],
 "reject_if_old_separate": lo*.00001-2*eps,
 "reject_if_old_shift": .31-3.41*hi,
}
assert results["reject_if_old_separate"] < 0 and results["reject_if_old_shift"] < 0
with open("visible_test.json","w",encoding="utf8") as f:
    json.dump(results,f,ensure_ascii=False,indent=2)
print(json.dumps({k:v for k,v in results.items() if k!="threshold_scan"},indent=2))
