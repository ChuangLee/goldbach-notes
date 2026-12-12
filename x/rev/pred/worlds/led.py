# x/rev/pred/worlds/led.py -- loader for the R6 adversarial worlds of the ledger subtree (written by gen/R6/kill.py).
#   led_<N>_<eps>_<i>.json   maximal alive leaf-set i of the LED enumeration: {"kind":"cell"|"pt","holds":[leaf..],"breaks":[leaf..],"cap", "w":{cellkey:weight} | "pt":[[m,weight]..]}
#   cheap_<N>_<eps>_<cut>.json  cheapest counterexample of a ledger cut: the min-cap prime-free world holding the cut minus its cheapest leaf ("drop")
#   selector(name, N, m, isp, mf): weights on the reflected end m=N-p; primes 0; cells not listed 1.  kind "cell" is N-portable (cell.key), kind "pt" is tied to its own N.
import json, os, numpy as np
H = os.path.dirname(os.path.abspath(__file__))
import importlib.util as _iu
_sp = _iu.spec_from_file_location("cellw", os.path.join(H, "cell.py")); cellw = _iu.module_from_spec(_sp); _sp.loader.exec_module(cellw)
def selector(name, N, m, isp, mf):
    T = json.load(open(os.path.join(H, name + ".json")))
    if T["kind"] == "cell": return np.array([0.0 if p else T["w"].get(cellw.key(v, mf, N, T["G"]), 1.0) for v, p in zip(m, isp)])
    assert N == T["N"]; d = dict((int(a), b) for a, b in T["pt"]); return np.array([0.0 if p else d.get(int(v), 1.0) for v, p in zip(m, isp)])
def catalog():
    out = []
    for fn in sorted(os.listdir(H)):
        if fn.endswith(".json") and (fn.startswith("led_") or fn.startswith("cheap_")):
            T = json.load(open(os.path.join(H, fn))); out.append(dict(id=fn[:-5], N=T["N"], eps=T["eps"], kind=T["kind"], cap=T.get("cap"), holds=T.get("holds"), breaks=T.get("breaks"), cut=T.get("cut"), drop=T.get("drop")))
    return out
