# x/rev/gen/R4/common.py -- loads LP, leaves from gen/R3/price.py without running its main()
import os
H = os.path.dirname(os.path.abspath(__file__)); _p = os.path.normpath(os.path.join(H, "..", "R3", "price.py"))
_g = {"__file__": _p, "__name__": "price"}; exec(compile(open(_p).read().rsplit("\nmain()", 1)[0], _p, "exec"), _g)
LP = _g["LP"]; leaves = _g["leaves"]; lib = _g["lib"]
