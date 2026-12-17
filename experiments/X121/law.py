"""Read a finite family of admission rules and check either type of witness.

    python3 -B experiments/X121/law.py
    echo '{"rules":[[[2],[]],[[],[1]]],"tau":[3,8],"k":2,"mix":{"1":8,"2":7}}' | python3 -B experiments/X121/law.py -

Each entry is [allowed small-prime masks, allowed large-prime masks].
A listed mask means that all its bits must be missing at that prime.
Both lists use OR. A point with no missing bit cannot authorize a product.
The default uses predeclared witnesses, not a solver. Bounds on log use
the positive atanh series. A sign too close to decide stays undecided.
"""
from fractions import Fraction as Q
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent


def gains(a, b, k):
    if not all(type(c) is int for c in (a, b, k)) or not (0 < 2*a < b < 3*a and k >= 1):
        raise ValueError("use tau=a/b in (1/3,1/2), k positive integer")
    z = Q(b-2*a, b)
    n = 24
    log_lower = sum(2*z**(2*i+1)/(2*i+1) for i in range(n))
    radius = 2*z**(2*n+1)/((2*n+1)*(1-z*z))
    small = log_lower + sum((Q(b,a)**j-2**j)/j for j in range(1,k))
    large = log_lower + sum((2**j-Q(b,b-a)**j)/j for j in range(1,k))
    return small, large, radius


def allows(mask, choices):
    return int(any(mask & c == c for c in choices))


def matrix(rules):
    d = len(rules)
    if not 0 < d <= 12:
        raise ValueError("finite demonstration uses 1..12 tables")
    if any(len(row) != 2 or any(type(c) is not int or not 0 < c < 2**d
                               for item in row for c in item) for row in rules):
        raise ValueError("two lists per row; nonempty masks must use known bits")
    return {s: [(int(s >> i & 1), allows(s, left), allows(s, right))
                for i, (left,right) in enumerate(rules)] for s in range(1, 2**d)}


def render(q):
    return round(float(q), 10)


def exam(request):
    a, b = request["tau"]
    k, rules = request["k"], request["rules"]
    lo, hi, rad = gains(a, b, k)
    columns = matrix(rules)
    d = len(rules)
    out = dict(k=k,tau=[a,b],gains=[render(lo),render(hi)],columns=columns)
    if "price" in request and "mix" in request:
        raise ValueError("pass only one witness")
    if "price" in request:
        w = list(map(Q, request["price"]))
        if len(w)!=d or min(w)<=0:
            raise ValueError("one positive price per row")
        def value(col, err):
            return sum(x*(cost-(lo+err)*l-(hi+err)*h) for x,(cost,l,h) in zip(w,col))
        gaps = {s:value(col,rad) for s,col in columns.items()}
        fails = [s for s,col in columns.items() if value(col,0)<=0]
        verdict = "contracts" if min(gaps.values())>0 else ("bad-price" if fails else "undecided")
        out.update(price=request["price"],result=verdict,
                   cost_minus_output={s:render(g) for s,g in gaps.items()},fails=fails)
    if "mix" in request:
        mix = {int(s):Q(v) for s,v in request["mix"].items()}
        if not mix or min(mix.values())<0 or not max(mix.values()) or set(mix)-set(columns):
            raise ValueError("nonzero nonnegative mix on known masks required")
        def value(i,err):
            return sum(x*((lo+err)*columns[s][i][1]+(hi+err)*columns[s][i][2]-columns[s][i][0])
                       for s,x in mix.items())
        margins=[value(i,0) for i in range(d)]
        active=[i for i in range(d) if any(mix[s] and s>>i&1 for s in mix)]
        fails=[i for i in range(d) if value(i,rad)<0]
        verdict = ("can-replace" if k>1 else "noncontracting-k1") if min(margins)>=0 else (
            "bad-mix" if fails else "undecided")
        out.update(mix=request["mix"],result=verdict,active=active,
                   output_minus_cost=list(map(render,margins)),fails=fails)
    return out


def suite(plan):
    cards=[]
    for name,a,b,k,mode,v in plan["cards"]:
        card=exam(dict(rules=plan["rules"][name],tau=[a,b],k=k,**{mode:v}))
        cards.append(dict(name=name, **card))
    # Keep the failed small integer proposal and check a different ratio.
    if any(c["name"]=="three" and c["result"]=="bad-price" and c["tau"]==[3,8]
           and c["k"]==2 for c in cards):
        retry=exam(dict(tau=[3,8],rules=plan["rules"]["three"],k=2,price=[101,120,110]))
        cards.append(dict(name="three-repair", **retry))
    return cards


if __name__ == "__main__":
    if sys.argv[1:]:
        data = exam(json.load(sys.stdin if sys.argv[1]=="-" else open(sys.argv[1])))
    else:
        data = suite(json.loads((HERE/"plan.json").read_text()))
    print(json.dumps(data, ensure_ascii=False, separators=(",",":")))
