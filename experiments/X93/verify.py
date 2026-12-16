#!/usr/bin/env python3
"""Replay exact witnesses and the five upper bounds. Never modifies source data."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PY = [sys.executable, "-B"]
SCALE = 10**12

def command(*argv):
    return subprocess.check_output(list(map(str, argv)), cwd=HERE, text=True)

def lines(raw):
    return [json.loads(row) for row in raw.splitlines() if row.strip()]

def records(name):
    return lines((HERE / (name + ".jsonl")).read_text())

def agree(a, b):
    if type(a) != type(b):
        return False
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(agree(v, b[k]) for k,v in a.items())
    if isinstance(a, list):
        return len(a) == len(b) and all(agree(v,w) for v,w in zip(a,b))
    if isinstance(a, float):
        return math.isclose(a,b,rel_tol=5e-14,abs_tol=1e-15)
    return a == b

def witness(name, output=None):
    got = json.loads(command(*PY, name + ".py"))
    ref = json.loads((HERE / ((output or name) + ".json")).read_text())
    assert agree(got, ref), name
    return got

def build(folder, source):
    target = Path(folder) / Path(source).name
    command(os.environ.get("CXX", "c++"), "-O3", "-std=c++17",
            "-I/opt/homebrew/include", source + ".cpp", "-o", target)
    return target

def costs(folder):
    k = witness("price22")["k22_ceiling_e12"]
    charges = lines(command(build(folder,"price42"),12800))
    assert charges == records("cost42")[-1:]
    p = lines(command(build(folder,"poly93"),24))
    # Architecture-dependent choice of subdivision is permitted.
    assert [r["part"] for r in p] == [0,1,2]
    for a,b in zip(p,records("poly93")):
        for key in ("tol","nodes","depth","cells","simplices","all_simplices"):
            assert a[key] == b[key]
        n = int(a["numerator_2p68"])
        assert 0 < a["upper_e12"] == (n*SCALE+(1<<68)-1)//(1<<68)
    tail = (270*SCALE + 20000**3-1)//20000**3
    q = charges[0]
    spent = k+q["h42a_e12"]+q["h42b_e12"]+q["c43_e12"]+sum(r["upper_e12"] for r in p)+tail
    assert SCALE-spent > 101*10**8
    print(json.dumps(dict(spent_e12=spent,margin_e12=SCALE-spent,
                  same_subdivision=(p==records("poly93")))), flush=True)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--costs",action="store_true",help="only BOUND and POLY")
    parser.add_argument("--full",action="store_true",help="also replay earlier 8192 grids")
    args=parser.parse_args()
    if not __debug__:
        raise SystemExit("use Python assertions")
    with TemporaryDirectory(prefix="gb-x93-") as folder:
        costs(folder)
        if args.costs:
            return
        renames={"check93":"checks","pair_check":"pair_checks","quad_check":"quad_checks"}
        for name in sorted(HERE.glob("*.py")):
            key=name.stem
            if key in ("verify","price22"):
                continue
            if key=="audit_check":
                command(*PY,name)
            elif key in ("triangle","lrank"):
                argv = (31,37,43,49) if key=="lrank" else ()
                assert agree(lines(command(*PY,name,*argv)),records(key)), key
            else:
                witness(key,renames.get(key))
            print("verified",key,flush=True)
        if args.full:
            for key in ("points","pricebounds3"):
                base="polytest/"+key
                assert command(build(folder,base)).split() == (HERE / (base+".txt")).read_text().split(), key
                print("verified", key, flush=True)
            target=Path(folder)/"alternate"
            command(os.environ.get("CXX","c++"),"-O3","-std=c++17","-DX93_ALTERNATE_ANCHOR",
                    "-I/opt/homebrew/include","poly93.cpp","-o",target)
            other=lines(command(target,52))
            assert [r["part"] for r in other]==[0,1,2]
            assert 629826643329+34+sum(r["upper_e12"] for r in other)<SCALE
            print("verified alternate anchor",other==records("polytest/anchor"),flush=True)
            for name in ("box93","factor93","kuzrough","kuz93"):
                target=build(folder,name)
                for row in records(name):
                    cmd=[target,row["grid"]]
                    if "steps" in row:
                        cmd.append(row["steps"])
                    assert json.loads(command(*cmd)) == row,(name,row["grid"])
                print("verified",name,flush=True)

if __name__=="__main__":
    main()
