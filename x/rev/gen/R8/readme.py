# x/rev/gen/R8/readme.py -- x/rev/README.json: reproduction entry (command per product) + sha256 of every frozen product.
# RUN (last step of spec.json build): tools/run-limited.sh -m 1 python3 x/rev/gen/R8/readme.py
import json, os, hashlib
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.normpath(os.path.join(H, "..", "..")); spec = json.load(open(os.path.join(R, "spec.json")))
RL = "tools/run-limited.sh -m 1 python3 "
P = [("tree.jsonl", RL + "x/rev/build.py 8"), ("cuts.jsonl", RL + "x/rev/build.py 8 (rounds 1-7 rows kept from earlier builds)"), ("summary.json", RL + "x/rev/build.py 8"),
     ("laws.jsonl", RL + "x/rev/gen/R7/alg.py && " + RL + "x/rev/gen/R8/final.py"), ("final.json", RL + "x/rev/gen/R8/final.py"), ("kill.json", RL + "x/rev/gen/R8/final.py"), ("worlds.json", RL + "x/rev/gen/R8/final.py"),
     ("meta.json", "static (round 8)"), ("plan.json", "static"), ("spec.json", "static"),
     ("gen/R3/table.json", RL + "x/rev/gen/R3/table.py"), ("gen/R4/table.json", RL + "x/rev/gen/R4/table.py"), ("gen/R5/table.json", RL + "x/rev/gen/R5/table.py"), ("gen/R6/table.json", RL + "x/rev/gen/R6/table.py"),
     ("gen/R7/table.json", RL + "x/rev/gen/R7/table.py"), ("gen/R7/alg.json", RL + "x/rev/gen/R7/alg.py"), ("gen/R8/target.json", RL + "x/rev/gen/R8/target.py"), ("gen/R8/t1var.json", RL + "x/rev/gen/R8/t1var.py"),
     ("gen/R8/olgrade.jsonl", "tools/run-limited.sh -m 2 python3 x/rev/gen/R8/olgrade.py 16384 0.1,0.03,0.3 ; -m 3 ... 65536 0.1 (appends)"), ("pred/worlds.json", "tools/run-limited.sh -m 2 python3 x/rev/pred/lib.py all 65536 262144"),
     ("pred/scan-real.json", "tools/run-limited.sh -m 2 python3 x/rev/pred/scan.py")]
def sha(p):
    h = hashlib.sha256(); h.update(open(p, "rb").read()); return h.hexdigest()
out = dict(round=8, cwd="repo root", build=spec["build"], products={}, world_programs={}, raw_rows={})
for f, cmd in P:
    p = os.path.join(R, f)
    if os.path.exists(p): out["products"]["x/rev/" + f] = dict(cmd=cmd, sha256=sha(p), bytes=os.path.getsize(p))
W = os.path.join(R, "pred", "worlds")
for f in sorted(os.listdir(W)):
    if f.endswith(".json") or f.endswith(".py"): out["world_programs"]["x/rev/pred/worlds/" + f] = sha(os.path.join(W, f))
out["world_cmd"] = "led_*, cheap_*: tools/run-limited.sh -m 3 python3 x/rev/gen/R6/kill.py N eps enum,cheap ; cell_*: x/rev/gen/R4/wall.py ; loader x/rev/pred/worlds/led.py"
for d in sorted(os.listdir(os.path.join(R, "gen"))):
    for f in sorted(os.listdir(os.path.join(R, "gen", d))):
        if f.endswith(".jsonl") and f != "nodes.jsonl": out["raw_rows"]["x/rev/gen/%s/%s" % (d, f)] = sha(os.path.join(R, "gen", d, f))
out["raw_note"] = "raw LP rows are inputs of the table.py aggregators; each file's generating line is the RUN header of the script of the same stem; rows produced on [B] carry the bus job id in x/bus.jsonl"
out["verify"] = "python3 -c \"import json,hashlib;R=json.load(open('x/rev/README.json'));bad=[k for g in ('products',) for k,v in R[g].items() if k!='x/rev/README.json' and hashlib.sha256(open(k,'rb').read()).hexdigest()!=v['sha256']];print(bad or 'ok')\""
json.dump(out, open(os.path.join(R, "README.json"), "w"), ensure_ascii=False, indent=0); print(len(out["products"]), len(out["world_programs"]), len(out["raw_rows"]))
