"""取下一个总线序号：以 x/bus.jsonl 里的最大序号为下限向 hub 取号，避免与未上 hub 的主机撞号。 RUN: python3 x/net/busseq.py"""
import json, subprocess, sys, pathlib
D = pathlib.Path(__file__).resolve().parent; mx = max(json.loads(l)[0] for l in (D.parent / "bus.jsonl").read_text(encoding="utf-8").splitlines() if l.strip())
r = subprocess.run([sys.executable, str(D / "hub.py"), "seq", "bus", str(mx)], capture_output=True, text=True)
try: print(json.loads(r.stdout)["n"])
except Exception: print(mx + 1)
