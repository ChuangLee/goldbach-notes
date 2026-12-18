"""Replay writing, withdrawal, and a one-call interrogation. All times in unforced turns."""
import json
from pathlib import Path

from pond import label, sim

A, B, Z = ["A"] * 32, ["B"] * 32, [""] * 32
cases = {
    "silent": Z + Z, "A": A + Z, "B": B + Z,
    "AB": A + B, "BA": B + A, "interleaved": ["A", "B"] * 32,
    "together": ["AB"] * 32 + Z, "gap512": A + Z * 16 + B,
    "A64": A + A, "B64": B + B,
}
tests = {
    "write": {}, "other_bank_first": {"lag": [.69, .78]},
    "equal_latency": {"lag": [.74, .74]}, "nondirectional": {"leak": 1},
    "leak_30%": {"leak": .3}, "leak_40%": {"leak": .4},
    "jitter": {"jit": .02}, "detune": {"slow": .001},
    "transfer": {"lag": [.771, .698], "jit": .007, "leak": .08},
}
data = {"unit": "turn", "phase_order": ["A_left","B_left","A_right","B_right","C"],
        "words": {name: [s or "." for s in w] for name, w in cases.items()},
        "sweep": {}, "probe": {}}
for name, kw in tests.items():
    rows = {}
    for key, w in cases.items():
        x = sim(w, tail=180, **kw)
        rows[key] = [label(x), x]
    data["sweep"][name] = {"parameters": kw, "after_180": rows}
    print(name, *(r[0] for r in rows.values()))

for key in ["A", "B", "AB", "BA"]:
    x = sim(cases[key], tail=1500)
    result = {"initial": x, "state": label(x)}
    for name, params in [("mute", {"gain": [0,0]}), ("equal", {"lag": [.74,.74]}),
                         ("return", {})]:
        y, events = sim(["A"], init=x, output=True, tail=180, **params)
        times = [e[0] for e in events if "C" in e[1]]
        result[name] = {"C": times[:3], "after": label(y), "first_events": events[:12]}
        assert label(y) == label(x)
    data["probe"][key] = result
    print(key, [result[test]["C"][1] for test in ("mute","equal","return")])
assert len({r["return"]["C"][1] for r in data["probe"].values()}) == 4
assert data["probe"]["AB"]["equal"]["C"] == data["probe"]["BA"]["equal"]["C"]
# Stop after n calls and listen to the original central caller.
data["coarse"] = {}
for n in range(1, 13):
    stamps, after, intervals = {}, {}, {}
    for key, r in data["probe"].items():
        y, events = sim(["A"] * n, init=r["initial"], output=True, tail=180)
        stamps[key] = [round(e[0] * 100) for e in events if "C" in e[1]][:36]
        t = [0.] + [e[0] for e in events if "C" in e[1]]
        gaps = [b-a for a, b in zip(t, t[1:])]
        intervals[key] = [min(gaps), max(gaps)]
        if n <= 9:
            assert {round(100*g) for g in gaps} == {100}
        after[key] = label(y)
    first = next((j for j in range(1, 37)
                  if len({tuple(t[:j]) for t in stamps.values()}) == 4), None)
    data["coarse"][n] = {"C_hundredths": stamps, "gaps_min_max": intervals, "first": first, "after": after}
    print("coarse", n, first, *after.values())
assert data["coarse"][1]["first"] == 24 and data["coarse"][2]["first"] == 7
assert data["coarse"][9]["after"] == {"A":"++", "B":"=-", "AB":"=+", "BA":"+-"}
_, events = sim(cases["AB"], output=True, tail=12)
data["AB_events"] = events
Path(__file__).with_name("run.json").write_text(json.dumps(data, separators=(",", ":")) + "\n")
