"""Join an IL action to its evidence and the scope of a KG project. No external calls."""
import json
import re
from collections import defaultdict


def focus(graph, terms, root, limit=5):
    if limit < 1:
        raise ValueError("positive -k required")
    projects = (root / "x/kg/projects.jsonl").read_text(encoding="utf-8").splitlines()
    project = next((p for p in map(json.loads, filter(str.strip, projects))
                    if terms == [p["id"]]), None)
    result = {"query": terms}
    if project:
        result["task"] = {k: project[k] for k in
                          ("id", "world", "target", "question", "success", "stop", "reopen")}
        terms = [project["target"]]

    nodes = graph["nodes"]
    origins = defaultdict(list)
    settled = defaultdict(list)
    for src, rel, dst in graph["edges"]:
        if rel == "settles":
            settled[dst].append(src)
        elif rel in ("inspired_by", "defined_by"):
            origins[src].append(dst)

    def literal(term, text):
        return re.search(r"(?<![a-zA-Z0-9_])" + re.escape(term) + r"(?![a-zA-Z0-9_])", text, re.I)

    def card(key):
        r = nodes[key]
        out = {"id": key[3:], "g": r["g"], "claim": r["claim"],
               "at": r["file"] + "#" + str(r["n"])}
        if r["bet"] is not None:
            out["bet"] = r["bet"]
        out.update(r["kv"])
        if key in settled:
            out["settled_by"] = [s[3:] for s in settled[key]]
        return out

    matches, events = [], defaultdict(list)
    for key, row in nodes.items():
        meta = row["kv"]
        if key in settled and row["g"] in "?+":
            continue
        own = " ".join([key, row["claim"], meta.get("if", ""), meta.get("by", ""),
                        "bus:" + meta.get("ev", ""), *("tool:" + t for t in meta.get("tool","").split())])
        expanded = " ".join([own] + [nodes[x]["claim"] for x in origins[key] if x in nodes])
        if not all(literal(t, expanded) for t in terms):
            continue
        if row["g"] == "+" and meta.get("ev"):
            events[meta["ev"]].append(key[3:])
        # Keep direct readings and unresolved moves. Never promote a via edge to a proof.
        matches.append((key, all(literal(t, own) for t in terms)))
    matches.sort(key=lambda m: (nodes[m[0]]["g"] != "~",
                                not nodes[m[0]]["kv"].get("src"),
                                not nodes[m[0]]["kv"].get("N"), not m[1], m[0]))
    nexts = [k for k, _ in matches if nodes[k]["g"] in "?+"]
    nexts.sort(key=lambda k: ("scale" in nodes[k]["kv"], nodes[k]["g"] != "+",
                              -(nodes[k]["bet"] if nodes[k]["bet"] is not None else 5)))
    evidence = [k for k, _ in matches if nodes[k]["g"] not in "?+"]
    selected = nexts[:limit] + evidence[:limit]
    result["next"] = [card(k) for k in nexts[:limit]]
    result["evidence"] = [card(k) for k in evidence[:limit]]
    result["context"] = {k[3:]: card(k) for i in selected for k in origins[i]
                         if k in nodes and k not in selected}
    result["same_event"] = {e: ids for e, ids in events.items() if len(ids) > 1}
    return result


def fork(graph, seed):
    """Shortest provenance paths from a seed to open moves, predictions and negative leaves."""
    from collections import deque
    start = seed if seed.startswith("il:") else "il:" + seed
    nodes = graph["nodes"]
    if start not in nodes:
        raise ValueError("unknown IL seed " + seed)
    changes = defaultdict(list)
    settled = set()
    for src, rel, dst in graph["edges"]:
        if rel in ("inspired_by", "settles"):
            changes[dst].append((rel, src))
        if rel == "settles":
            settled.add(dst)
    todo = deque([start])
    paths = {start: []}
    while todo:
        key = todo.popleft()
        for rel, child in sorted(changes[key]):
            if child not in paths:
                paths[child] = paths[key] + [[rel, child[3:]]]
                todo.append(child)
    out = {"seed": start[3:], "reachable": len(paths), "moves": [], "bets": [], "dead": []}
    for key, path in paths.items():
        r = nodes[key]
        group = {"+": "moves", "?": "bets", "x": "dead"}.get(r["g"])
        if not group or key in settled:
            continue
        out[group].append({"id": key[3:], "path": path, "claim": r["claim"],
                           "at": r["file"] + "#" + str(r["n"]), **r["kv"]})
    return out
