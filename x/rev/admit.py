"""Keep forward references between proposals without turning a cycle into support."""
import json
from pathlib import Path


def proposals(paths,imported):
    items = {}
    for path in sorted(map(Path,paths)):
        for line in path.read_text(encoding='utf-8').splitlines():
            if not line.strip():
                continue
            row = json.loads(line)
            if row['id'] not in imported:
                items.setdefault(row['id'],(path.parent.name,row))
    # Keep the original precedence for hand imports and backward references.
    available = set(imported)
    graph = {}
    for name,(_,row) in items.items():
        graph[name] = [x for x in row['parents'] if x in available]
        available.add(name)

    def reaches(a,b):
        todo,seen = [a],set()
        while todo:
            u = todo.pop()
            if u==b:
                return True
            if u not in seen:
                seen.add(u)
                todo.extend(graph.get(u,()))
        return False

    for name,(rd,row) in items.items():
        cycles = []
        for x in row['parents']:
            if x in graph and x not in graph[name]:
                if reaches(x,name):
                    cycles.append(x)
                else:
                    graph[name].append(x)
        record = dict(id=name,round=rd,adv=row.get('adv'),
                      dropped_parents=[x for x in row['parents'] if x not in graph[name]])
        if cycles:
            record['cycle_parents'] = cycles
        yield dict(row,parents=[x for x in row['parents'] if x in graph[name]]),record
