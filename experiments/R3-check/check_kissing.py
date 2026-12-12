"""Verify atlas #122 from the published coordinates. No notebook code is executed."""

import ast
from itertools import combinations
import json
from pathlib import Path
import sys
from urllib.request import urlopen


URL = ("https://raw.githubusercontent.com/google-deepmind/alphaevolve_results/"
       "4226acbf237ff9ad10ba7673a2af127a2d8a5971/mathematical_results.ipynb")


def main():
    if len(sys.argv) > 1:
        notebook = json.loads(Path(sys.argv[1]).read_bytes())
    else:
        with urlopen(URL, timeout=30) as response:
            notebook = json.load(response)
    cells = ["".join(c["source"]) for c in notebook["cells"] if c["cell_type"] == "code"]
    cell, = [s for s in cells if "sphere_centers = np.array([" in s]
    data, = [n for n in ast.parse(cell).body if isinstance(n, ast.Assign)
             and isinstance(n.targets[0], ast.Name) and n.targets[0].id == "sphere_centers"]
    points = ast.literal_eval(data.value.args[0])
    assert len(points) == 593
    assert all(len(p) == 11 and all(type(x) is int for x in p) for p in points)
    norms = [sum(x*x for x in p) for p in points]
    dist = min(sum((x-y)**2 for x, y in zip(p,q)) for p, q in combinations(points,2))
    assert 0 < min(norms) <= max(norms) < dist
    print("593 points, dimension 11; max squared norm =", max(norms))
    print("min squared distance =", dist)


if __name__ == "__main__":
    main()
