"""Replay all X119 outputs from any working directory using the current interpreter."""
import json
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
SCRIPTS=("orientation","test_oracle","loss","joint","menu","matrix","prior/boundary",
         "challenge/replay","use/check","use/menu_audit","buckets")


def run():
    for stem in SCRIPTS:
        src=ROOT/(stem+'.py')
        args=[str(ROOT/'menu.json')] if stem=="use/menu_audit" else []
        out=subprocess.check_output([sys.executable,"-B",str(src),*args],cwd=ROOT)
        json.loads(out)
        path=(ROOT/'window.json') if stem=='use/check' else src.with_suffix('.json')
        if out!=path.read_bytes():
            raise RuntimeError("output changed for "+stem)
        print(stem,"ok")
    prompt=(ROOT/"RESULTS.md").read_text().split("```json\n")[1].split("\n```")[0]
    import orientation
    result=orientation.solve(json.loads(prompt))
    assert json.loads(json.dumps(result,default=str))==json.loads((ROOT/"orientation.json").read_text())[1]
    print("user input example ok")


if __name__=="__main__":
    run()
