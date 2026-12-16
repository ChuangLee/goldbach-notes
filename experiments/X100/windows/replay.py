"""All finite window experiments. Python >=3.9, and C++17 for the two sieves."""
from pathlib import Path
from subprocess import check_output
import sys
import json
base=Path(__file__).resolve().parent
runs=[('ap',None,'ap'),('lift',None,'lift'),('obstruction',None,'obstruction'),
      ('ap','full','audit'),('lift','full','moments')]
for entry,mode,expected in runs:
    args=[sys.executable,'-B',entry+'.py']
    if mode:args.append(mode)
    doc=json.loads(check_output(args,cwd=base))
    goal=json.loads((base/(expected+'.json')).read_text())
    if doc!=goal:raise AssertionError(expected)
    print(f'OK  {expected}',flush=True)
print('OK  5 checks')
