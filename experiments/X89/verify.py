"""Verify the frozen research inputs. Additional files do not invalidate the snapshot."""
from pathlib import Path
import hashlib,json
here=Path(__file__).resolve().parent
root=here.parents[1]
checks=json.loads((here/'manifest.json').read_text())
for name,expected in checks.items():
    path=root/name
    if hashlib.sha256(path.read_bytes()).hexdigest()!=expected:
        raise SystemExit('digest mismatch: '+name)
for rec in json.loads((here/'checkpoint.json').read_text())['directions']:
    for name in rec['entry']:
        if name not in checks: raise SystemExit('missing entry: '+name)
print('OK',len(checks),'files in',len({Path(k).parts[1] for k in checks}),'directions')
