"""Replay from the fixed inputs. No files are regenerated in the checkout."""
from pathlib import Path
import json,subprocess,sys
from hashlib import sha256

HERE=Path(__file__).resolve().parent
CHECKS=[
    ("history","history"),("routes","deck"),("cross","cross"),
    ("origin","origin"),("windows","windows"),("address","atlas"),("face","faces"),
    ("x48","project"),("law","laws"),("integer","integers"),("reopen","again"),
    ("joint","joint"),("reroute","spread"),("usage","usage"),("fixed","fixed"),
    ("switch","switch"),("hull","hull")]


def run():
    if sys.version_info<(3,10):
        raise SystemExit('use Python 3.10 or later')
    for code,out in CHECKS:
        expected=(HERE/(out+".json")).read_bytes()
        raw=subprocess.check_output([sys.executable,"-B",str(HERE/(code+".py"))],cwd=HERE.parents[1])
        assert json.loads(raw)==json.loads(expected), out
        print(out,sha256(expected).hexdigest()[:16],flush=True)
    print(len(CHECKS),"records replayed")


if __name__=="__main__":
    run()
