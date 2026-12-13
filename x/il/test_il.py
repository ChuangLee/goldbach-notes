"""python3 x/il/test_il.py"""
import json, subprocess, sys, pathlib, unittest
D = pathlib.Path(__file__).resolve().parent
def run(*a): return subprocess.run([sys.executable, str(D / "il.py"), *a], capture_output=True, text=True)
class T(unittest.TestCase):
    def test_all_files_clean(self): self.assertEqual(run("check").returncode, 0)
    def test_score(self):
        s = json.loads(run("score").stdout); self.assertGreaterEqual(s["settled"], 6); self.assertLess(s["brier"], 0.25)
    def test_no_clash(self): self.assertEqual(json.loads(run("clash").stdout), [])
    def test_boot_small(self): self.assertLess(len(run("boot").stdout.encode()), 6000)
    def test_spec_json(self): json.loads((D / "spec.json").read_text(encoding="utf-8"))
    def test_add_rejects(self):
        r = run("add", "x/il/state.il", "~ no source here = 1"); self.assertEqual(r.returncode, 1); self.assertIn("rejected", r.stdout)
        r = run("add", "x/il/state.il", "x a => b | by:w | was:PLACEHOLDER"); self.assertEqual(r.returncode, 1)
    def test_holes_line(self): self.assertTrue(run("holes").stdout.startswith("# holes"))
    def test_graph(self):
        g = json.loads(run("graph").stdout); self.assertTrue(any(e[1] == "settles" for e in g["edges"]))
if __name__ == "__main__": unittest.main()
