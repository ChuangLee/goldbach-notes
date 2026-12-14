"""Offline replay of the IL/KG handoff. Use unittest discover -s x/il."""
import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

import il
from focus import focus


def row(s, name="trial.il", n=1):
    return dict(il.parse(s), file=name, n=n)


class Transfer(unittest.TestCase):
    def test_boot_whole_rows(self):
        header = "# live\n"
        archive = "> " + "旧"*100 + "\n"
        live = "# due\n关键行\n# open bets\n" + "长"*100 + "\n"
        short = il.boot_view(header, archive, live, 100)
        self.assertLessEqual(len(short.encode()), 100)
        self.assertIn("boot -k 12", short)
        self.assertTrue(short.endswith("# due\n关键行\n# open bets\n"))
        full = header + archive + live
        for limit in (None, len(full.encode())):
            self.assertEqual(il.boot_view(header, archive, live, limit), full)

    def test_order_independent_settlement(self):
        bet = row("?7 G15 :: root", "z.il")
        answer = row("> G15 :: root | why:old | was:" + bet["id"], "a.il")
        for rows in ([bet, answer], [answer, bet]):
            g = il.graph(rows)
            self.assertEqual(len(g["nodes"]), 2)
            src, _, dst = next(e for e in g["edges"] if e[1] == "settles")
            self.assertIs(g["nodes"][src], answer)
            self.assertIs(g["nodes"][dst], bet)
            self.assertIs(il.settle(rows)[1][bet["id"]], answer)

    def test_cross_file_and_via(self):
        var = row("> $H := clock | why:seed", "M47.il")
        other = row("> $H := new | why:other", "M48.il")
        act = row("+8 forget(M47.$H)", "M48.il", 2)
        move = row("+7 X14 ~> new | via:" + act["id"], "new.il")
        rows = [var, other, act, move]
        g = il.graph(rows)
        self.assertIn(["il:"+act["id"], "defined_by", "il:"+var["id"]], g["edges"])
        self.assertNotIn(["il:"+act["id"], "defined_by", "il:"+other["id"]], g["edges"])
        self.assertFalse(il.settle(rows)[1])
        view = focus(g, ["pair"], il.ROOT)
        self.assertEqual(view["task"]["target"], "X14")
        self.assertEqual(view["context"][act["id"]]["g"], "+")

    def test_r12_handoff(self):
        g = il.graph(list(il.lines([il.D/f for f in ("bets.il", "M47.il")])))
        view = focus(g, ["M46", "world_R_14"], il.ROOT, 1)
        hit = view["evidence"][0]
        bracket = json.loads((il.ROOT/hit["src"]).read_text())["readings"]["world_R_14"]["bracket"]
        self.assertIn(json.dumps(bracket, separators=(",", ":")), hit["claim"])
        self.assertEqual(view["context"]["ffdc75"]["claim"], "$worldR = world_R_14")

    def test_same_event_keeps_distinct_actions(self):
        g = il.graph([row("+7 read A | ev:174"), row("+5 read B | ev:174", n=2)])
        view = focus(g, ["bus:174"], il.ROOT)
        self.assertEqual(len(view["same_event"]["174"]), 2)
        self.assertFalse(focus(g, ["bus:17"], il.ROOT)["next"])

    def test_explicit_score(self):
        bet = row("?7 G15 :: root")
        verdict = "> G15 :: root | why:test | was:" + bet["id"]
        for label, score in [("", None), ("mixed", None), ("skip", None),
                             ("hit", .0625), ("miss", .5625)]:
            suffix = " | outcome:" + label if label else ""
            result = row(verdict + suffix, n=2)
            with patch.object(il, "lines", return_value=[bet, result]), redirect_stdout(io.StringIO()) as buf:
                il.main(["score", "--explicit"])
            self.assertEqual(json.loads(buf.getvalue())["brier"], score)

    def test_reject_bad_links_without_writing(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"bad.il"
            for claim in ("+8 jump | via:UNKNOWN", "> A => B | why:test | outcome:hit",
                          "+8 jump | was:74b248 | outcome:hit", "+8 one\n+8 two"):
                with self.assertRaises(SystemExit), redirect_stdout(io.StringIO()):
                    il.main(["add", str(path), claim])
                self.assertFalse(path.exists())


if __name__ == "__main__":
    unittest.main()
