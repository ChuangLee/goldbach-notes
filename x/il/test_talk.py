import unittest
import il


class Talk(unittest.TestCase):
    def setUp(self):
        q = il.parse("?7 A => B")
        a = il.parse("> A => C | re:%s | by:B | verdict:refine | why:limit" % q["id"])
        b = il.parse("+8 test it | re:%s | by:A | verdict:contest" % a["id"])
        self.rows = [dict(r,file=f+".il",n=1) for r,f in zip([q,a,b],["one","two","three"])]
        self.rows.append(dict(il.parse("+9 unrelated"),file="three.il",n=2))
        self.ids,done = il.settle(self.rows)
        self.assertFalse(done)

    def test_bidirectional(self):
        for r in self.rows[:3]:
            self.assertEqual(il.talk(self.rows,r["id"]),self.rows[:3])
        self.assertEqual(il.talk(self.rows),self.rows[:3])
        self.assertEqual([e[1] for e in il.graph(self.rows)["edges"]],["replies_to"]*2)
        with self.assertRaises(ValueError):
            il.talk(self.rows,"missing")

    def test_valid(self):
        target = self.rows[0]["id"]
        def errors(s):
            return il.check(None,set(),self.ids,candidate=s)[1]
        suffix = " | re:%s | by:A | verdict:agree" % target
        self.assertFalse(errors("+6 idea"+suffix))
        for t in ["+6 idea | re:"+target,"+6 idea | verdict:agree","+6 idea"+suffix+"x",
                  "+6 idea"+suffix.replace(target,"000000"),"? A => B"+suffix]:
            self.assertTrue(errors(t))
