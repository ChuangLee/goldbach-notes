from fractions import Fraction
from math import isqrt
import unittest
import json

from exact import HERE, verify
from orient import uso, rank
from support_price import price, support, flags


def read(key):
    return json.loads((HERE/(key+'.json')).read_text())


def trial(n):
    return int(n>1 and all(n%i for i in range(2,isqrt(n)+1)))


def word(n,a,k):
    return tuple(sum(trial(b+i*h)<<i for i in range(k)) for b,h in ((a,210),(n-a,-210)))


class M64(unittest.TestCase):
    def test_real_arithmetic(self):
        for n,d in read('orient')['three'].items():
            n = int(n)
            starts = list(range(n//4|1,n//4+n//32-420,2))
            words = {word(n,a,3) for a in starts}
            self.assertEqual((len(starts),len(words)),(d['starts'],d['support']))
            self.assertEqual(str(verify(d['cert'],words,3)),d['exact'])
            arms = [[word(n,a,3) for a in g] for g in d['groups']]
            self.assertEqual(len(set(arms[0]+arms[1])),d['rank']+1)
            for t in range(8):
                p,q = [sorted((x&(7-t))+(y&t) for x,y in g) for g in arms]
                self.assertEqual(p,q)
            self.assertEqual(abs(sum((x&y).bit_count() for x,y in arms[0])-
                                 sum((x&y).bit_count() for x,y in arms[1])),
                             2*len(arms[0])*Fraction(d['exact']))
            a,b = d['witness']
            self.assertTrue(uso(a) and uso(b))
            diff = set(enumerate(a))^set(enumerate(b))
            self.assertTrue(diff<=words)
            self.assertEqual(sum((i&u).bit_count()-(i&v).bit_count() for i,(u,v) in enumerate(zip(a,b))),
                             len(diff)*Fraction(d['pair']))

    def test_four(self):
        for r in read('price')['data']:
            if not r['exact']:
                continue
            n = r['N']
            for key in ('positive','negative'):
                starts = r[key]
                self.assertTrue(all(a%2 and n//4<=a<a+630<n//4+n//32 for a in starts))
                rows = [word(n,a,4) for a in starts]
                for t in range(16):
                    self.assertEqual(sorted((x&(15-t))+(y&t) for x,y in rows),list(range(16)))
                self.assertEqual(sum((x&y).bit_count() for x,y in rows),
                                 r['dual_gap'] if key=='positive' else 0)

    def test_repeated(self):
        n = 65580
        starts = list(range(n//4|1,n//4+n//32-630,2))
        words = {a:word(n,a,4) for a in starts}
        for item in read('repeat').values():
            j = item['roll']
            origins = dict(zip(starts,starts[j:]+starts[:j]))
            actual = {(words[a][0],words[b][1]) for a,b in origins.items()}
            self.assertEqual(str(verify(item['cert'],actual,4)),item['price'])
            for g in item['addresses']:
                self.assertTrue(all(origins[a]==b for a,b in g))
                self.assertEqual([sum(words[a][0]==x for a,b in g) for x in range(16)],item['left'])

    def test_tamper(self):
        c = read('orient')['three']['32768']['cert']
        words,_ = support(flags(32768),32768,3,210)
        for key,val in [('den',17),('error',9),('atoms',c['atoms'][:-1]),
                        ('weights',c['weights']+[[1,1,0]])]:
            with self.assertRaises(AssertionError):
                verify(dict(c,**{key:val}),words,3)
        self.assertFalse(uso([0,0]))
        self.assertEqual(rank([[2,3],[4,6]]),1)
        self.assertEqual(price(1,{(0,1):0,(1,0):1})['upper'],'0')
