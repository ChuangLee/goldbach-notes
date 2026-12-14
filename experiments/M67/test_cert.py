from collections import Counter
import os
import subprocess
import unittest
from itertools import product
from model import Model, read
from verify import witness, upper, materialize, floors, zero, continuous


class Certificate(unittest.TestCase):
    def test_same_address(self):
        m = Model('real')
        a = read('profile')['real']['examples']['20']['arms']
        self.assertEqual(witness(m,a),[30,5])
        with self.assertRaises(AssertionError):
            witness(m,a,True)
        b = read('packed')['arms']
        self.assertEqual(witness(m,b,True),[28,6])
        b[0][0] = b[1][0]
        with self.assertRaises(AssertionError):
            witness(m,b)

    def test_padding(self):
        m = Model('rolled')
        z = read('front-rolled')['seeds'][-1]
        l,h,d = m.validate(z)
        for k in (l,h):
            a,b = witness(m,materialize(m,z,k))
            self.assertEqual(a-b,d)
        with self.assertRaises(AssertionError):
            materialize(m,z,h+1)
        z[0] += 1
        with self.assertRaises(AssertionError):
            m.validate(z)

    def test_prices(self):
        m = Model('real')
        with self.assertRaises(AssertionError):
            upper(m,[1,0,[0]*81,[[16701,-1]]],17,True)
        with self.assertRaises(AssertionError):
            upper(m,[0,-1,[],[]],17)
        self.assertEqual(continuous(read('profile')['real'])['count'],14)
        self.assertEqual(floors('real'),[0,0,3,24])
        self.assertEqual(zero('real')['positive']['peak'],'9/10')

    @unittest.skipUnless(os.environ.get('M67_SYNDROME'),'run via replay.sh for the compiled check')
    def test_all_masks(self):
        # Compare the sliced C++ enumeration with raw selector cells, without
        # using its basis, on a panel with two intersecting four-symbol lines.
        words = [(x,y) for x,y in product(range(2),repeat=2)]
        words += [(x,y) for x,y in product((0,2),repeat=2) if x or y]
        words += [(5,12),(8,15),(15,15)]
        c = [1+i%3 for i in range(len(words))]
        expected = Counter()
        for mask in product((0,1),repeat=len(words)):
            odd = [w for i,w in enumerate(words) if (c[i]-mask[i])%2]
            if all(all(v%2==0 for v in Counter((x&(15-t))|(y&t) for x,y in odd).values())
                   for t in range(16)):
                expected[sum(mask)] += 1
        wire = [str(len(words)),str(len(words))]
        for (x,y),v in zip(words,c):
            wire += list(map(str,(x,y,v)))
        result = subprocess.check_output([os.environ['M67_SYNDROME']],input=' '.join(wire),text=True)
        rows = [list(map(int,line.split())) for line in result.splitlines()]
        self.assertEqual({k:n for k,t,n in rows if n},expected)
        self.assertEqual(min(expected),min(k for k,t,n in rows if t))

    def test_basis_mod_two(self):
        # The three local moments are (1,x_i,y_i). The change of basis maps
        # them to (1+x_i+y_i,x_i,y_i) in characteristic two.
        for x,y in product(range(2),repeat=2):
            a = (1^x^y)+2*x+4*y
            self.assertEqual(a,[1,2,4,7][x+2*y])


if __name__=='__main__':
    unittest.main()
