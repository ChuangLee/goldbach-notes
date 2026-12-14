from math import lcm
import random
import unittest

from check import prefix_cost
from team import read
from verify_words import prove,sieve,verify
from words import indices,pack,survivors


class Tests(unittest.TestCase):
    def test_sieve(self):
        random_source = random.Random(60)
        ps = [11,13,17,19,23]
        for size in (1,7,8,9,91,512,859):
            a = bytes(random_source.randrange(2) for _ in range(size))
            self.assertEqual(list(indices(pack(a))),[i for i,x in enumerate(a) if x])
            start,step,t = 200,210,61
            mask = survivors(start,size,t,[(p,pow(step,-1,p)) for p in ps])
            self.assertEqual(list(indices(mask)),[i for i in range(size)
                                                  if all((start+step*i-t)%p for p in ps)])

    def test_two_moduli(self):
        w = read('words')
        self.assertEqual(lcm(515,196,210),302820)
        n,m = (w['N'][i] for i in (54,310))
        self.assertEqual((n-m)%302820,0)
        self.assertEqual(n%100940,60260)

    def test_mutated_word(self):
        x = read('locked')
        x['N'][0],x['N'][1] = x['N'][1],x['N'][0]
        with self.assertRaises((ValueError,AssertionError,StopIteration)):
            verify(read('frozen'),x,True)

    def test_bad_prefix(self):
        with self.assertRaises(ValueError):
            prefix_cost([3],[[5,7]],2)

    def test_composite_order(self):
        with self.assertRaises(ValueError):
            prove(561,list(sieve(25)))


if __name__=='__main__':
    unittest.main()
