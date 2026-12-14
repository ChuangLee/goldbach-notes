import unittest
import expect


class Expectations(unittest.TestCase):
    def test_quantity_and_hash(self):
        h='46435ec81a54c21181d11166a5186ba7fc21623426e802a017594e82a483e135'
        formula=f'any 0/2 experiments/M65/first63.json#{h} reading.value > 0'
        def check(s,outcome='miss'):
            return expect.replay({'kv':dict(expect=s,outcome=outcome,was='9f6730')})
        self.assertEqual(check(formula)['passed'],0)
        self.assertRaises(ValueError,check,formula,'hit')
        self.assertRaises(ValueError,check,formula.replace(h,'0'*64))
        self.assertRaises(ValueError,check,formula.replace('> 0','< 1/3'))
        self.assertRaises(ValueError,check,formula.replace('M65','..'))
        self.assertRaises(ValueError,check,formula.replace('> 0','> 0.5'))
        self.assertRaises(ValueError,check,formula.replace('value','missing'))
        self.assertRaises(ValueError,check,formula.replace('0/2','0/0'))
