import itertools
import unittest
import frontier as f


class TestFrontier(unittest.TestCase):
    def test_code(self):
        chain = f.Order.grid([['up',[1,2,3,4,5]]])
        labels = [0,1,0,0,0]
        self.assertEqual(f.alphabet([(chain,'abcde',labels)]),dict(a=0,b=1,c=2,d=2,e=2))
        with self.assertRaises(ValueError):
            f.alphabet([(chain,'ababc',[0,1,0,1,0])])
        with self.assertRaises(ValueError):
            f.alphabet([(chain,'aabcd',labels)])

    def test_exhaust(self):
        # All ternary isotone functions on a diamond. Compare mandatory
        # points with exhaustive alternative assignments and minimum recall.
        poset = f.Order.grid([['subset',list(range(4))]])
        for h in [1,2]:
            fields = [x for x in itertools.product(range(h+1),repeat=4)
                      if x[0]<=x[1]<=x[3] and x[0]<=x[2]<=x[3]]
            for x in fields:
                needed = poset.border(x,h)
                for i in range(4):
                    possible = any(y[i]!=x[i] and y[:i]+y[i+1:]==x[:i]+x[i+1:] for y in fields)
                    self.assertEqual(i in needed,possible)
                self.assertEqual([z for z in fields if all(x[j]==z[j] for j in needed)],[x])
                for p in [*f.POLICIES,{'ratio':[1,2]}]:
                    m = f.Memory(poset,h)
                    self.assertEqual(m.solve(x.__getitem__,p),list(x))
                    self.assertEqual(f.decode(poset,''.join(m.tape),p,h),list(x))
                for y in fields:
                    q = f.Minimum(poset,[x.__getitem__,y.__getitem__],h)
                    m = f.Memory(poset,h)
                    self.assertEqual(m.solve(q,'balance'),list(map(min,x,y)))

    def test_binary_cost(self):
        # Every order with the given linear extension, including antichains.
        n = 5
        pairs = list(itertools.combinations(range(n),2))
        orders = 0
        for code in range(1 << len(pairs)):
            edges = {pairs[j] for j in f.indices(code)}
            try:
                order = f.Order(list(range(n)),lambda a,b: a==b or (a,b) in edges)
            except ValueError:
                continue
            orders += 1
            fields = [x for x in itertools.product(range(3),repeat=n)
                      if all(x[i]<=x[j] for i,j in edges)]
            targets = {tuple(int(y==1) for y in x) for x in fields}
            for bits in targets:
                parts = order.binary_border(bits)
                chosen = sum(parts.values(),[])
                self.assertEqual(len(set(chosen)),len(chosen))
                self.assertEqual([y for y in targets if all(y[i]==bits[i] for i in chosen)],[bits])
                for i in range(n):
                    flip = bits[:i]+(1-bits[i],)+bits[i+1:]
                    self.assertEqual(flip in targets,i in chosen)
            for field in fields:
                needed = order.border(field,2)
                for i in needed:
                    self.assertTrue(any(y[:i]+y[i+1:]==field[:i]+field[i+1:]
                                    and (field[i]==1)!=(y[i]==1) for y in fields))
        self.assertEqual(orders,357)

    def test_next(self):
        for policy in [*f.POLICIES,dict(ratio=[1,2])]:
            spec = dict(axes=[['up',[0,1,2,3]]],policy=policy,tape='')
            answer = [0,1,1,2]
            while (step:=f.replay(spec,True))['remaining']:
                spec['tape'] += step['append'][answer[step['point'][0]]]
            self.assertEqual([v for _,v in f.replay(spec)['points']],answer)
            with self.assertRaises(ValueError):
                f.replay(dict(spec,tape='1'),True)

    def test_errors(self):
        with self.assertRaises(ValueError):
            f.Order.grid([['divides',[0,2]]])
        with self.assertRaises(ValueError):
            f.Order.grid([['down',[1,2]]])
        poset = f.Order.grid([['divides',[2,4,6,8]]])
        self.assertEqual(poset.up,[15,10,4,8])
        with self.assertRaises(ValueError):
            poset.border([1,2,0,2],2)
        with self.assertRaises(ValueError):
            f.decode(poset,'1','bottom')
        with self.assertRaises(ValueError):
            f.decode(poset,'111','bottom')
        with self.assertRaises(ValueError):
            f.Memory(poset).solve(lambda i:3,'balance')
        with self.assertRaises(ValueError):
            f.Memory(poset).solve(lambda i:0,dict(ratio=[0,2]))

    def test_masked_wrong_law(self):
        # Numeric growth can silently mask a drop. A tape is a certificate
        # conditional on the supplied order. A separate audit must test it.
        wrong = f.Order.grid([['up',[2,3]]])
        true = [2,0]
        self.assertEqual(f.Memory(wrong).solve(true.__getitem__,'bottom'),[2,2])
        with self.assertRaises(ValueError):
            wrong.border(true,2)
        proper = f.Order.grid([['divides',[2,3]]])
        self.assertEqual(f.Memory(proper).solve(true.__getitem__,'bottom'),true)


if __name__=='__main__':
    unittest.main()
