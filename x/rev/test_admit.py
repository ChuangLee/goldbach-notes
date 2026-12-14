import json
from pathlib import Path
import tempfile
import unittest
from admit import proposals


class Admission(unittest.TestCase):
    def read(self,items):
        with tempfile.TemporaryDirectory() as tmp:
            paths = []
            for name,rows in items.items():
                p = Path(tmp)/name/'nodes.jsonl'
                p.parent.mkdir()
                p.write_text(''.join(json.dumps(dict(id=k,parents=v))+'\n' for k,v in rows))
                paths.append(p)
            return {n['id']:(n['parents'],r) for n,r in proposals(paths,{'root'})}

    def test_forward(self):
        items = {'X28':[('flow',['root'])],'M66':[('height',['flow','root','missing'])]}
        a = self.read(items)
        self.assertEqual(a['height'][0],['flow','root'])
        self.assertEqual(a['height'][1]['dropped_parents'],['missing'])
        self.assertEqual(a['flow'][0],['root'])

    def test_cycles_and_priority(self):
        a = self.read({'A':[('root',[]),('x',['z','x'])],
                       'B':[('y',['x']),('z',['y']),('x',['root'])]})
        self.assertNotIn('root',a)
        self.assertEqual(a['x'][0],[])
        self.assertEqual(a['x'][1]['cycle_parents'],['z','x'])
        self.assertEqual(a['z'][0],['y'])


if __name__=='__main__':
    unittest.main()
