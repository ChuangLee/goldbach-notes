"""Recover the same decisions when many different sources have one verdict."""
import json
import sqlite3
import unittest

import kernel
import pack
import terms


class ExactPackets(unittest.TestCase):
    def test_repeated_scopes(self):
        a=kernel.scope_key('=2500',{},1)
        self.assertEqual(kernel.expand_scope(a,{}),'=2500')
        seen={}
        self.assertEqual(kernel.scope_key('longer',seen,3),'longer')
        self.assertEqual(kernel.scope_key('longer',seen,5),'=3')
        self.assertEqual(kernel.expand_scope('=3',{3:'longer'}),'longer')
        for bad in ['=','=-1','=03','=3','=nonfact']:
            with self.assertRaises(ValueError):
                kernel.expand_scope(bad,{})

    def test_independent_paper_addresses(self):
        graph=sqlite3.connect(':memory:')
        self.addCleanup(graph.close)
        graph.execute('create table node(id,kind,body,path)')
        verdict=dict(access='secondary',borrow='same\taddress?',gap='\\\nunknown')
        for i in range(3):
            graph.execute('insert into node values(?,?,?,?)',(
                'paper:X9-'+str(i),'paper',terms.code(dict(verdict,title=str(i))),'survey'))
        text=kernel.render(graph)
        meta,rows=kernel.parse(text)
        self.assertEqual(meta['counts']['paper'],3)
        self.assertIn('\n1 =0\n2 =0\n',text)
        self.assertEqual(rows[1][1],rows[0][1])
        self.assertIsNot(rows[1][1],rows[0][1])
        self.assertNotEqual(rows[1][0],rows[0][0])
        for replacement in ('=1','=3','=-1','=0\tjunk','=00','=0x'):
            with self.assertRaises(ValueError):
                kernel.parse(text.replace('1 =0','1 '+replacement))
        # A literal packet produced before the new field reference syntax.
        header,rest=text.split('\n',1)
        old=json.loads(header[1:])
        del old['same_paper_fields']
        literal=rest.splitlines()[1].split(' ',1)[1]
        old_text='#'+terms.code(old)+'\n'+rest.replace('=0\n',literal+'\n')
        self.assertEqual(kernel.parse(old_text)[1],rows)
        with self.assertRaises(ValueError):
            kernel.render(graph,len(text.encode())-1)

    def test_lossless_folding(self):
        names={'il':'il:','knowledge':'fact:','term':'term:'}
        labels={k:k for k in names}
        head=dict(tier='decisions',counts={'il':2,'knowledge':2,'term':1})
        sample={'il:123456':['+9','lossless\tnew\nclaim',{'tool':'k\\v','why':'a\rb'}],
                'il:123456@old.il:4':['x','other',{'tool':'old','was':'123456'}],
                'fact:X51-a.x':['推过','implied','if a\nb','\\\t',['fact:X9.y']],
                'fact:X51-a.y':[None,'lead','c','',None],
                'term:abc':['one',None,['two']]}
        text=pack.fold_decisions(head,names,labels,sample)
        self.assertEqual(pack.read_decisions(text)[1],sample)
        for changed in [text.replace('other','others'),text.replace('>fact:X51-a.','>fact:X52-a.'),
                        text.replace('lossless','lose'),text.replace('\\tnew','new'),text[:-2]]:
            with self.assertRaises(ValueError):
                pack.read_decisions(changed)


if __name__=='__main__':
    unittest.main()
