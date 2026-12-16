import unittest

import lexicon
import pack
import terms


class Compact(unittest.TestCase):
    def test_substitution_and_protected_fields(self):
        body = '#head\n>0 il: M1\n' + ''.join(
            str(i)+'> first observed site\t重复观察同一份原始数据\t@a31\n' for i in range(80))
        data = lexicon.shrink(body,protect=True)
        self.assertLess(len(data.encode()),len(body.encode()))
        self.assertEqual(data.count('first observed site'),80)
        self.assertEqual(lexicon.expand(data),body)
        with self.assertRaises(ValueError):
            lexicon.expand(data.replace('site','site2',1))
        self.assertEqual(lexicon.shrink('a'),'a')

    def test_prefix_addresses(self):
        h = '#'+terms.code(dict(prefix=True,counts={'source':2},signs=['.']))+'\n'
        text = h+'.0 窗口a\tone\n.2 b\ttwo\n'
        self.assertEqual(pack.parse(text)[1],{'窗口a':('.','one'),'窗口b':('.','two')})
        for bad in ('4','-2','01',''):
            with self.assertRaises(ValueError):
                pack.parse(text.replace('.2 ','.'+bad+' '))

    def test_inner_dictionary(self):
        import kernel
        import sqlite3
        db = sqlite3.connect(':memory:')
        self.addCleanup(db.close)
        db.execute('create table node(id,kind,body,path)')
        for i in range(80):
            record = dict(access='text', borrow='重复的命题用于受限预算恢复 '+str(i), gap='不明')
            db.execute('insert into node values(?,?,?,?)',
                       ('paper:X9-'+str(i),'paper',terms.code(record),'survey'))
        raw = kernel.render(db,100000)
        inner = kernel.render(db,len(raw.encode())-1)
        self.assertTrue(inner.startswith('!'))
        import hashlib
        meta = dict(format='mind-dict/1',size=0,width=1,
                    sha256=hashlib.sha256(inner.encode()).hexdigest())
        wrapping = '!'+terms.code(meta)+'\n'+inner
        self.assertEqual(kernel.parse(raw),kernel.parse(wrapping))
