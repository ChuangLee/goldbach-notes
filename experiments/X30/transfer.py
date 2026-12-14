"""Cross-check M65 settlement inputs and M66 signed prices on their common domain."""
from trial import HERE,vm,json,ladder
from join import inclusive,plan
import layers


def reencode():
    import panels
    core=[r for r in json.loads((HERE/'rows.json').read_text())
          if r['period']==128 and r['d']==5 and r['world']=='real']
    other=[r for r in json.loads((HERE/'repair.json').read_text())['opengrid']['rows']
           if r['world']=='real']
    lib=vm.library()
    source=panels.Source(max(r['n'] for r in core+other))
    for subset in (core,other):
        total=0
        for r in subset:
            result=vm.execute([['panel',r['n']],*lib['X29-real'][1:]],panels=source)
            assert result['input']==source.rows(r['n']).fingerprint
            assert result['eligible']==1 and result['value']==r['coarse']
            total+=result['value']
        print('Same addresses, original X29 flags',len(subset),total)


def periods():
    codes=[[['reflect',plan['base']+h,plan['k']],['periodcuts',*plan['g']]]
           for h in inclusive(*plan['offsets'])]
    bundle=json.loads((HERE/'search.json').read_text())
    assert [vm.expand(c,bundle['defs']) for c in bundle['programs']]==codes
    rows=json.loads((HERE/'join.json').read_text())['holdout']['rows']
    assert len(codes)==len(rows)
    for code,row in zip(codes,rows):
        result=vm.execute(code)['verified']
        assert row['n']==code[0][1] and result['eligible']==row['both_zero']
        assert result['successes']==[v['g'] for v in row['successes']]
    print('Both methods agree for every N and every successful g')


def compare(p):
    a=layers.solve(p)
    b=ladder.plain(p)
    proof=ladder.solve(b)
    result=layers.verify(p,a['certificate'])
    assert result['value']==ladder.verify(b,proof)
    assert result['binary']==ladder.binary(*ladder.checked(b)[:3])
    return result['value']


if __name__=='__main__':
    examples=json.loads((HERE/'examples.json').read_text())
    for v in examples.values():
        assert compare(ladder.forget(v['receipt']['report']))==v['blind']['value']
    code=vm.library()['M66-signed']
    r=vm.execute(code)
    s=vm.execute(code[:-1]+[['profile']])
    assert r['value']==s['value']==2210
    for k,p,cert in r['proofs']:
        assert compare(p)==layers.verify(p,cert)['value']
    print('M66 and X30 agree on ordinary reports',len(examples)+len(r['proofs']))
    reencode()
    periods()
