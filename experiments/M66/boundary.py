"""Execute learned programs on a fresh transition block. Replayed by M65 expect."""
from scan import vm,panels,HERE
from freeze import prog


def bundle(mask):
    return vm.learn([prog(n,'real',mask) for n in range(90000002,90000025,2)])


def audit():
    source = panels.Source(90000024)
    results = {}
    for mask in ('0?11','0??1'):
        item = bundle(mask)
        programs = [vm.expand(p,item['defs']) for p in item['programs']]
        rows = []
        for code in programs:
            n = code[0][1]
            a = vm.execute(code,panels=source)
            c = vm.execute(prog(n,'right',mask),panels=source)
            rows.append([n,a['deficits'][2],a['loss'],c['deficits'][2],c['loss']])
        results[mask] = dict(sha256=vm.digest(programs),rows=rows,
            exact=sum(r[2]==0 for r in rows),conditional=sum(r[4]==0 for r in rows),
            total_loss=sum(r[2] for r in rows),conditional_loss=sum(r[4] for r in rows))
    return results


if __name__=='__main__':
    import sys
    print(vm.encode(audit() if len(sys.argv)==1 else bundle(sys.argv[1])))
