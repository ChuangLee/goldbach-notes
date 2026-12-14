"""Fit the mask using only the M66 primary block, without evaluating transfer rows."""
from scan import vm,panels,numbers

BOUNDS = [59,89,127,211]


def prog(n,world,mask):
    return [['panel',n],['sectors',BOUNDS,world],['binary',mask]]


def fit():
    ns = numbers('primary')
    source = panels.Source(ns[-1])
    values = [vm.execute(prog(n,'real','auto'),panels=source)['deficits'] for n in ns]
    sums = list(map(sum,zip(*values)))
    mask = ''.join('1' if u>0 else '0' for u in sums)
    return dict(train=list(ns),test=[2**25+578,2**25+640,2],bounds=BOUNDS,
                deficits=values,sums=sums,mask=mask)


if __name__=='__main__':
    print(vm.encode(fit()))
