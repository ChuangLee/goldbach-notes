"""Additional gain from separating a single marked prime above square-root."""
from fractions import Fraction as Q
from beyond import cert
from verify import verify
from pathlib import Path
import sys,json
b=Q(1,2); t=Q(17,33)
def lower_log(z):
    y=(z-1)/(z+1)
    assert 0<y<1
    return 2*sum(y**(2*k+1)/(2*k+1) for k in range(20))
def add(a,bound,count):
    assert 2*a>1+t
    p=1-a
    gain=2*(a-t)*(lower_log(b/(a-b))-2*p)*lower_log(t/b)
    gap=Q(bound['gap_lower'])+gain
    def down(x):
        return str(Q(x.numerator*10**15//x.denominator,10**15))
    return dict(alpha=str(a),base=bound['gap'],gain_lower=down(gain),gap_lower=down(gap),
                probability_lower=down(gap/count),probability=float(gap/count))
def run():
    a=Q(761,1000)
    primary=add(a,cert(a=a),9)
    a=Q(758,1000)
    old=add(a,verify(a),10)
    assert Q(primary['gap_lower'])>Q(1,1000)
    assert Q(old['gap_lower'])>Q(0)
    return [primary,old]
if __name__=='__main__':
    t0=json.dumps(run(),indent=2)+'\n'
    p=Path(__file__).with_name('single.json')
    if '--verify' in sys.argv:assert p.read_text()==t0
    else:p.write_text(t0)
    print(t0)
