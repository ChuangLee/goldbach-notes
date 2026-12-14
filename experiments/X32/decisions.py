"""Write exact signed differences for X30's integer judge."""
from learn import read, record, HERE

trial = read(HERE/'trial.json')['real']
new = read(HERE/'holdout.json')
a, b = trial['each'], trial['weakest']
individual = a['selected']['leaves']
result = dict(known=sum(a['counts']),individual=individual,
              forward_minus_selected=a['baselines']['bottom']['leaves']-individual,
              reverse_minus_selected=a['baselines']['top']['leaves']-individual,
              individual_minus_twice_minimum=individual-2*b['selected']['leaves'],
              real=new['real']['verified'],control=new['shift']['verified'],
              static=new['real']['each']['static']['leaves'],
              illegal=new['shift']['repaired_broken'])
record('decisions',result)
print(result)
