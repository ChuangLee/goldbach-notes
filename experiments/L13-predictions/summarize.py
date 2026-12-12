#!/usr/bin/env python3
import re,sys,collections
for fn in sys.argv[1:]:
    d=collections.OrderedDict()
    for line in open(fn):
        m=re.match(r"(.*) p=(\d+) mode=(\d) k=(\d+): T_k=(\d+) min v=(\d+) eq=(\d+)/(\d+) below=(\d+) .*=(\d+) of which equal rows/cols=(\d+)",line)
        if not m: continue
        n=m.group(1); eq,tot,below,big,bd=map(int,m.group(7,8,9,10,11))
        a=d.setdefault(n,[0,0,0,0,0,0]); a[0]+=tot; a[1]+=eq; a[2]+=below; a[3]+=big; a[4]+=bd; a[5]+=tot-eq-big
    print(fn)
    for n,a in d.items(): print(f"  {n:58s} minors={a[0]:4d} v=T:{a[1]:4d} v<T:{a[2]} T<v<p-1:{a[5]:4d} (zero or v>=p-1):{a[3]:4d} [equal rows/cols:{a[4]:4d}]")
