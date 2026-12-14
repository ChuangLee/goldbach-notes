from pathlib import Path
import json
from trade import N,S,Q,verify
from find import scan
from enclose import certify
from escape import output as leakage
from repair import output as repair


def save(name,data):
    Path(__file__).with_name(name).write_text(json.dumps(data,indent=2)+'\n')


if __name__=='__main__':
    scope=scan(S,Q)
    assert scope['perfect']==[N] and scope['prime_first']==1
    save('trade.json',dict(search=scope,**verify(N,S,Q)))
    save('repair.json',dict(check=certify(),**repair()))
    save('escape.json',leakage())
