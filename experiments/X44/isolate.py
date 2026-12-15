"""Run trace.py with the Wright fact filed only alongside the old odd-square work."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

here = Path(__file__).resolve().parent
repo = here.parents[1]
base = 'a64be9e'
kg = repo/'x/kg'
sheet = json.loads((kg/'surveys/X44-audit.json').read_text())
fact = next(f for f in sheet['facts'] if f['id']=='signs')
fact.pop('steps')
fact['targets'] = ['X25']
fact['sources'] = ['paper:X44-wright']
minimal = dict(id=sheet['id'],date=sheet['date'],question='何时可同时实现一组剩余条件？',
               targets=['X25'],aliases=['平方类独立','Legendre symbols'],
               queries=['simultaneous residues and nonresidues'],
               scope=fact['scope'],next='考察同号特例。',facts=[fact],
               reading_log=dict(read=fact['sources'],reused=[],pending=[]))
card = next(json.loads(t) for t in (kg/'literature.jsonl').read_text().splitlines()
            if json.loads(t)['id']=='X44-wright')
card.update(links={'method':['X25']},gap='定集合的密度没有给出首个实现的大小。')
if '--english' in sys.argv:
    fact.update(statement='All assignments of Legendre signs on a nonempty finite set S of positive integers occur at infinitely many primes if and only if S is independent modulo squares.',
                scope='For fixed independent S each pattern has relative density 2^(-|S|).',
                locator='Wright, Theorems 5.13 and 5.15')
    minimal.update(question='When can simultaneous residue conditions be realized?',
                   aliases=['independent square classes','Legendre symbols'],
                   scope=fact['scope'],next='Check the special case of constant signs.')
    card.update(borrow=fact['statement'],gap='No bound here for the first prime.',locator=fact['locator'])
assert 'X41' not in str((minimal,card)) and '哥德巴赫' not in str((minimal,card))
with tempfile.TemporaryDirectory() as td:
    root=Path(td)
    with (root/'base.tar').open('wb') as out:
        subprocess.run(['git','archive',base],cwd=repo,stdout=out,check=True)
    subprocess.run(['tar','-xf','base.tar'],cwd=root,check=True)
    with (root/'x/kg/literature.jsonl').open('a') as f:
        print(json.dumps(card,ensure_ascii=False),file=f)
    (root/'x/kg/surveys/X44-audit.json').write_text(json.dumps(minimal,ensure_ascii=False))
    subprocess.run([sys.executable,'-B','x/kg','build'],cwd=root,check=True,stdout=subprocess.DEVNULL)
    subprocess.run([sys.executable,'-B',str(here/'trace.py'),str(root)],cwd=root,check=True)
