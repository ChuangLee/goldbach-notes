"""Generate small machine-readable records. Run from any directory."""
import json
from pathlib import Path
from ring import sieve, experiment
from layers import measure, reference
from shadow import output

HERE = Path(__file__).resolve().parent


def save(name, table):
    (HERE/name).write_text(json.dumps(table, indent=2, ensure_ascii=False)+'\n')


if __name__ == '__main__':
    save('shadow.json', output())
    inputs = [2**16,2**18,2**20,2**22,2**24,510510,9699690,2**24+42]
    prime = sieve(max(inputs))
    save('ring.json', [experiment(n, prime) for n in inputs])
    del prime
    A = reference(24, bins=4096)
    save('minimum.json', dict(u_from=3, reference={k:[round(v,12) for v in row[3:]]
                                     for k,row in A.items() if k<12},
         readings=[measure(n,A,12) for n in (2**18,2**20,2**22,2**24,2**26,2**28,
                                              510510,9699690,2**24+42,2**26+100)]))
