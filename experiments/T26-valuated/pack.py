"""Store the numeric lower triangles in independently readable 1 MiB blocks."""
import argparse
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

from table import BLOCK, HERE, Table


def pack(n, src, dest):
    t = Table(n,raw=src)
    assert src.stat().st_size == t.length
    t.close()
    with src.open('rb') as f, ZipFile(dest,'x') as out:
        block = 0
        while data := f.read(BLOCK):
            out.writestr(ZipInfo(f'{block:05d}'), data, compress_type=ZIP_DEFLATED, compresslevel=4)
            block += 1


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('n',type=int)
    ap.add_argument('raw',type=Path)
    ap.add_argument('output',type=Path,nargs='?')
    a = ap.parse_args()
    pack(a.n, a.raw, a.output or HERE / f'table-{a.n}.zip')
