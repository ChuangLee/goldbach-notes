"""Regenerate the three previously hashed frames using today's code and old data."""
from contextlib import closing
import io
from pathlib import Path
import sqlite3
import tarfile
from tempfile import TemporaryDirectory
from unittest.mock import patch

from snap import git,read,emit,briefing,charge,snap
import atlas
import memory
import pulse


def replay(db,entry,old):
    expected=read('pilot')['goal']
    result={}
    for role,saved in sorted(entry['fused']['proposals'].items()):
        view=pulse.frame_for_reads(db,'question-cost',role,saved['reads'])
        pulse.verify(view)
        assert view['id']==saved['base'],(role,view['id'],saved['base'])
        present=set(view['cards'])
        metrics=memory.readings(view)
        anchors=[k for k in expected if k in present]
        visible=[k for k in anchors if old.facts[k]['statement'] in str(view['cards'][k])]
        for k in anchors:
            assert old.facts[k]['scope'] in str(view['cards'][k])
            assert metrics[k]['value']==old.facts[k]['measure']['value']
        result[role]=dict(id=view['id'],bytes=charge(view),anchors=anchors,statements=visible,
                          complete=[k for k in visible if briefing.closure([k],old.links)<=present])
    return result


def reconstruct():
    entry=read('../X35/entry')
    h=entry['commit']
    old=snap(h).index()
    parser=atlas.il_parser()
    # The archive is never placed on sys.path. Load only a fixed, local parser.
    with TemporaryDirectory() as temp,closing(sqlite3.connect(':memory:')) as db:
        root=Path(temp).resolve()
        stream=io.BytesIO(git('archive',h,'--','x','notes','proofs','codex-tasks','experiments'))
        with tarfile.open(fileobj=stream,mode='r:') as tar:
            for member in tar:
                if member.isfile() and not member.name.startswith('x/net/'):
                    f=root/member.name
                    assert f.resolve().is_relative_to(root.resolve())
                    f.parent.mkdir(exist_ok=True,parents=True)
                    f.write_bytes(tar.extractfile(member).read())
        with patch.object(atlas,'ROOT',root),patch.object(atlas,'HOME',root/'x/kg'), \
                patch.object(atlas,'il_parser',return_value=parser), \
                patch.object(parser,'files',return_value=sorted((root/'x/il').glob('*.il'))):
            atlas.populate(db,h)
            return replay(db,entry,old)


if __name__=='__main__':
    v=reconstruct()
    print(v)
    emit('roles',v)
