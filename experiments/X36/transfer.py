"""Use the selected execution handles; do not supply the name of the old task."""
from snap import emit,read,snap,terms
import pages


def recover():
    index=snap(read('plan')['base']).index()
    actions=['term:physical','term:head-exception','term:hierarchy']
    book=pages.Book(index,actions)
    page=book.page()
    got=pages.unpack(page)
    assert not got['remaining'] and got['match']==['task:interrupt']
    return dict(packet=page,bytes=len(page.encode()),stamp=got['stamp'],
                decoded=[r[0] for r in got['body']],cues=index.identify(actions))


def contract():
    old=read('transfer-entry')
    assert old==recover()
    body={r[0]:r for r in pages.unpack(old['packet'])['body']}
    need=['grid','other','price','max','literal']
    evidence=[body['fact:X35-interrupt.'+x] for x in need]
    assert all(r[-2] for r in evidence)
    assert 'il:6edf70' in body and body['il:0e9b1e'][4]['outcome']=='miss'
    return terms.digest(evidence)


if __name__=='__main__':
    table=snap(read('plan')['base']).index().task_rows
    emit('library',{k:[sorted(a),sorted(b)] for k,(a,b) in table.items()})
    emit('transfer-entry',recover())
    print(contract())
