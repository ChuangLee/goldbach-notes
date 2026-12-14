"""The controller knows the raw bits. The binary encoder sees only sector margins."""
import layers
import weigh


def flags(rows,bounds,world):
    import numpy as np
    import panels
    if world not in ('real','right','avoid'):
        raise ValueError('need a control preserving the screen')
    sector = np.arange(len(rows.x))%len(bounds)
    b = np.asarray(bounds)[sector]
    left,right = rows.left_small<=b,rows.right_small<=b
    marked = panels.Marked(len(bounds),4*sector+2*left+right,rows.left,rows.right,rows.x)
    return marked.rotate(world)


def unpack(p):
    """The double-marked cell is entirely composite. This fixes every cell sum."""
    r,c,m = layers.check_input(p)
    if len(r)!=2 or len(c)!=2:
        raise ValueError('expected four cells')
    z = m[1][1]
    d = [[c[0]-r[1]+z,c[1]-z],[r[1]-z,z]]
    if any(not (-m[i][j] if i==j==0 else 0)<=d[i][j]<=m[i][j]
           for i in range(2) for j in range(2)):
        raise ValueError('report incompatible with factor marks')
    return d


def specialize(samples):
    """Use one literal per stable sign, leave the varying positions open."""
    if not samples or not samples[0] or any(len(a)!=len(samples[0]) or
            any(type(v)!=int for v in a) for a in samples):
        raise ValueError('need an integer rectangle of training deficits')
    return ''.join('0' if max(col)<=0 else '1' if min(col)>=0 else '?' for col in zip(*samples))


def select(mask,n,read):
    """Only this stage chooses a mask. The audit runs after its decision."""
    if mask=='auto':
        mask = '?'*n
    if not isinstance(mask,str) or len(mask)!=n or set(mask)-set('01?'):
        raise ValueError('need one bit per sector')
    probes = {k:read(k) for k,ch in enumerate(mask) if ch=='?'}
    return ''.join(str(int(probes[k]>0)) if ch=='?' else ch for k,ch in enumerate(mask)),list(probes)


def binary(reports,mask):
    if not reports or [i for i,p in reports]!=list(range(len(reports))):
        raise ValueError('need ordered public sectors')
    mask,queries = select(mask,len(reports),lambda k:-unpack(reports[k][1])[0][0])
    raw = [-unpack(p)[0][0] for i,p in reports]
    m = [[0,0],[0,0]]
    row,col = [0,0],[0,0]
    for k,p in reports:
        if mask[k]=='1':
            for i in range(2):
                row[i] += p['row'][i]
                col[i] += p['col'][i]
                for j in range(2):
                    m[i][j] += p['m'][i][j]
        else:
            # The discarded sector goes to (1,0), neutral for r1-c0-m11.
            m[1][0] += sum(map(sum,p['m']))
            row[1] += sum(p['row'])
            col[0] += sum(p['col'])
    out = dict(mode='margins',row=row,col=col,m=m)
    value = weigh.margins(out)['pairs']
    witness = sum(u for bit,u in zip(mask,raw) if bit=='1')
    ceiling = sum(max(0,v) for v in raw)
    if value!=max(0,witness) or row[1]-col[0]-m[1][1]!=witness:
        raise ValueError('recoding changed signed reports')
    return dict(mask=mask,queries=queries,deficits=raw,ceiling=ceiling,signed=witness,value=value,
                loss=ceiling-value,merged=out,minimum=min(map(min,m)))
