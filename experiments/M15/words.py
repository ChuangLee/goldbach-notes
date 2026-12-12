"""Self-edit the dictionary and read out unknown classes by three-step returns."""
import numpy as np
from scipy.sparse import csr_matrix
from planes import run


def shrink(n,letters):
    unseen=set(range(n))
    chosen=[]
    left=set(range(len(letters)))
    covers=[set(a.ravel()) for a in letters]
    trace=[]
    while left and unseen:
        i=max(left,key=lambda j:(len(unseen&covers[j]),len(covers[j]),-j))
        if not (unseen&covers[i]):
            break
        unseen-=covers[i]
        left.remove(i)
        chosen.append(i)
    while True:
        s,d,h=run(n,[letters[j] for j in chosen])
        split={j:len(set(s[tuple(letters[j].T)])) for j in left}
        trace.append([len(chosen),h[-1][0],max(split.values(),default=1)])
        if trace[-1][-1]<=1:
            return chosen,s,d,h,trace
        j=max(left,key=lambda i:(split[i],len(covers[i]),-i))
        left.remove(j)
        chosen.append(j)


def rank(s,letters,masks):
    # Two blind reader heads. Separate previously unseen classes by
    # whether the third witness has a self-hit. Count three-letter paths.
    n=len(s)
    x,y=np.concatenate(letters).T
    known=np.unique(s[x,y])
    joined=csr_matrix((np.ones(len(x),np.int64),(x,y)),shape=(n,n))
    joined=joined.maximum(joined.T)
    walks=(joined@joined@joined).tocoo()
    score=np.bincount(s[walks.row,walks.col],weights=walks.data,minlength=s.size)
    live=score>0
    live[known]=False
    for m in masks[:2]:
        live[s[np.ix_(m,m)]]=False
    split=np.zeros(s.size,bool)
    split[s[np.ix_(masks[2],masks[2])]]=True
    outputs=[]
    for choose in [False,True]:
        ids=np.flatnonzero(live & (split==choose))
        ids=ids[np.argsort(-score[ids])]
        if not len(ids):
            outputs.append(None)
            continue
        outputs.append(dict(candidates=len(ids),weights=score[ids[:3]].astype(int).tolist(),
                            pairs=np.argwhere(np.triu(s==ids[0])).tolist()))
    return outputs
