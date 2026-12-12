"""M08. Train a small set of addresses that signal broken compositions."""
import json
from random import Random
from atlas import (HERE, PRIME, corpus, residual, unconstrained, indices, combine,
                   build, dependencies)
from detect import TRAIN, CALIB, LIMIT, aged, censor, guards, seen
from shadow import synthetics


def save(name, data):
    (HERE/(name+'.json')).write_text(json.dumps(data,separators=(',',':'))+'\n')


def cost(delta, active, alarms, target, count):
    cue = seen(delta, alarms) & active
    miss = (active & ~cue)
    reads = count+len(alarms)
    return dict(guards=len(alarms), full=cue.bit_count(),
                failures=(combine(delta)&miss).bit_count(),
                bad_bits=sum((v&miss).bit_count() for v in delta),
                target_bad=(delta[target]&miss).bit_count(),
                reads=reads*active.bit_count()+(len(delta)-reads)*cue.bit_count())


def main():
    ids,words = corpus(TRAIN)
    target = ids.index(PRIME)
    tri,quad,rules,info = build(words)
    full = unconstrained(words)
    codes,free = quad
    assert not combine(residual(words,quad)) and target not in free
    info['dimensions'] = [len(m[1]) for m in (tri,quad,full)]
    info['target'] = PRIME
    info['target_inputs'] = [ids[free[j]] for j in indices(codes[target])]
    blocked = set(free)|{target}
    old = guards(aged(words),blocked,32)
    sim = guards(synthetics(quad),blocked,32)
    keys,calibration = corpus(CALIB)
    assert keys==ids
    cal = residual(calibration,quad)
    real = guards(cal,blocked,32)
    joint = list(dict.fromkeys(real+sim))
    plans = dict(base=[], aged=old, synthetic=sim, calibrated=real, joint=joint)
    info['calibration_errors'] = {}
    for key,model in [('triple',tri),('quad',quad),('direct',full)]:
        diff = residual(calibration,model)
        info['calibration_errors'][key] = [combine(diff).bit_count(),sum(v.bit_count() for v in diff),
                                           len(diff)-len(dependencies(diff))]
    readout = dict(train=TRAIN,calibrate=CALIB,free=[ids[i] for i in free],
                   plans={k:[ids[i] for i in lst] for k,lst in plans.items()},
                   codes={i:hex(c) for i,c in zip(ids,codes)})
    save('readout',readout)
    save('rules',[[ids[i] for i in indices(rule)] for rule in rules])
    save('fit',info)
    print('frozen',info,readout['plans'],flush=True)
    # Acquisition simulation. Only the scorer sees the complete panel.
    keys,long = corpus(LIMIT)
    assert keys==ids and censor(long,CALIB)==calibration
    delta = residual(long,quad)
    active = ((1<<(LIMIT//2))-1) ^ ((1<<(CALIB//2))-1)
    report = dict(start=CALIB+2,stop=LIMIT,columns=active.bit_count(),
                  possible=len(ids)*active.bit_count())
    report['programs'] = {k:cost(delta,active,s,target,len(free)) for k,s in plans.items()}
    rng = Random(8)
    pool = [i for i in range(len(ids)) if i not in blocked]
    for k in {len(real),len(sim),len(joint)}:
        trials = sorted((seen(delta,rng.sample(pool,k))&active).bit_count() for _ in range(128))
        report['random_'+str(k)] = [trials[0],trials[64],trials[-1]]
    # Retain event-level masks to support subsequent mutations.
    events = []
    for i in indices(combine(delta)&active):
        attr = sum(((delta[s]>>i)&1)<<bit for bit,s in enumerate(joint))
        events.append([2*i+3,attr,(delta[target]>>i)&1])
    save('test',report)
    save('events',events)
    print(report,flush=True)


if __name__ == '__main__':
    main()
