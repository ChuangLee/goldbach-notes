from atlas import combine, residual, unconstrained

TRAIN = 4095
CALIB = 131071
LIMIT = 524287


def censor(words, n):
    mask = (1 << (n//2))-1
    return [w & mask for w in words]


def aged(words):
    out = [0]*len(words)
    for k in range(7,12):
        inner = censor(words,2**k-1)
        outer = censor(words,2**(k+1)-1)
        out = [a|b for a,b in zip(out,residual(outer,unconstrained(inner)))]
    return out


def guards(samples, blocked, cap):
    candidates = [i for i in range(len(samples)) if i not in blocked]
    pending = combine(samples)
    result = []
    while pending and len(result)<cap:
        i = max(candidates,key=lambda x:(samples[x]&pending).bit_count())
        hits = samples[i]&pending
        if not hits:
            break
        pending ^= hits
        result.append(i)
    return result


def seen(delta,sensors):
    return combine(delta[i] for i in sensors)
