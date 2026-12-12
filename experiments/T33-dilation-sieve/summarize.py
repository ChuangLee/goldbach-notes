"""Summarize independent blocks of the finite character sum. Wrapper required."""
import argparse
import math
import numpy as np

KS = (2, 3, 5, 7, 11, 13, 4, 8, 9, 6, 10, 15)


def moments(row, w, gamma):
    variance = row[0]
    out = []
    for i, k in enumerate(KS):
        mass, survival = row[1+2*i:3+2*i]
        cross, right = mass, survival
        for p in (3, 5, 7, 11, 13):
            if p > w or k % p:
                continue
            a = ((p-2)/(p-1))**gamma
            t, u = (1+(p-1)*a*a)/p, (1+(p-1)*a)/p
            cross *= u/t
            right /= t
        corr = cross/math.sqrt(variance*right) if right > 0 else math.nan
        out.append((cross, right, corr))
    return np.array(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('w', type=int)
    parser.add_argument('tables', nargs='+')
    args = parser.parse_args()
    blocks = np.concatenate([np.loadtxt(path, ndmin=2) for path in args.tables])
    blocks = blocks.reshape(-1, 2, 1+2*len(KS))
    n = len(blocks)
    print('independent blocks', n)
    for s, gamma in enumerate((1, .5)):
        data = blocks[:, s]
        total = data.sum(axis=0)
        avg = total/n
        out = moments(avg, args.w, gamma)
        leave = np.array([moments((total-v)/(n-1), args.w, gamma) for v in data])
        err = np.sqrt((n-1)/n*((leave-leave.mean(axis=0))**2).sum(axis=0))
        print('gamma', gamma, 'V %.8g +- %.3g' % (avg[0], data[:, 0].std(ddof=1)/math.sqrt(n)))
        print('k C W f se(f) f_div f_nondiv')
        for i,k in enumerate(KS):
            div = nondiv = math.nan
            if k in (3,5,7,11,13) and k<=args.w:
                m, alpha = avg[1+2*i:3+2*i]/avg[0]
                a = ((k-2)/(k-1))**gamma
                t = (1+(k-1)*a*a)/k
                if alpha>0:
                    div = m/alpha
                    nondiv = m/math.sqrt(alpha*(alpha+(1-alpha)*k*t/((k-1)*a*a)))
            print('%2d %.8g %.8g %+.6f %.6f %+.5f %+.5f' % (k,*out[i],err[i,2],div,nondiv))


if __name__ == '__main__':
    main()
