"""Independent check of Dakessian's Theorem 4.2 (Zenodo 10.5281/zenodo.24445836) on our antipodal-cover scan.
For each array {n-1,(r-1)c2,1;1,c2,n-1} with status pass or EXCLUDED in covers_*.tsv: spectrum from the intersection
matrix, standard sequences, multiplicities; for each nonempty U in {theta,-1,tau} (k omitted), E_U = sum_i e_i A_i with
e_i = sum_{t in U} m_t u_i(t)/|X|; l in {l_min, 2 l_min}; hypotheses (i) l*e_0 even, (ii) 4 does not divide l,
(iii) odd primes of l are 1 mod 4; rejected if m_U is not 0 mod 4.  Exact rationals throughout."""
import sys, glob
from fractions import Fraction as Fr
from math import isqrt, lcm

def primes(x):
    out, d = set(), 2
    while d * d <= x:
        while x % d == 0: out.add(d); x //= d
        d += 1
    if x > 1: out.add(x)
    return out

def data(n, r, c2):
    k = n - 1; b = [k, (r - 1) * c2, 1]; c = [1, c2, k]
    a = [0] + [k - b[i] - c[i - 1] for i in (1, 2)] + [k - c[2]]   # a0..a3; b index i for b_i, c index i-1 for c_i
    # sphere sizes
    ks = [1, k, k * b[1] // c[1], k * b[1] * b[2] // (c[1] * c[2])]
    X = sum(ks)
    delta = n - 2 - r * c2; s2 = delta * delta + 4 * (n - 1); s = isqrt(s2)
    if s * s != s2: return None
    ev = [(delta + s) // 2, -1, (delta - s) // 2]
    out = {}
    for t in ev:
        u = [Fr(1), Fr(t, k)]
        # u_{i+1} = ((t - a_i) u_i - c_i u_{i-1}) / b_i
        u.append(((t - a[1]) * u[1] - c[0] * u[0]) / b[1])
        u.append(((t - a[2]) * u[2] - c[1] * u[1]) / b[2])
        assert (t - a[3]) * u[3] - c[2] * u[2] == 0, (n, r, c2, t)
        m = Fr(X) / sum(ks[i] * u[i] ** 2 for i in range(4))
        assert m.denominator == 1
        out[t] = (int(m), u)
    return X, out

def thm42(n, r, c2):
    d = data(n, r, c2)
    if d is None: return None
    X, ev = d; ts = sorted(ev); hits = []
    for mask in range(1, 8):
        U = [ts[i] for i in range(3) if mask >> i & 1]
        mU = sum(ev[t][0] for t in U)
        e = [sum(Fr(ev[t][0]) * ev[t][1][i] for t in U) / X for i in range(4)]
        lmin = lcm(*[x.denominator for x in e])
        for l in (lmin, 2 * lmin):
            if (l * e[0]).numerator % 2 or l % 4 == 0 or any(p % 4 == 3 for p in primes(l) if p > 2): continue
            if mU % 4: hits.append(('+'.join(f'E{t}' for t in U), mU, l))
            break
    return hits

if __name__ == '__main__':
    src = sys.argv[1]
    cnt = {'EXCLUDED': [0, 0], 'pass': [0, 0]}
    for f in sorted(glob.glob(src + '/covers_*.tsv')):
        for line in open(f):
            p = line.rstrip('\n').split('\t')
            if len(p) < 6 or p[5] not in cnt: continue
            v, arr, n, r, c2 = int(p[0]), p[1], int(p[2]), int(p[3]), int(p[4])
            h = thm42(n, r, c2)
            if h is None: continue          # irrational eigenvalues
            cnt[p[5]][0] += 1
            if h:
                cnt[p[5]][1] += 1
                print(f'{p[5]}\t{v}\t{arr}\t' + '; '.join(f'{s} m={m} l={l}' for s, m, l in h), flush=True)
    print('# status: [arrays with integral eigenvalues, rejected by Thm 4.2]', cnt)
