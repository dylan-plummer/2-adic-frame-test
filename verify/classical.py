"""Classical conditions on the 101 excluded covers {n-1,(r-1)c,1;1,c,n-1} (D.P. side, 1 Dec 2026).
Godsil-Hensel conditions as stated in Coutinho-Godsil-Shirazi-Zhan, arXiv:1504.00085, Theorem 3.1 (a)-(i), and BCN
Theorem 4.4.4 (an eigenvalue theta_i != k of multiplicity f < k forces i in {1,d} and (theta_i + 1) | b_1).
Prints, per array, the conditions it fails, and the totals.
With --kept: the same conditions, plus the Taylor condition (r = 2 needs n even), on all 5,938 arrays that pass the scan filters (integral eigenvalues and multiplicities,
Krein, absolute bound, handshake), printing only the totals."""
import glob, os, sys
KEPT = '--kept' in sys.argv
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
from math import isqrt
rows = []
for f in sorted(glob.glob(os.path.join(DATA, 'covers_*.tsv'))):
    for line in open(f):
        p = line.rstrip('\n').split('\t')
        if len(p) < 7 or p[5] not in (('EXCLUDED', 'pass') if KEPT else ('EXCLUDED',)): continue
        n, r, c = int(p[2]), int(p[3]), int(p[4])
        if KEPT:
            d = n - r * c - 2; s2 = d * d + 4 * (n - 1)
            if isqrt(s2) ** 2 != s2 or (d + isqrt(s2)) % 2: continue      # irrational delta = 0 arrays: out of scope
            if (n - 1) * (n - 2 - (r - 1) * c) % 2: continue             # handshake: k a1 odd
        rows.append((int(p[0]), p[1], n, r, c))
rows.sort()
assert len(rows) == (5938 if KEPT else 101)
tot = {}; anyfail = 0
for v, arr, n, r, c in rows:
    d = n - r * c - 2; s2 = d * d + 4 * (n - 1); s = isqrt(s2)
    assert s * s == s2 and (d + s) % 2 == 0
    th, tau = (d + s) // 2, (d - s) // 2
    assert n * (r - 1) * (-tau) % (th - tau) == 0 and n * (r - 1) * th % (th - tau) == 0
    mth, mtau = n * (r - 1) * (-tau) // (th - tau), n * (r - 1) * th // (th - tau)
    k, b1 = n - 1, (r - 1) * c
    fail = []
    if not (1 <= c * (r - 1) <= n - 2 <= c * (2 * r - 1) - 2): fail.append('GH(a)')
    if n % 2 == 0 and c % 2: fail.append('GH(e)')
    if c == 1 and ((n - 1) % (n - r) or (r * n * (n - 1)) % ((n - r) * (n - r + 1)) or (n - r) ** 2 > n - 1): fail.append('GH(f)')
    if r > 2 and th ** 3 < n - 1: fail.append('GH(g)')
    if th != 1 and tau != -1 and th ** 3 != n - 1:
        R = r if r > 2 else 1
        if R * n > mth * (mth + 1) // 2 or R * n > mtau * (mtau + 1) // 2: fail.append('GH(h)')
    if r > 2:
        for beta, mb in ((th, mth), (tau, mtau)):
            if n > mb - r + 3 and c % (beta + 1): fail.append(f'GH(i){beta}')
    if (mth < k and b1 % (th + 1)) or (mtau < k and b1 % (tau + 1)): fail.append('BCN4.4.4')
    if KEPT and r == 2 and n % 2: fail.append('Taylor')   # a regular two-graph has an even number of points (BCN 1.5)
    for x in fail: tot[x.split(')')[0] + ')' if x.startswith('GH') else x] = tot.get(x.split(')')[0] + ')' if x.startswith('GH') else x, 0) + 1
    anyfail += bool(fail)
    if fail and not KEPT: print(v, arr, f'n={n} r={r} c={c} theta={th}^{mth} tau={tau}^{mtau}', ' '.join(fail))
print(f'arrays failing some classical condition: {anyfail} of {len(rows)}; by condition {tot} ; remaining {len(rows) - anyfail}')
