"""Antipodal distance-regular r-covers of K_n, {n-1,(r-1)c2,1; 1,c2,n-1}, n <= NMAX: feasibility and the frame test.

Feasibility used here (all exact): positive integral multiplicities; v k and v k a1/6 integral; Krein conditions
q^k_ij >= 0; absolute bound.  Frame test = Theorem 3.1 + Lemma 3.2 of the Krein-equality preprint
(frame_check.criterion, the same file as in the Krein-equality repository) on every rational sum of primitive idempotents, as in its Section 8:
sums without E_0 always, sums with E_0 only for odd norms (case (a)).
usage: cover_scan.py NMIN NMAX > covers.tsv"""
import sys, itertools
from fractions import Fraction as Fr
from math import gcd, isqrt
import sympy as sp
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from frame_check import criterion


def exact(z):
    """Exact rational value of a sympy expression known to be rational (no nsimplify: in sympy 1.14 it rewrites
    exact rationals such as -25/4753 as products of fractional prime powers)."""
    z = sp.radsimp(sp.expand(z))
    if not z.is_Rational:
        z = sp.radsimp(sp.simplify(z))
    if not z.is_Rational:
        raise ValueError('not rational: %s' % z)
    return z

def cos_seq(theta, b, c, k):
    d = len(b); B = list(b) + [0]; C = [0] + list(c)
    u = [sp.Integer(1), sp.sympify(theta) / k]
    for i in range(1, d):
        a = k - B[i] - C[i]
        u.append(sp.expand(((theta - a) * u[i] - C[i] * u[i - 1]) / B[i]))
    return u

def analyse(b, c, force=False):
    """force=True: after a counting, Krein or absolute-bound failure, record it and still test the sums."""
    d = len(b); k0 = b[0]
    kv = [1]
    for i in range(d): kv.append(kv[-1] * b[i] // c[i])
    n = sum(kv)
    B = list(b) + [0]; C = [0] + list(c)
    x = sp.symbols('x')
    T = sp.zeros(d + 1, d + 1)
    for i in range(d + 1):
        T[i, i] = k0 - B[i] - C[i]
        if i < d: T[i, i + 1] = B[i]
        if i: T[i, i - 1] = C[i]
    cp = sp.Poly(T.charpoly(x), x)
    facs = [sp.Poly(f, x) for f, _ in sp.factor_list(cp.as_expr())[1]]
    eig = []  # (theta, multiplicity, cosine seq, factor index)
    for fi, f in enumerate(facs):
        for t in f.all_roots():
            u = cos_seq(t, b, c, k0)
            m = sp.radsimp(sp.simplify(n / sum(kv[i] * u[i] ** 2 for i in range(d + 1))))
            eig.append((t, m, u, fi))
    # feasibility
    for t, m, u, fi in eig:
        if not (m.is_rational and m.is_integer and m > 0): return n, 'mult', None
    a1 = k0 - b[1] - c[0]
    status = 'feasible'
    if (n * k0) % 2 or (n * k0 * a1) % 6:
        if not force: return n, 'counting', None
        status = 'infeasible:counting'
    # Krein + absolute bound
    E = [(m, u) for t, m, u, fi in eig]
    for i, j in itertools.combinations_with_replacement(range(len(E)), 2):
        support = 0
        for l in range(len(E)):
            q = sp.radsimp(sp.simplify(E[i][0] * E[j][0] / n * sum(kv[h] * E[i][1][h] * E[j][1][h] * E[l][1][h] for h in range(d + 1))))
            if q < 0:
                if not force: return n, 'krein', None
                status = 'infeasible:krein'
            if q != 0: support += E[l][0]
        bound = E[i][0] * E[j][0] if i != j else E[i][0] * (E[i][0] + 1) / 2
        if support > bound:
            if not force: return n, 'absolute', None
            status = 'infeasible:absolute'
    # rational projector sums
    nonprin = [fi for fi, f in enumerate(facs) if f.eval(k0) != 0]
    prin = [fi for fi, f in enumerate(facs) if f.eval(k0) == 0][0]
    fails = []
    groups = {fi: [(t, m, u) for t, m, u, f2 in eig if f2 == fi] for fi in range(len(facs))}
    for r in range(1, len(facs)):
        for S in itertools.combinations(range(len(facs)), r):
            tot = [sp.Integer(0)] * (d + 1)
            for fi in S:
                for t, m, u in groups[fi]:
                    tot = [a + m * uu / n for a, uu in zip(tot, u)]
            tot = [exact(z) for z in tot]
            fr = [Fr(int(z.p), int(z.q)) for z in tot]
            L = 1
            for q in fr: L = L * q.denominator // gcd(L, q.denominator)
            g = [int(q * L) for q in fr]; G = 0
            for z in g: G = gcd(G, z)
            g = [z // G for z in g]
            if g[0] < 0: g = [-z for z in g]
            F = Fr(sum(kv[i] * g[i] ** 2 for i in range(d + 1)), g[0]); m = Fr(n * g[0]) / F
            if F.denominator != 1 or m.denominator != 1: continue
            withE0 = prin in S
            if withE0 and g[0] % 2 == 0: continue
            cub = (not withE0) and sum(kv[i] * g[i] ** 3 for i in range(d + 1)) == 0
            if len(set(g)) == 1: continue
            v = criterion(n, int(m), int(F), g, cub)
            if v:
                lab = '+'.join(str(groups[fi][0][0]) if len(groups[fi]) == 1 else 'E[' + str(facs[fi].as_expr()) + ']' for fi in S)
                fails.append((lab, g, int(F), int(m), cub, v))
    return n, status, fails

if __name__ == '__main__':
    NMIN, NMAX = int(sys.argv[1]), int(sys.argv[2])
    print('n_vertices\tarray\tn\tr\tc2\tstatus\tfails', flush=True)
    for nn in range(NMIN, NMAX + 1):
        for r in range(2, nn):
            for c2 in range(1, nn):
                if (r - 1) * c2 > nn - 2: break
                b = (nn - 1, (r - 1) * c2, 1); c = (1, c2, nn - 1)
                delta = nn - 2 - r * c2
                # quick integrality prefilter: theta, tau = (delta +- sqrt(delta^2 + 4(n-1)))/2
                D = delta * delta + 4 * (nn - 1); s = isqrt(D)
                if s * s != D and delta != 0: continue
                vtx, st, fails = analyse(b, c)
                arr = '{%d,%d,1;1,%d,%d}' % (nn - 1, (r - 1) * c2, c2, nn - 1)
                if st == 'feasible' and fails:
                    print(f'{vtx}\t{arr}\t{nn}\t{r}\t{c2}\tEXCLUDED\t{fails}', flush=True)
                elif st == 'feasible':
                    print(f'{vtx}\t{arr}\t{nn}\t{r}\t{c2}\tpass\t', flush=True)
                else:
                    print(f'{vtx}\t{arr}\t{nn}\t{r}\t{c2}\tinfeasible:{st}\t', flush=True)
