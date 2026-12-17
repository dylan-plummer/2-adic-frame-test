"""Recompute the arrays of Table 1 and the numbers quoted in Section 3 of note/note.tex (run from this directory)."""
import sys, sympy as sp
import cover_scan as cs
print('== distance-regular arrays: failing rational idempotent sums (Theorem 3.1 + Lemma 3.2)')
ARR = [((50, 42, 9), (1, 2, 42)), ((50, 42, 1), (1, 2, 50)), ((21, 20, 1), (1, 4, 21)), ((40, 39, 1), (1, 3, 40)),
       ((42, 39, 1), (1, 1, 42)), ((69, 56, 10), (1, 14, 60)), ((21, 16, 6, 1), (1, 6, 16, 21)), ((154, 150, 15, 1), (1, 15, 150, 154)),
       ((21, 16, 10, 1), (1, 2, 16, 21))]
# force=True: the last three arrays are already infeasible; test their sums anyway (side results, Section 3.3)
for b, c in ARR:
    n, st, f = cs.analyse(b, c, force=True)
    print(n, b, c, st)
    for x in f or []: print('    sum', x[0], 'gamma', x[1], 'F', x[2], 'm', x[3], 'zero cubic', x[4], '->', x[5])
print('== multiplicities of {80,79,72,32;1,8,48,80} (IA4B)')
b, c = (80, 79, 72, 32), (1, 8, 48, 80)
d = len(b); B = list(b) + [0]; C = [0] + list(c); k = b[0]
kv = [1]
for i in range(d): kv.append(kv[-1] * b[i] // c[i])
n = sum(kv); x = sp.symbols('x')
T = sp.zeros(d + 1, d + 1)
for i in range(d + 1):
    T[i, i] = k - B[i] - C[i]
    if i < d: T[i, i + 1] = B[i]
    if i: T[i, i - 1] = C[i]
for t in sp.Poly(T.charpoly(x), x).all_roots():
    u = cs.cos_seq(t, b, c, k)
    print('   theta', t, 'm', sp.nsimplify(sp.simplify(n / sum(kv[i] * u[i] ** 2 for i in range(d + 1)))), ' v =', n)
