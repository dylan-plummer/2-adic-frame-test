"""Rational projector sums (Galois orbits of idempotents, and all subsets) for the open schemes with irrational dual
eigenvalues; frame test on each rational sum."""
import sys, itertools
from fractions import Fraction as Fr
from math import gcd
import sympy as sp
def EXACT(z):
    # exact replacement for sp.nsimplify (sympy 1.14 nsimplify mangles exact rationals)
    z = sp.radsimp(sp.expand(sp.sympify(z)))
    if not z.is_Rational: z = sp.radsimp(sp.simplify(z))
    return z
from qpoly_frame_exact import parse, krein_array
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
TABLES = os.environ.get('TABLES', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tables'))
from frame_check import criterion
def scheme_alg(bs,cs):
    d=len(bs); b=bs+[Fr(0)]; c=[Fr(0)]+cs; m1=bs[0]; a=[m1-b[i]-c[i] for i in range(d+1)]
    x=sp.symbols('x'); v=[sp.Integer(1),x]
    for j in range(1,d): v.append(sp.expand(((x-a[j])*v[j]-b[j-1]*v[j-1])/c[j+1]))
    L=sp.zeros(d+1,d+1)
    for i in range(d+1):
        L[i,i]=a[i]
        if i<d: L[i+1,i]=b[i]
        if i>0: L[i-1,i]=c[i]
    ths=sp.Poly(L.charpoly(x).as_expr(),x).all_roots()
    Q=[[sp.simplify(v[j].subs(x,t)) for j in range(d+1)] for t in ths]
    m=[EXACT(sp.simplify(sum(Q[i][j]**2 for i in range(1)))) for j in range(d+1)]
    m=[sp.simplify(Q[[i for i,t in enumerate(ths) if sp.simplify(t-m1)==0][0]][j]) for j in range(d+1)]
    n=sp.simplify(sum(m))
    k=[sp.simplify(n/sum(Q[i][j]**2/m[j] for j in range(d+1))) for i in range(d+1)]
    return n,m,k,Q,ths
for fn in ['wb25_qprim3table.html','wb25_tableqbip5.html']:
    for cells in parse(os.path.join(TABLES, fn)):
        if cells[1]!='?': continue
        bs,cs=krein_array(cells[4]); n,m,k,Q,ths=scheme_alg(bs,cs)
        if all(t.is_rational for t in ths): continue
        d=len(m)-1; res=[]
        for r_ in range(1,d+1):
            for S_ in itertools.combinations(range(1,d+1),r_):
                if len(S_)==d: continue
                col=[EXACT(sp.simplify(sum(Q[i][j] for j in S_))) for i in range(d+1)]
                if not all(x.is_rational for x in col): continue
                kk=[Fr(int(sp.numer(x)),int(sp.denom(x))) for x in [EXACT(z) for z in k]]
                if any(not EXACT(z).is_rational for z in k): break
                cf=[Fr(int(sp.numer(x)),int(sp.denom(x))) for x in col]
                L=1
                for q in cf: L=L*q.denominator//gcd(L,q.denominator)
                g=[int(q*L) for q in cf]; G=0
                for z in g: G=gcd(G,z)
                g=[z//G for z in g]
                if g[0]<0: g=[-z for z in g]
                F=sum(kk[i]*g[i]**2 for i in range(d+1))/g[0]; mm=Fr(int(n))*g[0]/F
                if F.denominator!=1 or mm.denominator!=1: continue
                cub=sum(kk[i]*g[i]**3 for i in range(d+1))==0
                rr=criterion(int(n),int(mm),int(F),g,cub)
                res.append((S_,rr))
        fails=[x for x in res if x[1]]
        print(cells[2],cells[4],'rational sums tested:',[x[0] for x in res],'FAILS:',fails)
