"""Frame / characteristic-vector test (Theorem 3.1 + Lemma 3.2 of the Krein preprint) on Williford's tables of
feasible Q-polynomial association schemes.  Input: archived HTML tables (web.archive.org copies), parsed as data."""
import re, html, sys, json
from fractions import Fraction as Fr
from math import gcd
import sympy as sp
def EXACT(z):
    # exact replacement for sp.nsimplify (sympy 1.14 nsimplify mangles exact rationals)
    z = sp.radsimp(sp.expand(sp.sympify(z)))
    if not z.is_Rational: z = sp.radsimp(sp.simplify(z))
    return z
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from frame_check import criterion
def parse(path):
    t=open(path,encoding='utf-8',errors='replace').read()
    out=[]
    for r in re.findall(r'<tr[^>]*>(.*?)</tr>',t,re.S|re.I)[1:]:
        cells=[' '.join(html.unescape(re.sub('<[^>]+>','',c)).split()) for c in re.findall(r'<t[dh][^>]*>(.*?)</t[dh]>',r,re.S|re.I)]
        if len(cells)<5: continue
        out.append(cells)
    return out
def krein_array(s):
    a,b=s.strip('{} ').split(';')
    return [Fr(x) for x in a.split(',')],[Fr(x) for x in b.split(',')]
def scheme(bs,cs):
    d=len(bs); b=bs+[Fr(0)]; c=[Fr(0)]+cs; m1=bs[0]
    a=[m1-b[i]-c[i] for i in range(d+1)]
    x=sp.symbols('x')
    # dual standard polynomials v*_j
    v=[sp.Integer(1),x]
    for j in range(1,d):
        v.append(sp.expand(((x-a[j])*v[j]-b[j-1]*v[j-1])/c[j+1]))
    L=sp.zeros(d+1,d+1)
    for i in range(d+1):
        L[i,i]=a[i]
        if i<d: L[i+1,i]=b[i]   # columns convention irrelevant for eigenvalues
        if i>0: L[i-1,i]=c[i]
    th=sp.roots(sp.Poly(sp.Matrix(L).charpoly(x).as_expr(),x))
    ths=[]
    for r_,mult in th.items(): ths+= [r_]*mult
    if any(not t.is_rational for t in ths): return None
    ths=sorted(ths,key=lambda t:-t)   # theta*_0 = m1 first
    Q=[[EXACT(v[j].subs(x,t)) for j in range(d+1)] for t in ths]
    m=[Q[0][j] for j in range(d+1)]
    n=sum(m)
    k=[n/sum(Q[i][j]**2/m[j] for j in range(d+1)) for i in range(d+1)]
    return n,m,k,Q
def test_eigenspace(n,k,Q,j):
    col=[Fr(int(sp.numer(Q[i][j])),int(sp.denom(Q[i][j]))) for i in range(len(Q))]
    L=1
    for q in col: L=L*q.denominator//gcd(L,q.denominator)
    g=[int(q*L) for q in col]; G=0
    for x in g: G=gcd(G,x)
    g=[x//G for x in g]
    if g[0]<0: g=[-x for x in g]
    kk=[Fr(int(sp.numer(x)),int(sp.denom(x))) for x in k]
    F=sum(kk[i]*g[i]**2 for i in range(len(g)))/g[0]
    mm=Fr(int(n))*g[0]/F
    cubic= sum(kk[i]*g[i]**3 for i in range(len(g)))==0
    if F.denominator!=1 or mm.denominator!=1: return ('nonintegral',g,F,mm)
    res=criterion(int(n),int(mm),int(F),g,cubic)
    return (res,g,int(F),int(mm),cubic)
if __name__=='__main__':
    path=sys.argv[1]
    rows=parse(path)
    from collections import Counter
    cnt=Counter(); hits=[]
    for cells in rows:
        name,ex=cells[0],cells[1]
        try: bs,cs=krein_array(cells[4])
        except Exception as e: cnt['parse-fail']+=1; continue
        S_=scheme(bs,cs)
        if S_ is None: cnt[(ex,'irrational')]+=1; continue
        n,m,k,Q=S_
        fails=[]
        for j in range(1,len(m)):
            r=test_eigenspace(n,k,Q,j)
            if r[0] and r[0]!='nonintegral': fails.append((j,r))
        cnt[(ex,'FAIL' if fails else 'pass')]+=1
        if fails: hits.append((ex,name,cells[4],str(n),[(j,r[0],r[1],r[2],r[3],r[4]) for j,r in fails],cells[-1][:60]))
    print(cnt)
    for h in hits: print(h)
