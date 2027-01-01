#!/usr/bin/env python3
"""Exact local exterior tensor and the Pauli contraction directions."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
r8 = range(8)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def add(a, b, k=1):
    return [[x + k*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def times(c, a):
    return [[c*x for x in row] for row in a]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def inner(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))


def mm(a, b):
    col = list(zip(*b))
    return [[dot(u, v) for v in col] for u in a]


def tr(a):
    return [list(v) for v in zip(*a)]


def det(a):
    """Fraction-free elimination with row exchanges."""
    if not a:
        return 1
    m = [list(v) for v in a]
    n = len(a)
    s = d = 1
    for k in range(n-1):
        i = next((i for i in range(k, n) if m[i][k]), None)
        if i is None:
            return 0
        if i != k:
            m[k], m[i] = m[i], m[k]
            s = -s
        h = m[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                q, rem = divmod(m[i][j]*h - m[i][k]*m[k][j], d)
                assert rem == 0
                m[i][j] = q
        d = h
    return s*m[-1][-1]


def word(s):
    m = [[1]]
    for z in s:
        t = {'I': eye(2), 'X': [[0, 1], [1, 0]], 'Z': [[1, 0], [0, -1]],
             'J': [[0, 1], [-1, 0]]}[z]
        m = [[u*v for u in a for v in b] for a in m for b in t]
    return m


I = eye(8)
C = [word(s) for s in ('XII', 'ZII', 'JJI', 'JXJ', 'JZJ')]
REFLECTIONS = [
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12],
    [12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [6, 6, 6, 6, 6, 6, -6, -6, 6, -6, 6, -6, 6, -6, -6, 6],
    [6, 6, 6, -6, 6, 6, -6, 6, 6, -6, 6, 6, -6, 6, 6, 6],
    [6, 6, -6, 6, 6, 6, 6, -6, -6, 6, 6, 6, 6, -6, 6, 6],
    [6, 6, -6, -6, 6, 6, 6, 6, -6, 6, 6, -6, -6, 6, -6, 6],
    [-12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [6, -6, 6, 6, -6, 6, 6, 6, 6, 6, 6, -6, 6, 6, -6, 6],
    [6, -6, 6, -6, -6, 6, 6, -6, 6, 6, 6, 6, -6, -6, 6, 6],
    [6, -6, -6, 6, -6, 6, -6, 6, -6, -6, 6, 6, 6, 6, 6, 6],
    [6, -6, -6, -6, -6, 6, -6, -6, -6, -6, 6, -6, -6, -6, -6, 6],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [-12, 0, 0, 0, 0, 4, -8, -8, 0, -8, 4, -8, 0, -8, -8, 4],
    [-12, 0, 0, 0, 0, 4, 8, 8, 0, 8, 4, -8, 0, 8, -8, 4],
    [4, 0, -8, -8, 0, -12, 0, 0, -8, 0, 4, -8, -8, 0, -8, 4],
    [4, 0, 8, 8, 0, -12, 0, 0, 8, 0, 4, -8, 8, 0, -8, 4],
    [-12, 0, 0, 0, 0, 4, -8, 8, 0, -8, 4, 8, 0, 8, 8, 4],
    [-12, 0, 0, 0, 0, 4, 8, -8, 0, 8, 4, 8, 0, -8, 8, 4],
    [4, 0, -8, 8, 0, -12, 0, 0, -8, 0, 4, 8, 8, 0, 8, 4],
    [4, 0, 8, -8, 0, -12, 0, 0, 8, 0, 4, 8, -8, 0, 8, 4],
    [4, -8, -8, 0, -8, 4, -8, 0, -8, -8, 4, 0, 0, 0, 0, -12],
    [0, 0, 0, 12, 0, 0, -12, 0, 0, -12, 0, 0, 12, 0, 0, 0],
    [4, 8, 8, 0, 8, 4, -8, 0, 8, -8, 4, 0, 0, 0, 0, -12],
    [0, 0, -12, 0, 0, 0, 0, -12, -12, 0, 0, 0, 0, -12, 0, 0],
    [4, -8, 0, -8, -8, 4, 0, -8, 0, 0, -12, 0, -8, -8, 0, 4],
    [4, 8, 0, 8, 8, 4, 0, -8, 0, 0, -12, 0, 8, -8, 0, 4],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [4, -8, 0, 8, -8, 4, 0, 8, 0, 0, -12, 0, 8, 8, 0, 4],
    [0, 0, 12, 0, 0, 0, 0, 12, 12, 0, 0, 0, 0, 12, 0, 0],
    [4, 8, 0, -8, 8, 4, 0, 8, 0, 0, -12, 0, -8, 8, 0, 4],
    [0, 0, 0, -12, 0, 0, 12, 0, 0, 12, 0, 0, -12, 0, 0, 0],
    [4, -8, 8, 0, -8, 4, 8, 0, 8, 8, 4, 0, 0, 0, 0, -12],
    [4, 8, -8, 0, 8, 4, 8, 0, -8, 8, 4, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 0, 12, 0, 0, 12, 0],
    [-12, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0, 0, -12, 0, 0],
    [-12, 0, 0, 0, 0, 0, 0, 12, 0, 0, -12, 0, 0, 12, 0, 0],
    [-12, 0, 0, 0, 0, 0, 12, 0, 0, 12, 0, 0, 0, 0, 0, -12],
    [0, -12, 0, 0, -12, 0, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [0, 0, -12, 0, 0, -12, 0, 0, -12, 0, 0, 0, 0, 0, 0, -12],
    [0, 0, 0, -12, 0, -12, 0, 0, 0, 0, -12, 0, -12, 0, 0, 0],
    [0, 0, 0, 12, 0, -12, 0, 0, 0, 0, -12, 0, 12, 0, 0, 0],
    [0, 0, 12, 0, 0, -12, 0, 0, 12, 0, 0, 0, 0, 0, 0, -12],
    [0, 12, 0, 0, 12, 0, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
]
T = [[r[j:j+4] for j in range(0,16,4)] for r in REFLECTIONS]
VERT = range(48)
P,Q5=C[3:5]
RANKS=[8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 16, 9, 9, 9, 9, 9, 9, 9, 9, 9, 16, 9, 16, 9, 9, 16, 9, 16, 9, 16, 9, 9, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8]

IDX=list(combinations(range(8),4))
MASK=[sum(1<<i for i in s) for s in IDX]
I4=eye(4)
J4=word('IJ')
SZ=13759414272


def site_tensor(weights):
    # Graph in two 8-spaces (I,T) and (-T,I).
    F=Counter()
    for t,w in zip(T,weights):
        a=times(12,I4)+t
        b=times(-1,t)+times(12,I4)
        def plucker(a):
            return {m:k for m,s in zip(MASK,IDX) if (k:=det([a[j] for j in s]))}
        x=plucker(a)
        y=plucker(b)
        for i,u in x.items():
            for j,v in y.items():
                F[i|(j<<8)]+=w*u*v
    return {i:v for i,v in F.items() if v}


def matrix_unit(phi,a,b,lower):
    # First remove b. Then remove a (contraction) or insert it (action).
    p,q=1<<a,1<<b
    for idx,v in phi.items():
        if not idx&q: continue
        u=idx^q
        if bool(u&p)!=lower: continue
        s=(idx&(q-1)).bit_count()+(u&(p-1)).bit_count()
        yield u^p, -v if s%2 else v


def axis(phi,n,lower):
    out=Counter()
    for a,row in enumerate(word(n)):
        b=next(i for i,v in enumerate(row) if v)
        if lower and a>=b:continue
        for idx,c in matrix_unit(phi,a,b,lower):
            out[idx]+=c*row[b]
    return {k:v for k,v in out.items() if v}


def rankmod(vectors,prime):
    pivots={}
    for v in vectors:
        y={k:t%prime for k,t in v.items() if t%prime}
        while y:
            k=min(y)
            if k not in pivots:
                z=pow(y[k],-1,prime)
                pivots[k]={a:(b*z)%prime for a,b in y.items()}
                break
            m=y[k]
            for a,b in pivots[k].items():
                t=(y.get(a,0)-m*b)%prime
                if t:y[a]=t
                elif a in y:del y[a]
    return len(pivots)


def site(phi,lower):
    g=[''.join(z) for z in product('IJXZ',repeat=4)
       if (z.count('J')%2 if lower else z!=('I',)*4)]
    x={s:axis(phi,s,lower) for s in g}
    null=[k for k,v in x.items() if not v]
    n=rankmod(x.values(),1009)
    assert n+len(null)==len(g)
    return null,n


def verify_maps():
    h=site_tensor(RANKS)
    assert len(h)==346 and gcd(*h.values())==SZ
    f={i:t//SZ for i,t in h.items()}
    gen,r=site(f,False)
    con,q=site(f,True)
    assert len(gen)==21 and r==234
    assert len(con)==7 and q==113
    # Matrix units in the Clifford algebra, independent of the rank test.
    g0=word('JIII')
    assert 'JIII' in con
    gamma=[mm(word(z),g0) for z in con if z!='JIII']
    for z in gamma:
        assert mm(z,z) in (eye(16),times(-1,eye(16)))
    for a,b in combinations(gamma,2):
        assert mm(a,b)==times(-1,mm(b,a))
    gam=gamma+[mm(a,b) for a,b in combinations(gamma,2)]
    assert len(gam)==21
    assert all(any(abs(inner(z,word(n)))==16 for n in gen) for z in gam)
    assert all(inner(x,y)==0 for x,y in combinations(gam,2))
    # All skew Pauli forms that supply an additional anticommuting matrix.
    candidates=[]
    for n in product('IJXZ',repeat=4):
        if not n.count('J')%2:continue
        a=mm(word(n),g0)
        if all(mm(a,b)==times(-1,mm(b,a)) for b in gamma):
            candidates.append(''.join(n))
    assert candidates==['XJII']
    return f,gen,r,con,q,candidates[0]


def test_eighth(f,h):
    # Output basis vectors from two sets of surviving anchor columns.
    z=axis(f,h,True)
    diagonal=[(15^(1<<i)) | ((15^(1<<i))<<12) for i in range(4)]
    assert [z[i] for i in diagonal]==[-28]*4 or [z[i] for i in diagonal]==[28]*4
    assert len(z)==264
    for t in T:
        p=times(12,I4)+t
        q=times(-1,t)+times(12,I4)
        a=mm(tr(p),mm(word('JII'),q))
        assert a==times(288,I4)
    assert [abs(z[i])*SZ for i in diagonal]==[2*12**8*448]*4
    # Alter just one site weight. The original seven contractions no longer vanish.
    bad=RANKS[:]
    bad[0]+=1
    b=site_tensor(bad)
    assert any(axis(b,x,True) for x in ('JZXI','JZZI','JZJJ'))
    return dict(axis=h,nonzero_entries=len(z),anchor=[z[i] for i in diagonal],
                raw_factor=2*12**8)


def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    f,gen,r,con,q,h=verify_maps()
    c=test_eighth(f,h)
    data=dict(nonzero_entries=len(f),factor=SZ,infinitesimal_axes=gen,
              action_rank=r,contracting_axes=con,contraction_rank=q,
              modulus=1009,eighth=c,controls=['eighth candidate','one extra copy'])
    p=ROOT/'receipts/39_site.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(data,indent=2)+'\n')
    print('39 local exterior maps passed',len(gen),len(con),h)


if __name__=='__main__':main()
