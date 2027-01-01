#!/usr/bin/env python3
"""Exterior signs for the symmetric chart and complementary-minor involution."""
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


# The columns are recorded as signed unit complex numbers.
def perm(s,f=1):
    m=word(s)
    return [(next(j for j,x in enumerate(r) if x),f*sum(r)) for r in tr(m)]


def adj(a):
    b=[None]*len(a)
    for i,(j,f) in enumerate(a):b[j]=(i,f.conjugate())
    return b


def scale(c,a):
    return [(j,c*f) for j,f in a]


def compose(a,b):
    return [(a[j][0],a[j][1]*f) for j,f in b]


def mixed(s,f=1):
    a=perm(s,f)
    return [(16+j,-g.conjugate()) for j,g in adj(a)]+a


def pure(a,b):
    return perm('JIII',a)+[(16+j,g) for j,g in perm('JIII',b)]


def exterior_square(a):
    out=Counter()
    x=[(i,j,-f) for i,(j,f) in enumerate(a) if i<j]
    assert len(x)==16
    for (i,j,f),(k,l,g) in combinations(x,2):
        z=(i,j,k,l)
        sign=(-1)**sum(v>w for v,w in combinations(z,2))
        out[tuple(sorted(z))]+=2*sign*f*g
    return out


def norm2(a,b):
    u=sum(x.conjugate()*b[k] for k,x in a.items())
    assert not u.imag
    return int(u.real)


def axes():
    cs=['XII','ZII','JJI','JXJ','JZJ']
    h=mixed('XJZJ',-1j)
    hs=[h]+[mixed('X'+s,1j) for s in cs[:4]]
    hs.extend([mixed('ZIII',-1j),mixed('IIII'),mixed('JIII'),
               pure(1j,1j),pure(1,-1)])
    E=perm('IIIII')
    for a in hs:
        assert compose(adj(a),a)==E
        assert adj(a)==[(k,-f.conjugate()) for k,f in a]
    ratios=[compose(adj(h),a) for a in hs[1:]]
    for i,a in enumerate(ratios):
        assert adj(a)==scale(-1,a) and compose(a,a)==scale(-1,E)
        assert sum(f for i,(j,f) in enumerate(a) if i==j)==0
        for b in ratios[:i]:assert compose(a,b)==scale(-1,compose(b,a))
    z=Counter()
    for a in hs:z.update(exterior_square(a))
    v=exterior_square(h)
    assert [norm2(z,z),norm2(z,v),norm2(v,v)]==[7680,768,480]
    direct=Counter()
    for w in map(''.join,product('IXJZ',repeat=3)):
        if w.count('J')%2:continue
        t=3 if w in cs+['III'] else 1
        for k,n in exterior_square(mixed('X'+w,-1j)).items():direct[k]+=t*n
    assert all(direct[g]==2*z[g] for g in set(direct)|set(z))
    # Plant an omitted factor i in the sum E+F.
    q=exterior_square(pure(1,1))
    assert norm2(q,q)>0 and any(x and sum(j<16 for j in k)!=2 for k,x in q.items())
    bad=Counter(z)
    bad.update(q)
    bad.subtract(exterior_square(hs[-2]))
    assert norm2(bad,z)!=7680
    return dict(axes=len(hs),anticommutators=36,square_entries=sum(bool(x) for x in z.values()),
                gram=[[norm2(z,z),norm2(z,v)],[norm2(z,v),norm2(v,v)]])


def check():
    # Anticommuting swap of graph rows, also at singular denominators.
    o=times(0,I)
    off=times(0,eye(4))
    order=[2*i+j for j in range(2) for i in range(4)]
    p=[[P[i][j] for j in order] for i in order]
    sw=times(12,p)
    singular=0
    fault=0
    for s,t in product(T,repeat=2):
        u=[r+b for r,b in zip(s,off)]+[b+r for b,r in zip(off,t)]
        X=add(u,sw)
        Y=add(mm(p,u),I,-12)
        assert mm(tr(X),Y)==mm(tr(Y),X)
        assert add(mm(tr(X),X),mm(tr(Y),Y))==times(576,I)
        assert add(sw,u,-1)==times(-1,mm(p,Y))
        assert add(times(-12,I),mm(p,u),-1)==times(-1,mm(p,X))
        assert mm(sw,X)==mm(X,u) and mm(sw,Y)==times(-1,mm(Y,u))
        if det(X)==0:singular+=1
        if add(sw,u,-1)!=mm(p,Y):fault+=1
    assert singular==1936 and fault>0
    return dict(pairs=len(T)**2,singular=singular,sign_faults=fault)


def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    d=dict(metric=axes(),graph=check(),
           controls=['remove imaginary unit from E+F','forget a minus sign in the row exchange'])
    p=ROOT/'receipts/44_metric.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(d,indent=2)+'\n')
    print('44 exterior metric and star passed',d['metric'],d['graph'])


if __name__=='__main__':main()
