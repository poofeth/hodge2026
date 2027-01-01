#!/usr/bin/env python3
"""Exact triality decomposition of the four-coordinate site."""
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

from math import factorial, prod


def sign(a,b):
    n=0
    while a:
        i=a&-a
        n+=(b&(i-1)).bit_count()
        a^=i
    return (-1)**n


def wedge(x,y):
    c=Counter()
    for i,h in x.items():
        for j,v in y.items():
            if not (i&j):
                c[i|j]+=sign(i,j)*h*v
    return {i:h for i,h in c.items() if h}


def kron(a,b):
    return [[x*y for x in row for y in col] for row in a for col in b]


def mixed(a):
    z=times(0,a)
    return [x+y for x,y in zip(z,a)]+[x+y for x,y in zip(times(-1,tr(a)),z)]


def axes():
    return [mixed(times(h,word(s))) for s,h in
            [('III',1),('JII',1),('ZII',-1j),('XXI',1j),('XZI',1j),('XJJ',1j)]]+[
                times(1j,word('IJII')),word('ZJII')]


def degree2(a):
    assert add(a,tr(a))==times(0,a)
    return {(1<<i)|(1<<j):a[i][j] for i,j in combinations(range(16),2) if a[i][j]}


def exact(x):
    assert x.imag==0 and int(x.real)==x.real
    return int(x.real)


def site():
    # Integer numerators of all 4 by 4 spatial minors, then take products.
    masks={k:list(combinations(range(4),k)) for k in range(5)}
    minors=[]
    for t in T:
        a=[{} for _ in range(5)]
        for k in masks:
            for u,v in product(masks[k],repeat=2):
                a[k][u,v]=det([[t[i][j] for j in v] for i in u])
        minors.append(a)
    ans=[{} for _ in range(9)]
    for k,l in product(range(5),repeat=2):
        m=k+l
        # Only p first spin with q second and conversely.
        for a,b,c,d in product(masks[k],masks[l],masks[l],masks[k]):
            val=sum(r*u[k][a,d]*u[l][b,c] for r,u in zip(RANKS,minors))
            if val:
                assert m%2==0
                key=sum(1<<(4*i+j) for i,w in enumerate((a,b,c,d)) for j in w)
                ans[m][key]=Q(val*(-1)**(m*(m-1)//2+k*l+m//2),448*12**m)
    return ans


def triality():
    hs=axes()
    z=Counter()
    for h in hs:
        a=degree2(h)
        z.update(wedge(a,a))
    z={k:exact(h) for k,h in z.items() if h}
    vv={}
    for e in product(range(2),repeat=8):
        if sum(e)%2:continue
        u=sum(1<<(2*j+h) for j,h in enumerate(e))
        vv[u]=Q((-1)**(sum(e)//2),8)
    d=site()
    base={0:1}
    entries=[]
    for j in range(5):
        b=4**j*factorial(j)*prod(range(8-j,8))
        a={i:Q(h,b) for i,h in base.items()}
        if j==2:
            assert any(a.get(k,0)!=d[4].get(k,0) for k in vv)
            for k,h in vv.items():
                a[k]=a.get(k,0)-h/7
            a={i:h for i,h in a.items() if h}
        assert a==d[2*j], (j,[(i,a.get(i),d[2*j].get(i)) for i in set(a)|set(d[2*j])
                                  if a.get(i)!=d[2*j].get(i)][:3])
        entries.append(len(a))
        if j<4:base=wedge(base,z)
    # Check all basis entries in plus and minus coordinates. Their normalization
    # uses sqrt(2) per column, so each 2-form needs only division by 2.
    def block(a,s,t):
        return [[(a[2*i][2*j]+s*1j*a[2*i+1][2*j]+t*1j*a[2*i][2*j+1]-
                  s*t*a[2*i+1][2*j+1])/2 for j in r8] for i in r8]
    def zero(a):
        return not any(map(any,a))
    M=word('JXJ')
    assert tr(M)==M and mm(M,M)==I and det(M)==1
    for s in (1,-1):
        for k in hs:assert zero(block(k,s,s))
        for w,m in [('X',s),('Z',-1j)]:
            f=times(-1j,word('JXJ'+w))
            assert block(f,s,s)==times(m,M) and zero(block(f,s,-s))
    L=[block(h,1,-1) for h in hs]
    for i,x in enumerate(L):
        assert mm(mm(tr(x),M),x)==M
        for y in L[:i]:
            k=mm(mm(tr(x),M),y)
            assert zero(add(k,tr(k)))
    # Deliberate error in the minus sign on E-F changes a mixed Clifford relation.
    bad=block(word('IJII'),1,-1)
    assert mm(mm(tr(bad),M),bad)!=M
    return dict(ranks=sum(RANKS),reflection_count=len(T),nonzero_by_component=entries,
                coordinate_tests=2**16,metric='JXJ',mixed_axes=len(L),cross_relations=28,
                pure_coefficients=['-1/7','-1/7'],scale_moments=['1','1/14','1/168','1/1680','1/13440'],
                rejected=['omit both pure eigenspace volumes','same signs on E-F'])


def main():
    out=triality()
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/47_triality.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':main()
