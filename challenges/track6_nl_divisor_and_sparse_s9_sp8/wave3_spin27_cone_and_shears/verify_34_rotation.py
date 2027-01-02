#!/usr/bin/env python3
"""Check a rank-448 rotation, all Plucker products and the regular critical inverse.
The input matrices are those used independently in verifiers 16, 23 and 24.
"""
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

def adjugate(m):
    # Characteristic polynomial coefficients. At order 7, B=-adj(M).
    n=len(m)
    b=eye(n)
    for j in range(1,n+1):
        if j==n: adj=times((-1)**(n-1),b)
        c=mm(m,b)
        scale,u=divmod(-sum(c[i][i] for i in range(n)),j)
        assert not u
        b=c
        for i in range(n):b[i][i]+=scale
    assert not any(map(any,b))
    # The caller only uses the determinant and adjugate.
    return scale*(-1)**n,adj



I4=eye(4)
O4=times(0,I4)
D=add(add(times(3,word('XI')),word('ZI'),4),word('JJ'),5)
A=add(add(times(3,word('XI')),word('ZI'),4),word('JJ'),-5)
K=word('JX')
order=[2*i+j for j in range(2) for i in range(4)]


def block(a,b,c,d):
    return [x+y for x,y in zip(a,b)]+[x+y for x,y in zip(c,d)]


def alt(a):
    return [[a[i][j] for j in order] for i in order]


def stack(v,axis=A):
    # v is 12 times the original reflection. The fractional linear
    # image is L^{-1} M, where t=2/5. All rows are multiplied by 60.
    return add(times(5,v),axis,-24),add(times(60,I4),mm(v,axis),2)


def minors(s):
    return [det([s[i] for i in J]) for J in combinations(range(8),4)]


def source():
    assert len(T)==len(RANKS)==48 and sum(RANKS)==448
    assert mm(D,D)==mm(A,A)==times(50,I4)
    assert mm(D,A)==times(-1,mm(A,D))
    assert mm(D,K)==times(-1,mm(K,D))
    assert block(O4,K,tr(K),O4)==alt(P)
    # Replace the signed JJ coefficient by the one with opposite sign.
    bad=add(A,word('JJ'),10)
    assert mm(bad,bad)==times(50,I4)
    assert mm(D,bad)!=times(-1,mm(bad,D))
    u=[]
    v=[]
    scalars=[]
    for x in T:
        assert mm(x,x)==times(144,I4)
        L,M=stack(x)
        d=det(L)
        assert d!=0 and mm(L,tr(M))==mm(M,tr(L))
        assert add(M,mm(L,A),Q(-2,5))==times(540,I4)
        u.append(minors(times(180,I4)+times(15,x)))
        v.append(minors(L+tr(M)))
        scalars.append(d)
    def gram(rows):
        return [[sum(r*x*y for x,y,r in zip(a,b,RANKS)) for a in zip(*rows)]
                for b in zip(*rows)]
    G=gram(u)
    assert gram(v)==G
    assert sum(r*d*d for r,d in zip(RANKS,scalars))==448*180**8
    assert sum(r*x[0]*x[0] for r,x in zip(RANKS,u))==448*180**8
    assert len(set(scalars))>1
    assert len(G)==70
    # Flipping only one sign fails the full Gram check.
    wrong=[add(times(5,x),A,24) for x in T]
    wrongM=[v0 for _,v0 in map(stack,T)]
    z=[minors(L+tr(M)) for L,M in zip(wrong,wrongM)]
    assert gram(z)!=G
    return dict(axis=[3,4,-5],equation=[3,4,5],parameter='2/5',
                square_factor=9,rank_before=448,blocks=48,
                plucker_products=70*70, distinct_denominators=len(set(scalars)),
                minimum_abs_integer_determinant=min(map(abs,scalars)))


def coupled():
    # Work in order with the last bit first.
    P0=alt(P)
    names=[''.join(s) for s in product('IXJZ',repeat=3) if s.count('J')%2==0]
    axes=[alt(word(n)) for n in names]
    sparse=[[(i,j,a[i][j]) for i,j in product(r8,repeat=2) if a[i][j]] for a in axes]
    high={'III','XII','ZII','JJI','JXJ'}
    want=[33 if n in high else 5 if n=='JZJ' else 11 for n in names]
    mass=0
    mean=[0]*36
    gram=Counter()
    hist=Counter()
    old=0
    lo=None
    hi=0
    for i,j in product(VERT,repeat=2):
        L,M=stack(T[i])
        Y=block(M,mm(L,K),times(60,tr(K)),times(5,T[j]))
        B=block(L,O4,O4,times(60,I4))
        d,R=adjugate(Y)
        assert d==det(Y) and d!=0
        X=mm(R,B)
        assert X==tr(X) and mm(Y,X)==times(d,B)
        # Full output is P - 2 Y^{-1} B.
        V=add(times(d,P0),X,-2)
        q=[sum(t*V[a][b] for a,b,t in p) for p in sparse]
        w=RANKS[i]*RANKS[j]
        mass+=w*d*d
        for a,x in enumerate(q):
            mean[a]+=w*d*x
        pairs=[(a,x) for a,x in enumerate(q) if x]
        for a,x in pairs:
            for b,y in pairs:
                gram[a,b]+=w*x*y
        hist[abs(d)]+=1
        ratio=abs(Q(d,det(L)*60**4))
        if lo is None or ratio<lo:
            lo=ratio
        hi=max(hi,ratio)
        old+=det(block(T[i],times(12,K),times(12,tr(K)),T[j]))==0
    assert old==1936
    assert not any(mean)
    assert sum(hist.values())==2304
    assert Q(mass,60**16*3**8*448**2)==Q(464,49)
    assert all(116*gram[a,b]==(64*mass*want[a] if a==b else 0)
               for a,b in product(range(36),repeat=2))
    assert gram[0,0]>0 and 116*gram[names.index('JZJ'),names.index('JZJ')]==320*mass
    assert lo>0 and lo<hi
    return dict(corners=sum(hist.values()),old_singular=old,new_singular=0,
                min_abs_spatial_determinant=str(lo),max_abs_spatial_determinant=str(hi),
                distinct_abs_cleared_determinants=len(hist),normalized_mass='464/49',
                mean_zero_entries=len(mean),axes=names,variance_numerators=want,
                denominator=116, covariance_checks=36**2, missing='JZJ')


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    src=source()
    out=coupled()
    ctr=['equation axis used as rotation','incorrect denominator sign',
         'original untwisted singular input','erased identity-axis variance']
    r=ROOT/'receipts/34_rotation.json'
    r.parent.mkdir(exist_ok=True)
    r.write_text(json.dumps(dict(source=src,coupled=out,controls=ctr),indent=2)+'\n')
    print('34 regular critical transform passed',out['corners'],out['min_abs_spatial_determinant'])


if __name__=='__main__':
    main()
