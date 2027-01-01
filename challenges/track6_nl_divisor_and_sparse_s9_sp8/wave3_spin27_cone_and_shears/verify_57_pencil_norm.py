#!/usr/bin/env python3
"""The central degree-two pencil, quantitative tensor defect and axial inversion."""
from fractions import Fraction as Q
from itertools import product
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
D=add(add(word('XI'),word('ZI')),word('JJ'))
K=word('JX')
order=[2*i+j for j in range(2) for i in range(4)]


def block(a,b,c,d):
    return [x+y for x,y in zip(a,b)]+[x+y for x,y in zip(c,d)]


def alt(a):
    return [[a[i][j] for j in order] for i in order]


U=alt(P)
W=mm(word('IJ'),D)
F=add(word('JJ'),word('XI'),-1)
def pair(t):
    return add(times(12,W),mm(F,t),-1),add(times(12,F),mm(W,t))


AXIS=alt(Q5)


def trace(a):
    return sum(a[i][i] for i in r8)


def pairing(a,b):
    return inner(a,b)-trace(a)*trace(b)


def anti(a,b):
    c=mm(a,b)
    return add(c,tr(c))


def action_test(p,d):
    # Work with X=S+tQ, Y=X^{-1}-sQ. Test all three form transformations.
    t,s=Q(3,7),Q(7,9)
    x=add(times(Q(1,d),p),times(t,AXIS))
    g,l=adjugate(add(times(7,p),times(3*d,AXIS)))
    if not g:return False
    y=add(times(Q(7*d,g),l),times(-s,AXIS))
    r=anti(times(Q(1,d),p),AXIS)
    h=times(Q(1,d*d),mm(p,p))
    z=add(add(h,r,t),I,t*t)
    j=add(r,I,2*t)
    m=add(j,z,-2*s)
    for f,ex in [(I,z),(anti(y,AXIS),m),(mm(y,y),add(add(I,j,-s),z,s*s))]:
        assert mm(mm(x,f),x)==ex
    assert mm(mm(x,anti(y,AXIS)),x)!=add(j,z,2*s)
    return True


def seed():
    a=b=c=j=t=bad=0
    first=times(0,I)
    checks=0
    for i,k in product(VERT,repeat=2):
        u,v=pair(T[i])
        p=block(v,times(12,K),mm(tr(K),u),T[k])
        d,adj=adjugate(p)
        assert d
        x=block(u,O4,O4,times(12,I4))
        y=add(times(d,U),mm(x,adj),-2)
        assert tr(y)==y
        wt=Q(10000*d*d*RANKS[i]*RANKS[k],24**16*5**4*290000)
        j+=wt
        h=mm(y,y)
        r=anti(y,AXIS)
        first=add(first,h,wt/(d*d))
        t+=wt*Q(trace(h),8*d*d)
        a+=wt*pairing(h,h)/d**4
        b+=wt*pairing(h,r)/d**3
        c+=wt*pairing(r,r)/d**2
        bad+=wt*Q(inner(h,h),d**4)
        if checks<3:checks+=action_test(y,d)
    assert j==1 and t==Q(125,29) and first==times(t,I) and checks==3
    assert -a==Q(21784,29)
    gram=[[a+56*t*t,b],[b,c]]
    assert gram==[[Q(243264,841),0],[0,Q(224*28,116)]]
    assert a<0 and bad!=a and gram[0][0]/(1344*Q(11,116)**2)==Q(2896,121)
    return dict(beta=t,raw=-a,gram=gram,axial_tests=checks)


def cross():
    w=[word(''.join(s)) for s in product('IXZJ',repeat=3) if s.count('J')%2==0]
    assert len(w)==36 and all(mm(s,s)==I for s in w)
    h=[3 if s in [I]+C else 1 for s in w]
    k=w.index(Q5)
    vals=[[pairing(e,e) for t in w for e in [anti(s,t)]] for s in w]
    assert all(row[i]==-224 for i,row in enumerate(vals))
    for a,b in product(range(4),repeat=2):
        x=h[:]
        y=h[:]
        x[k]=a
        y[k]=b
        sc=dot(x,[dot(y,row) for row in vals])
        assert sc==21504-224*(a-3)*(b-3)>0
        if a==3:
            assert dot(x,vals[k])==0
        assert dot(x,vals[k])==224*(3-a)
        assert sum(x)==45+a
    # Wick pairings of the square S^2 and its scalar trace correction.
    for a in range(4):
        x=h[:]
        x[k]=a
        g=sum(vals[i][l]*x[i]*x[l] for i,l in product(range(36),repeat=2))//2
        raw=56*(45+a)**2-g
        assert raw==118272+5376*(a-3)+168*(a-3)**2
    assert sum(map(sum,vals))!=21504  # Removing the excess six variances.
    return {'mixed_minimum':21504-224*9,'mixed_maximum':21504,
            'fourth_coefficients':[236544,10752,1344]}


def main():
    x=cross()
    g=seed()
    out=dict(critical=g,covariance=x,rejected=['sign on the inverse twist',
             'uncentered primitive test','fourth moment without the subtraction',
             'unit variance on all 36 axes'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/57_pencil_norm.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
    print(g,x)


if __name__=='__main__':
    main()
