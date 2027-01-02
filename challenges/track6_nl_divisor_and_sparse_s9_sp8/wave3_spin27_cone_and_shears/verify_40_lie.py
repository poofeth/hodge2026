#!/usr/bin/env python3
"""Slope and difference hypotheses for the special linear Lie algebra test."""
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


from math import lcm
from collections import defaultdict
MOD=1009
UPPER=[(i,j) for i in r8 for j in range(i,8)]


def rank_one(y):
    if not any(map(any,y)):
        return False
    i,j=next((i,j) for i,r in enumerate(y) for j,q in enumerate(r) if q)
    return all(a*y[i][j]==row[j]*y[i][b] for row in y for b,a in enumerate(row))


def output(L,M,t):
    y=block(M,mm(L,K),times(60,tr(K)),times(5,t))
    b=block(L,O4,O4,times(60,I4))
    d,r=adjugate(y)
    assert d==det(y)!=0
    v=add(times(d,alt(P)),mm(r,b),-2)
    assert v==tr(v)
    return [Q(v[i][j],d) for i,j in UPPER], d


def rank_mod(a):
    pivots={}
    for x in a:
        z=x
        for i in range(len(z)):
            if not z[i]%MOD: continue
            if i not in pivots:
                h=pow(z[i],-1,MOD)
                pivots[i]=[(u*h)%MOD for u in z]
                break
            z=[(u-z[i]*v)%MOD for u,v in zip(z,pivots[i])]
        if len(pivots)==len(z):break
    return len(pivots)


def evaluate():
    a=[stack(t) for t in T]
    data=[output(*s,t) for s in a for t in T]
    w=[d**2*RANKS[i//48]*RANKS[i%48] for i,(_,d) in enumerate(data)]
    m=sum(w)//gcd(*w)
    den=lcm(*(v.denominator for r,_ in data for v in r))
    U=[tuple(int(v*den) for v in row) for row,_ in data]
    assert len(set(U))==2304
    assert all(dot(w,col)==0 for col in zip(*U))
    assert m==1189181250000
    q=rank_mod(U)
    assert q==36
    lo,hi=min(r[0] for r in U),max(r[0] for r in U)
    assert lo+hi!=0
    assert rank_mod([r[:-1]+(0,) for r in U])==35
    pairs=[(i,j) for i,j in product(VERT,repeat=2) if rank_one(add(T[i],T[j],-1))]
    assert len(pairs)==288
    arcs=[(48*i+k,48*j+k) for i,j in pairs for k in VERT]
    arcs+=[(48*k+i,48*k+j) for i,j in pairs for k in VERT]
    def diff(i,j):
        return tuple(u-v for u,v in zip(U[i],U[j]))
    d=Counter(diff(i,j) for i,j in arcs)
    a=Counter(d.values())
    assert a=={1:16000,2:1696,4:480,5:768,26:96}
    neighbors=defaultdict(set)
    for i,j in arcs:
        if d[diff(i,j)]==1:neighbors[i].add(j)
    assert len(neighbors)==1968
    component={1}
    todo=[1]
    while todo:
        for x in neighbors[todo.pop()]:
            if x not in component:
                todo.append(x)
                component.add(x)
    assert len(component)==len(neighbors)
    step=diff(1,49)
    assert (1,49) in arcs and d[step]==1
    X=set(U)
    assert [i for i in range(len(U)) if tuple(z-b for z,b in zip(U[i],step)) in X]==[1]
    # In the exterior square the other member of a pair can vary freely.
    e=[tuple(u+v for u,v in zip(U[i],U[k])) for k in [2,3] for i in [1,49]]
    assert e[0]!=e[2]
    assert all(tuple(u-v for u,v in zip(e[i],e[i+1]))==step for i in [0,2])
    # Tensoring with a nonconstant independent factor destroys this uniqueness too.
    tensor=[row+(x,) for row in U for x in (0,1)]
    tensor_set=set(tensor)
    lifted=step+(0,)
    assert [i for i,w in enumerate(tensor)
            if tuple(a-b for a,b in zip(w,lifted)) in tensor_set]==[2,3]
    return dict(vertices=len(U),span=q,modulus=MOD,min00=str(Q(lo,den)),max00=str(Q(hi,den)),
                rank_multiple=m,steps=len(arcs),difference_counts=sorted(a.items()),
                one_component=len(component),isolated_step=[1,49],first_projection=[0,1],
                second_projection=[1,1],controls=['erase one coordinate','repeat the step on two exterior backgrounds'])


def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    z=evaluate()
    p=ROOT/'receipts/40_lie.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(z,indent=2)+'\n')
    print('40 Lie hypotheses passed',z['isolated_step'],z['span'])


if __name__=='__main__':main()
