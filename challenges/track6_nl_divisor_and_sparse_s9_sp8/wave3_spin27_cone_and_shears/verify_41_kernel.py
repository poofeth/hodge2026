#!/usr/bin/env python3
"""A single small-denominator Poincare transform of the four-space pair."""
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


from math import lcm
from collections import defaultdict
MOD=1009
UPPER=[(i,j) for i in r8 for j in range(i,8)]


def rank_one(y):
    if not any(map(any,y)):
        return False
    i,j=next((i,j) for i,r in enumerate(y) for j,q in enumerate(r) if q)
    return all(a*y[i][j]==row[j]*y[i][b] for row in y for b,a in enumerate(row))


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


from math import prod
Z8=times(0,I)
U=alt(P)
C4=add(add(word('XI'),word('ZI'),-2),word('JJ'))
C8=block(C4,O4,O4,O4)
D8=block(D,O4,O4,D)
D4LAT=[[1,0,0,0],[-1,1,0,0],[0,-1,1,1],[0,0,-1,1]]
H=block(D4LAT,O4,O4,D4LAT)


def re(a,b=Z8):
    return block(a,times(-1,b),b,a)


def conjugate(a):
    return re([row[:8] for row in a[:8]],[row[8:] for row in a[:8]])


def inv(a):
    n=len(a)
    x=block_rows=[u+v for u,v in zip(a,eye(n))]
    for k in range(n):
        i=next(i for i in range(k,n) if x[i][k])
        x[k],x[i]=x[i],x[k]
        h=Q(1,x[k][k])
        x[k]=[u*h for u in x[k]]
        for i in range(n):
            if i!=k and x[i][k]:
                h=x[i][k]
                x[i]=[u-h*v for u,v in zip(x[i],x[k])]
    return [r[n:] for r in block_rows]


def integral(a):
    assert all(not Q(t).denominator-1 for row in a for t in row)
    return [[int(x) for x in row] for row in a]


def mul(*args):
    a=args[0]
    for y in args[1:]:
        a=mm(a,y)
    return a


def cover(v):
    a=eye(8)
    b=times(0,I)
    x,y=v
    assert x[0]==1 and y[0]==0
    a[0]=[3]+[-z for z in x[1:]]
    b[0]=[-z for z in y]
    return re(a,b)


def kernel():
    assert mm(C4,C4)==times(6,I4)
    assert mm(C4,D)==times(-1,mm(D,C4))
    t=block(I4,O4,O4,times(5,I4))
    v=block(times(-3,I4),O4,O4,O4)
    e=re(t,v)
    u=mm(re(U),e)
    a=re(add(times(2,I),C8,-1))
    b=re(add(times(2,I),C8))
    L=add(mm(u,a),mm(e,b))     # 20 A
    M=add(mm(e,a),mm(u,b),-1)  # 20 B
    h=eye(16)
    d=re(D8)
    assert add(mm(tr(L),L),mm(tr(M),M))==times(400,h)
    assert mm(tr(L),M)==mm(tr(M),L)
    assert mm(d,L)==mm(M,d) and mm(d,M)==mm(L,d)
    G=integral(times(120,inv(M)))   # 6 B^{-1}
    R=integral(times(Q(1,20),mm(G,L)))  # 6 R
    T0=integral(times(Q(1,20),mm(L,G)))
    assert mm(G,M)==times(120,h)
    assert T0==conjugate(T0) and T0==tr(T0)
    assert R==tr(R)
    assert mul(R,d,R)==times(36,d)
    assert mul(R,d,G)==times(6,mm(G,d))
    assert mul(tr(G),d,G)==times(6,add(mm(d,T0),mm(T0,d)))
    assert det(R)==6**16
    assert Q(det(M),20**16)==Q(81,160000)
    assert Q(det(L),20**16)==Q(81,160000)
    # R is invertible Hermitian. Check the signature from R directly.
    sign=inertia(R)
    assert sign==(8,8)
    # The y target kernel uses conjugate R^{-1}, and x uses R.
    h=re(H)
    x=times(Q(1,6),mul(tr(h),R,h))
    y=times(2,inv(conjugate(x)))
    assert integral(times(3,x)) and integral(times(3,y))
    Cx=cover(([1,1,2,0,1,0,1,1],[0,1,1,2,2,1,0,1]))
    Cy=cover(([1,0,1,1,0,1,1,2],[0,2,2,1,1,0,1,1]))
    assert det(Cx)==det(Cy)==9
    for m,n in [(Cx,x),(Cy,y)]:
        assert any(Q(x).denominator!=1 for v in n for x in v)
        assert integral(mul(tr(m),n,m))
    # A real row with the imaginary coordinates dropped fails.
    fault=cover(([1,1,2,0,1,0,1,1],[0]*8))
    assert any(Q(x).denominator!=1 for v in mul(tr(fault),x,fault) for x in v)
    sig=Q(81,160000)
    A=Q(81,2**16*sig)
    assert A==Q(625,256)
    return L,M,A,dict(real_signature=sign,complex_signature=[4,4],B_norm=str(sig),
                      lattice_degrees=[det(Cx),det(Cy)],relative_scale=str(A))


def inertia(a):
    # The exact diagonalization allows 2 by 2 blocks with zero diagonal.
    c=0
    d=0
    while a:
        i=next((j for j in range(len(a)) if a[j][j]),None)
        if i is None:
            v=next(j for j in range(len(a)) if a[0][j])
            u=eye(len(a))
            u[0][v]=1
            a=mul(u,a,tr(u))
            i=0
        p=a[i][i]
        c+=int(p>0)
        d+=int(p<0)
        a=[[z-Q(row[i]*a[i][k],p) for k,z in enumerate(row) if k!=i]
           for j,row in enumerate(a) if j!=i]
    return c,d


def pair(t):
    return add(times(2,t),C4,-12),add(times(24,I4),mm(t,C4))


def character():
    def minors(a):
        return [det([a[j] for j in idx]) for idx in combinations(r8,4)]
    def gram(u):
        return [[sum(x*y*w for x,y,w in zip(a,b,RANKS)) for a in zip(*u)] for b in zip(*u)]
    h=gram([minors(times(12,I4)+t) for t in T])
    z=gram([minors(x+tr(y)) for x,y in map(pair,T)])
    assert z==times(10**4,h)
    return len(h)**2


def corners(L,M,scale):
    x=[r[:8] for r in L]
    y=[r[:8] for r in M]
    m=[]
    out=[]
    for i,j in product(VERT,repeat=2):
        a,b=pair(T[i])
        v=block(b,mm(a,K),times(12,tr(K)),T[j])
        w=block(a,O4,O4,times(12,I4))
        d,z=adjugate(v)
        assert d==det(v)!=0
        p=add(times(d,U),mm(z,w),-2)
        assert p==tr(p)
        # 24 times Pi and its complement.
        u=block(T[i],O4,O4,T[j])
        r=add(times(12,I),u)
        k=add(times(12,I),u,-1)
        c=add(mm(x,r),mm(y,k))
        f=add(mm(x,k),mm(y,r),-1)
        W=mm(p,tr(tr(c[:8])))+mm(p,c[8:])
        assert W==times(d,f)
        g=Q(d**2,24**8*12**8)*Q(2,5)**4
        a=scale*RANKS[i]*RANKS[j]*g
        assert a.denominator==1
        m.append(int(a))
        out.append(tuple(Q(p[g][h],d) for g,h in UPPER))
    assert sum(m)==4640000 and gcd(*m)==16
    den=lcm(*(v.denominator for t in out for v in t))
    u=[tuple(int(v*den) for v in t) for t in out]
    assert len(set(u))==2304 and all(dot(m,v)==0 for v in zip(*u))
    assert rank_mod(u)==36
    assert min(row[0] for row in out)==-Q(27,2)
    assert max(row[0] for row in out)==Q(85,4)
    edges=[(i,j) for i,j in product(VERT,repeat=2) if rank_one(add(T[i],T[j],-1))]
    pairs=[(48*i+t,48*j+t) for i,j in edges for t in VERT]
    pairs+=[(48*t+i,48*t+j) for i,j in edges for t in VERT]
    def diff(i,j):
        return tuple(a-b for a,b in zip(u[i],u[j]))
    e=Counter(diff(*p) for p in pairs)
    assert sum(f==1 for f in e.values())==6144
    a,b=next(p for p in pairs if e[diff(*p)]==1)
    q=diff(a,b)
    X=set(u)
    assert [i for i,row in enumerate(u) if tuple(x-y for x,y in zip(row,q)) in X]==[a]
    return dict(corners=len(X),total_rank=sum(m),gcd=gcd(*m),
                possible_ranks=[sum(m)//d for d in range(1,17) if gcd(*m)%d==0],
                distinct_differences=len(e),unique=6144,step=[a,b],
                rank_mod_1009=36,min00='-27/2',max00='85/4')


def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    L,M,k,h=kernel()
    z=corners(L,M,k)
    rec=dict(kernel=h,rotation_numerator=[1,-2,1],denominator=2,
             products=character(),data=z,
             controls=['uncovered fractional polarization','erase imaginary lattice coordinates',
                       'test symmetric weight support'])
    p=ROOT/'receipts/41_kernel.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(rec,indent=2)+'\n')
    print('41 small kernel passed',z['total_rank'],z['step'])


if __name__=='__main__':main()
