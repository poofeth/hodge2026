#!/usr/bin/env python3
"""Eliminate the exceptional color invariant using two triple products.
All 48^2 transform corners, including the singular ones, enter each test.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import prod
from functools import lru_cache
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
r8 = range(8)
r4 = range(4)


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
B=[word(s) for s in ('IIZ','IIX','IJJ')]
UNITS=[word(s) for s in ('IIJ','IJX','IJZ')]
G=I
for v in UNITS:
    G=add(G,v)
# G/2 acts cyclically on the three quaternion units.
A=[I[j] for j in r4]
AP=[I[j+4] for j in r4]
J=word('IJ')


def lin(v,axis):
    z=times(0,I)
    for x,t in zip(v,axis):
        z=add(z,t,x)
    return z


def sphere():
    # A signed permutation formula on S^2, exact through degree eight.
    # The three integrands we use are independent of coordinate signs.
    seeds=[(1,0,0),(0,3,4),(1,2,2),(4,4,7)]
    orbits=[sorted(set(permutations(x))) for x in seeds]
    exp=[(0,0,0),(2,2,0),(2,2,2),(4,4,0)]
    def df(k):
        return prod(range(k-1,0,-2))
    def integrate(t):
        return Q(prod(map(df,t)),df(2+sum(t)))
    def row(t):
        return [sum(Q(prod(x**i for x,i in zip(v,t)),dot(v,v)**(sum(t)//2)) for v in o)
                for o in orbits]
    a=[row(t)+[integrate(t)] for t in exp]
    for i in r4:
        u=a[i][i]
        assert u
        a[i]=[x/u for x in a[i]]
        for j in r4:
            if j!=i:
                a[j]=[x-y*a[j][i] for x,y in zip(a[j],a[i])]
    w=[r[-1] for r in a]
    for t in product(range(0,9,2),repeat=3):
        if sum(t)<=8:
            assert dot(row(t),w)==integrate(t)
    assert w!=[Q(1,15)]*4
    return [(v,p) for o,p in zip(orbits,w) for v in o]


def frames(v):
    from math import isqrt
    n=isqrt(dot(v,v))
    assert n*n==dot(v,v)
    x,y,z=v
    e=eye(4)
    t=[[c for i in r4 for c in ((n+x)*e[i][j],y*e[i][j]-z*J[i][j])] for j in r4]
    u=[[c for i in r4 for c in (-y*e[i][j]-z*J[i][j],(n+x)*e[i][j])] for j in r4]
    assert mm(tr(t),t)==times(n+x,add(times(n,I),lin(v,B)))
    assert mm(t+u,tr(t+u))==times(2*n*(n+x),I)
    return t,u


def symmetry():
    # Check conjugations on the sphere, and invariance of the discrete input.
    rot=mm(C[0],P)
    assert [mm(mm(rot,b),tr(rot)) for b in B]==[times(-1,b) for b in B]
    assert mm(G,tr(G))==times(4,I) and mm(mm(G,G),G)==times(-8,I)
    assert all(mm(x,c)==mm(c,x) for x in UNITS for c in C)
    assert all(mm(b,Q5)==times(-1,mm(Q5,b)) for b in B+[C[1]])
    assert all(mm(b,b)==I for b in B)
    assert all(mm(b,c)==times(-1,mm(c,b)) for b,c in combinations(B,2))
    assert {tuple(r) for r in REFLECTIONS}=={
        tuple(x for row in mm(mm(J,t),tr(J)) for x in row) for t in T}
    assert all(mm(mm(G,v),tr(G)) in [times(4*s,w) for w in UNITS for s in [-1,1]]
               for v in UNITS)
    signs=[tuple(inner(mm(mm(v,b),tr(v)),b)//8 for b in B) for v in UNITS]
    assert set(signs)=={(1,-1,-1),(-1,1,-1),(-1,-1,1)}
    return signs


def corners():
    rk=[9 if any(abs(x)==8 for x in r)
        else 16 if sum(r[i] for i in (0,5,10,15))==0 else 8 for r in REFLECTIONS]
    assert sum(rk)==448
    assert all(rk[T.index(mm(mm(J,t),tr(J)))]==r for t,r in zip(T,rk))
    for i,j in product(VERT,repeat=2):
        s=[[0 if (k^l)&1 else T[i if k%2==0 else j][k//2][l//2] for l in r8] for k in r8]
        x=add(s,P,12)
        y=add(mm(P,x),I,-24)
        assert mm(tr(x),y)==mm(tr(y),x)
        yield x,y,rk[i]*rk[j]


def sg(t):
    return (-1)**sum(i>j for i,j in combinations(t,2))


def gauss(u):
    # Top and polarized fourth coefficients for exp(Z) on a coordinate plane.
    axis=[word(''.join(s)) for s in product('IXJZ',repeat=3) if s.count('J')%2==0]
    assert len(axis)==36
    sq=[(mm(mm(u,v),tr(u)),3 if v in C+[I] else 1) for v in axis]
    rows=[(i,j) for i in r4 for j in r4]
    cov={(i,j):sum(x[a][b]*x[c][d]*w for x,w in sq)
             for i,(a,b) in enumerate(rows) for j,(c,d) in enumerate(rows)}

    @lru_cache(None)
    def wick(t):
        if not t:
            return 1
        return sum(cov[t[0],t[j]]*wick(t[1:j]+t[j+1:]) for j in range(1,len(t))
                   if cov[t[0],t[j]])

    def term(k):
        return [(sg(z),tuple(4*i+j for i,j in zip(b,z))) for b in combinations(r4,k)
                for z in permutations(b)]
    def trace(k):
        return sum(x*y*(-1)**j*wick(tuple(sorted(u+v))) for j in range(5) if 0<=k-j<=4
                   for x,u in term(k-j) for y,v in term(j))
    return trace(8),trace(4)


SUB=[list(combinations(r4,k)) for k in range(5)]
PAIR=[[(i,j) for i in a for j in a if i<=j] for a in SUB]
SELECT=[[(u+tuple(l+4 for l in r4 if l not in v),(-1)**(sum(v)-k*(k-1)//2))
         for u,v in pairs] for k,pairs in enumerate(PAIR)]
# Complement the two index sets of each minor. The sign for transposing
# two sets of equal cardinality is unchanged.
OPP=[]
for k,pairs in enumerate(PAIR):
    def opp(i,j):
        a,b=[tuple(l for l in r4 if l not in t) for t in (i,j)]
        return PAIR[4-k].index(tuple(sorted([a,b]))), (-1)**(sum(i)+sum(j))*(1+(i!=j))
    OPP.append([opp(i,j) for i,j in pairs])


def sparse(a):
    return [[(j,x) for j,x in enumerate(r) if x] for r in a]


def apply(f,x):
    ans=[]
    for row in f:
        if len(row)==1:
            j,u=row[0]
            ans.append([u*v for v in x[j]])
        else:
            z=[0]*8
            for j,u in row:
                z=[a+u*v for a,v in zip(z,x[j])]
            ans.append(z)
    return ans


def plucker(y,x,u):
    # Every 8-row minor uses the four rows of u. Condense those first.
    # Column exchanges only change a global sign, used twice in each value.
    a=u+y+x
    d=1
    for k in range(4):
        row=a[0]
        p=next((j for j,v in enumerate(row) if v),None)
        if p is None:
            return None
        h=row[p]
        tail=row[:p]+row[p+1:]
        if h==d:
            a=[[b-(r[p]*c)//d for b,c in zip(r[:p]+r[p+1:],tail)] if r[p] else r[:p]+r[p+1:]
               for r in a[1:]]
        else:
            a=[[(h*b-r[p]*c)//d for b,c in zip(r[:p]+r[p+1:],tail)] for r in a[1:]]
        d=h
    # All 4-row minors of the condensed matrix, via 2-row cofactors.
    cof={}
    for i,j in combinations(r8,2):
        p,q,r,s=a[i]
        P,Q,R,S=a[j]
        cof[i,j]=(p*Q-P*q,p*R-P*r,p*S-P*s,q*R-Q*r,q*S-Q*s,r*S-R*s)
    d=d**3
    out=[]
    for group in SELECT:
        col=[]
        for (i,j,k,l),sgn in group:
            p,q,r,s,t,u=cof[i,j]
            P,Q,R,S,T,U=cof[k,l]
            v=sgn*(p*U-q*T+r*S+s*R-t*Q+u*P)
            z,rem=divmod(v,d)
            assert not rem
            col.append(z)
        out.append(col)
    return out


def contract(a,b):
    # Integrate ch4(a) ch4(b) in the same four-frame, using complementary
    # minors in the two elliptic blocks. Common denominators are factored out.
    z=0
    for k in range(3):
        z+=(2 if k<2 else 1)*sum(x*di*dj*b[k][jj][ii]
                              for (ii,di),row in zip(OPP[k],a[k])
                              for (jj,dj),x in zip(OPP[4-k],row))
    return z


def calc(t,u,inputs):
    norm=dot(t[0],t[0])
    assert mm(t+u,tr(t+u))==times(norm,I)
    assert mm(mm(t,Q5),tr(t))==times(0,eye(4))
    ts=sparse(t)
    us=sparse(u)
    arr=[[[0]*len(PAIR[4-k]) for _ in PAIR[k]] for k in range(3)]
    mass=top=0
    checked=0
    for x,y,wt in inputs:
        a=apply(ts,y)
        b=apply(ts,x)
        c=apply(us,x)
        v=plucker(a,b,c)
        if v is None:
            continue
        if checked<2 and v[0][0]:
            for sel,r in zip(SELECT,v):
                for (idx,s),z in zip(sel,r):
                    l=[(a+b)[i] for i in idx]+c
                    assert s*det(l)*v[0][0]==z*det(b+c)
            checked+=1
        mass+=wt*v[0][0]**2
        top+=wt*v[4][0]**2
        for k in range(3):
            for val,row in zip(v[k],arr[k]):
                if val:
                    z=wt*val
                    for j,w in enumerate(v[4-k]):
                        row[j]+=w*z
    assert checked==2 and Q(mass,12**16*448**2*norm**8)==Q(464,49)
    pol=sum((2 if k<2 else 1)*(-1)**k*x for k,m in enumerate(arr)
            for (i,j),row in zip(PAIR[k],m) if i==j
            for (l,h),x in zip(PAIR[4-k],row) if l==h)
    return mass,Q(top,mass),arr,Q(pol,mass)


def values(t,u,inputs):
    m,p,a,f=calc(t,u,inputs)
    n,q,b,h=calc(mm(t,G),mm(u,G),inputs)
    return p,Q(contract(a,a),m*m),Q(contract(a,b),m*n),f


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    signs=symmetry()
    samples=sphere()
    inputs=list(corners())
    assert len(inputs)==2304 and len(samples)==15
    a0,b0=gauss(A),gauss(I[::2])
    assert a0==(92160,2880) and b0==(215040,4032)
    coeff=Q(a0[0],b0[0])
    a=values(A,AP,inputs)
    b=[0]*4
    for v,p in samples:
        r=values(*frames(v),inputs)
        b=[x+p*y for x,y in zip(b,r)]
    assert a==(Q(64,29),Q(25152,841),Q(23424,841),Q(600,29))
    assert b==[Q(192,29),Q(62016,841),Q(52992,841),Q(840,29)]
    val=[x-y*coeff for x,y in zip(a,b)][:3]
    assert val==[Q(-128,203),Q(-9984,5887),Q(4992,5887)]
    f,g,h=val
    left=3*(f+g)
    right=3*(f+h)
    assert left==Q(-41088,5887) and right==Q(3840,5887)
    assert 10*left+107*right==0
    assert 10*left+106*right and 10*left+107*left
    assert 10*(left-3*f)+107*(right-3*f)
    assert a[0]!=b[0] and a0[0]!=b0[0]
    w=Q(11,116)
    r=a[3]/(2*a0[1]*w*w)
    log_z2=3*(r-Q(1,2))*w*w
    assert r==Q(145,363) and log_z2==Q(-73,26912)
    assert b[3]/(2*b0[1]*w*w)==r
    out=dict(pairs=len(inputs),quaternion_signs=signs,sphere_points=len(samples),
             quadrature=[[v,str(p)] for v,p in samples],
             target_restrictions=[a0,b0],comparison=str(coeff),
             quantities=['ch8','ch4 squared','ch4 times rotated ch4','ch4 against polarization'],
             first_plane=list(map(str,a)),second_plane_average=list(map(str,b)),
             exceptional_functionals=list(map(str,val)),triples=list(map(str,[left,right])),
             multiplicities=[10,107],single_Z2_over_w2=str(r),
             mixed_log_w=str(3*w),mixed_log_d=str(3*Q(28,116)),mixed_log_Z2=str(log_z2),
             controls=['equal sphere weights','one rotated triple removed',
                       'rotation omitted','degree eight linear term dropped'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/28_balance.json').write_text(json.dumps(out,indent=2)+'\n')
    print('28 coefficient cancellation passed',left,right,log_z2)


if __name__=='__main__':
    main()
