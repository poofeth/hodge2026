#!/usr/bin/env python3
"""Two exact radial polynomials for a product of critical characters."""
from itertools import permutations
from math import lcm, prod, comb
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


# Reorder the two slots of each pair using (I,K).
J4=word('IJ')
P0=block(O4,I4,I4,O4)
Q0=block(O4,J4,tr(J4),O4)
R4=range(4)
U,V=20,72
DEN=45


def setup():
    g=block(I4,O4,O4,K)
    assert mm(g,mm(alt(P),tr(g)))==P0
    assert mm(g,mm(alt(Q5),tr(g)))==Q0
    assert all(RANKS[T.index(mm(K,mm(t,tr(K))))]==w for t,w in zip(T,RANKS))


def rotations():
    perm=set()
    for p in permutations(R4):
        for e in product((1,-1),repeat=3):
            u=[[(1,*e)[j]*I4[i][j] for j in R4] for i in p]
            for v in ((0,0,0,0),(1,1,1,1),(1,1,1,-1)):
                g=mm(add(times(2,I4),[[a*b for b in v] for a in v],-1),u)
                if mm(g,J4)!=mm(J4,g): continue
                assert mm(g,tr(g))==times(4,I4)
                a=tuple(T.index([[x//4 for x in row] for row in mm(g,mm(t,tr(g)))]) for t in T)
                assert [mm(g,mm(t,tr(g))) for t in T]==[times(4,T[i]) for i in a]
                assert [RANKS[i] for i in a]==RANKS
                perm.add(a)
    assert len(perm)==48
    assert all(tuple(x[i] for i in y) in perm for x,y in product(perm,repeat=2))
    return sorted(perm)


def orbits(group,prefix=(),order=1):
    if len(prefix)==4:
        yield prefix,order
        return
    if len(group)==1:
        for z in product(VERT,repeat=4-len(prefix)):
            yield prefix+z,order
        return
    unseen=set(VERT)
    while unseen:
        i=min(unseen)
        sphere={p[i] for p in group}
        assert sphere<=unseen
        unseen-=sphere
        yield from orbits([p for p in group if p[i]==i],prefix+(i,),order*len(sphere))


def basis(t):
    v=[]
    for s in (1,-1):
        for row in add(times(12,I4),t,s):
            if not any(row):continue
            z=[x//gcd(*row) for x in row]
            w=v+[z]
            if det(mm(w,tr(w))):
                v=w
        if s==1: k=len(v)
    assert len(v)==4 and det(v)
    assert mm(v,t)==[[a*(12 if i<k else -12) for a in row] for i,row in enumerate(v)]
    return v,k


B,L=map(list,zip(*(basis(t) for t in T)))
M=lcm(*(det(b)**2 for b in B))
weights=[w*M//det(v)**2 for w,v in zip(RANKS,B)]


def signs():
    # A four-space block has an even character, by its two-sided minors.
    u=list(combinations(range(8),4))
    z=[sum(i>=4 for i in c) for c in u]
    a=[[det([x[j] for j in g]) for g in u] for x in (times(12,I4)+t for t in T)]
    at=tr(a)
    assert all(not sum(w*x*y for w,x,y in zip(RANKS,at[i],at[j]))
               for i,j in product(range(70),repeat=2) if (z[i]+z[j])%2)
    assert all(RANKS[T.index(mm(J4,mm(t,tr(J4))))]==r for t,r in zip(T,RANKS))
    assert Q5 in (mm(C[0],mm(C[1],mm(C[2],C[3]))),
                  times(-1,mm(C[0],mm(C[1],mm(C[2],C[3])))))
    return sum((x+y)%2 for x in z for y in z)


def tables():
    rows={}
    for i,j in product(VERT,repeat=2):
        a=mm(B[i],tr(B[j]))
        b=mm(B[i],mm(J4,tr(B[j])))
        for x,y in product((0,1),repeat=2):
            z=[[] for _ in range(5)]
            for k in R4:
                p=1 if k<L[i] else -1
                c=((p,-1),(1,-p))[x][y]
                f=1 if x==y else p
                v=[[] for _ in range(5)]
                for l in R4:
                    q=1 if l<L[j] else -1
                    g=a[k][l]
                    if p==q:
                        h=(0,0,0,f*g if p==1 else 0,f*g if p==-1 else 0)
                    else:
                        h=(p*g if x==y else -g,-p*g if x==y else -g,c*b[k][l],0,0)
                    for w,e in zip(v,h):w.append(e)
                for w,e in zip(z,v):w.append(e)
            rows[x,y,i,j]=z
    return rows


def store_matrices(base,group):
    # Evaluate A+u*B+s*C. For the unmatched sign add its I derivative.
    out=[]
    for z,o in orbits(group):
        r=sum(L[i] for i in z)-8
        if abs(r)>1:continue
        i,j,k,l=z
        a=[base[0,0,i,k],base[0,1,i,l],base[1,0,j,k],base[1,1,j,l]]
        x,y,b=(block(*v) for v in list(zip(*a))[:3])
        if r:
            x=add(x,block(*(g[3 if r>0 else 4] for g in a)))
        out.append((bool(r),o*prod(weights[p] for p in z),x,y,b))
    return out


def grid(mats):
    f={(i,j):0 for i in range(5) for j in range(9-2*i)}
    g={(i,j):0 for i in range(4) for j in range(8-2*i)}
    for r,w,x,y,z in mats:
        t=g if r else f
        for i in range(4 if r else 5):
            v=add(x,y,i) if i else x
            for j in range(8-2*i if r else 9-2*i):
                if j:v=add(v,z)
                h=det(v)
                t[i,j]+=w*h*h
    unit=Q(2**16*49**2,(448*M)**4*464**2)
    return ({k:unit*v for k,v in f.items()},
            {k:unit*v/192 for k,v in g.items()})


def solve(a,b):
    z=[[Q(x) for x in r]+[Q(c)] for r,c in zip(a,b)]
    n=len(z)
    assert all(len(r)==n+1 for r in z)
    for j in range(n):
        k=next(k for k in range(j,n) if z[k][j])
        z[k],z[j]=z[j],z[k]
        z[j]=[x/z[j][j] for x in z[j]]
        for i in range(n):
            if i==j:continue
            z[i]=[x-z[i][j]*y for x,y in zip(z[i],z[j])]
    return [r[-1] for r in z]


def poly(data,n):
    # Coefficients of x^(2i) y^(2j) t^(2n-2i-2j), symmetric in x,y.
    exp=[(i,j) for i in range(n+1) for j in range(min(n-i,i)+1)]
    a=[[(1 if i==j else 1+0)*u**(2*j)*s**(2*n-2*i-2*j)
        +(u**(2*i)*s**(2*n-2*i-2*j) if i!=j else 0)
        for i,j in exp] for u,s in data]
    c=solve(a,list(data.values()))
    assert all(sum(x*y for x,y in zip(r,c))==b for r,b in zip(a,data.values()))
    out=[[None]*(n-i+1) for i in range(n+1)]
    for (i,j),x in zip(exp,c):out[i][j]=out[j][i]=x
    return out


def evaluate(z,x,y,t,d=0):
    n=len(z)-1
    return sum(a*x**(2*i)*y**(2*j)*comb(2*(n-i-j),d)*t**(2*(n-i-j)-d)
               for i,r in enumerate(z) for j,a in enumerate(r) if 2*(n-i-j)>=d)


def analyze(f,g,x,y,t):
    b=[evaluate(f,x,y,t,d) for d in range(17)]
    c=[v/b[0] for v in b]
    mu=c[1]/16
    w=evaluate(g,x,y,t)/b[0]
    alpha=(c[2]-384*w)/120
    defect=mu**2-alpha
    return b[0],mu,w,defect,c


def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    setup()
    count=signs()
    a,b=grid(store_matrices(tables(),rotations()))
    f,g=poly(a,8),poly(b,7)
    print('mass',f,flush=True)
    print('second',g,flush=True)
    y=Q(4,9)
    s=Q(8,5)
    m,mu,w,d,c=analyze(f,g,1,y,s)
    assert m==Q(17799489994220166158103384203306761,237791439639953350982666015625)
    assert w==Q(52238850115307576108292610858125,6472541816080060421128503346657004)
    assert mu==Q(6469136839787423418910273724535960,17799489994220166158103384203306761)
    assert d==Q(5224154119071416099859755033862165179530039936361804392383424981875,
                316821844054343810692405691425766712633789437223081849692087068311121)
    p=d/mu**2
    m0=mu*(1-p)
    L=[c[0]]+[(1-p)*a for a in c[1:]]
    twisted=[sum(a*comb(16-k,j-k)*(-m0)**(j-k) for k,a in enumerate(L[:j+1]))
             for j in range(17)]
    assert twisted[0]==1 and twisted[1]==0 and twisted[2]==384*(1-p)*w
    assert -Q(1601,1000)<twisted[3]<-Q(8,5)
    path=ROOT/'receipts/37_profiles.json'
    path.parent.mkdir(exist_ok=True)
    z=dict(grid_sizes=[len(a),len(b)],odd_products=count,mass=f,variance=g,
           mass_at_example=m,mean=mu,unit=w,deficit=d,
           line_fraction=p,center=m0,centered_coefficients=twisted,
           controls=['one-sided correction leaves a nonzero cubic'])
    path.write_text(json.dumps(z,default=str,indent=2)+'\n')
    print('37 exact radial profiles passed',float(twisted[3]))


if __name__=='__main__':main()
