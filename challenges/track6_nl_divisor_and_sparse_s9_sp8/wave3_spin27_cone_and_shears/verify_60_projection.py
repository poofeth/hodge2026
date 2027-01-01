#!/usr/bin/env python3
"""Three and four input sites, graph reduction, lifted directions and spectrum."""
from fractions import Fraction as Q
from itertools import combinations, product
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
I4=eye(4)
O4=times(0,I4)
c=[word(w) for w in ['XI','ZI','JJ']]
K=word('JX')
L=word('JZ')
order=[2*i+j for j in range(2) for i in range(4)]


def reorder(v):
    return [[v[i][j]for j in order]for i in order]


c5=list(map(reorder,C))


def block(a):
    return [sum(r,[])for row in a for r in zip(*row)]


def bd(seq):
    n=len(seq[0])
    return block([[v if i==j else times(0,eye(n))for j in range(len(seq))]for i,v in enumerate(seq)])


def anti(h,t):
    a=mm(h,t)
    return add(a,tr(a))


def mul(x,*args):
    for y in args:x=mm(x,y)
    return x


P=1000003


def rank(rows):
    pivots={}
    for row in rows:
        row=[int(q)%P for q in row]
        while any(row):
            i=next(i for i,y in enumerate(row)if y)
            if i not in pivots:
                pivots[i]=[z*pow(row[i],-1,P)%P for z in row]
                break
            row=[(a-b*row[i])%P for a,b in zip(row,pivots[i])]
    return len(pivots)


def inv(m):
    v=[r+q for r,q in zip(m,eye(len(m)))]
    for j in range(len(m)):
        i=next((i for i in range(j,len(m))if v[i][j]%P),None)
        if i is None:return None
        v[i],v[j]=v[j],v[i]
        c=pow(v[j][j],-1,P)
        v[j]=[a*c%P for a in v[j]]
        for k in range(len(m)):
            if j!=k and v[k][j]:
                v[k]=[(x-v[k][j]*y)%P for x,y in zip(v[k],v[j])]
    return [v0[len(m):]for v0 in v]


def rem(a):
    return [[x%P for x in row]for row in a]


def same(a,b):
    return rem(a)==rem(b)


def spectral(m):
    for x in m:
        assert mm(x,x)==eye(len(x))
    for a,b in combinations(m,2):
        assert not any(map(any,anti(a,b)))
    n=len(m[0])
    i=eye(n)
    z=times(0,i)
    j=block([[z,i],[times(-1,i),z]])
    # The coefficient on t uses x^2-y^2, the others use the anticommutators.
    forms=[block([[i,z],[z,times(-1,i)]])]+[block([[z,r],[r,z]])for r in m]
    a=[mm(j,h)for h in forms]
    for x in a:assert mm(x,x)==eye(2*n)
    for x,y in combinations(a,2):assert not any(map(any,anti(x,y)))
    if n==4:
        bad=block([[i,z],[z,i]])
        assert mm(mm(j,bad),mm(j,bad))!=eye(2*n)
    return len(a)


def stack(u):
    return [[v[i][j] for v in u]for i in range(8)for j in range(i,8)]


def plucker(a):
    # Symmetric products of columns of n by d matrices.
    return [[(a[i][u]*a[j][v]+a[i][v]*a[j][u])%P
             for j in range(len(a)) for i in range(j+1)]
            for v in range(len(a[0])) for u in range(v+1)]


def check(m,tuples,base,draw,expected):
    n=4*m
    cov=[]
    quadratic=[]
    h0=0
    min_rank=8
    comparisons=0
    free=[]
    for i in range(2*n):
        e=eye(2*n)[i]
        if rank(base+free+[e])>len(base)+len(free):free.append(e)
    for ind in tuples:
        raw=[T[i]for i in ind]
        a,b,v=draw(raw)
        # a,b are 12 times the source x and y graph rows up to common scaling.
        assert same(mul(bd(raw),a),times(12,b))
        u=a+b
        for w in base:
            assert all(sum(t*x for t,x in zip(y,w))%P==0 for y in tr(u))
        quadratic+=plucker(mm(free,u))
        out=[anti(d,v) for d in c5]
        loc=[]
        for i in range(m):
            h=a[4*i:4*i+4]
            j=b[4*i:4*i+4]
            for d in c:
                g=mul(tr(h),d,j)
                loc.append(add(g,tr(g)))
        cov.extend(stack(loc+out))
        for i,j in combinations(range(m),2):
            t=a[4*i:4*i+4]+a[4*j:4*j+4]
            min_rank=min(min_rank,rank(t))
        labels=set()
        for i in range(m):
            h=a[4*i:4*i+4]
            assert rank(h)==4
            for y in T:
                ch=add(y,raw[i],-1)
                if rank(ch)!=1:continue
                vec=next(row for row in ch if any(row))
                w=mm([vec],h)[0]
                f=pow(next(t for t in w if t%P),-1,P)
                tag=tuple(t*f%P for t in w)
                assert tag not in labels
                labels.add(tag)
                comparisons+=1
        h0+=1
    d=3*m
    r=rank([u[:d]for u in cov])
    rr=rank(cov)
    rank_sym=rank(quadratic)
    req=(n+8)*(n+9)//2-m
    assert rank_sym==req
    assert r==d and 5+r-rr==expected
    assert rank([u[:d+expected]for u in cov])==d
    assert rank([u[:d+expected+1]for u in cov])==d+1
    assert rank([u[:d]+[u[d]+u[-1]]for u in cov])==d+1
    return dict(sites=m,minimum_pair_rank=min_rank,distinct_step_checks=comparisons,tuples=h0,quadratic_rank=rank_sym,local_columns=r,
                augmented_rank=rr,output_directions=5+r-rr)


def three():
    # X=diag(S)+B/100, a=X^{-1}U. Block norm of B is at most 2.
    z=O4
    B=block([[z,K,L],[tr(K),z,K],[tr(L),tr(K),z]])
    U=block([[I4,z],[z,I4],[I4,I4]])
    A=block([[I4,I4,times(-1,I4)]])
    assert not any(map(any,mm(A,U)))
    for d,h in zip(c,c5):
        y=bd([d]*3)
        assert not any(map(any,anti(y,B))) and mm(y,U)==mm(U,h)
    base=[row+right for row,right in zip(mm(A,B),times(100,A))]
    assert rank(base)==4
    assert Q(2,98)*2< Q(1,2)
    def draw(raw):
        m=add(times(100,bd(raw)),times(12,B))
        a=times(1200,mm(inv(m),U))
        v=mm(tr(U),a)
        return rem(a),rem(mm(bd(raw),times(pow(12,-1,P),a))),rem(v)
    return check(3,grid(3),base,draw,3)


def grid(m):
    import random
    rng=random.Random(333)
    return [[rng.randrange(48) for i in range(m)]for j in range(14)]


def four():
    # Two full critical pairs. Rotate the second projection in its two complex coordinates.
    B=c5[3]
    A=add(times(3,c[0]),add(times(4,c[1]),times(-5,c[2])))
    assert mm(A,A)==times(50,I4)
    # Cayley coordinates 1,2,3 in the unit quaternions.
    h=add(word('JII'),add(times(2,word('ZIJ')),times(3,word('XIJ'))))
    G=add(times(-13,I),times(2,h))
    assert mm(tr(G),G)==times(225,I)
    G=rem(times(pow(15,-1,P),G))
    for h in c5[:4]:
        assert same(mm(G,h),mm(h,G))

    U=I+G
    left=bd([block([[times(5,I4),O4],[O4,I4]])]*2)
    right=bd([block([[times(-2,A),O4],[O4,O4]])]*2)
    # The graph row normalization is 1/15 on first sites and 1 on seconds.
    d=bd([block([[times(pow(15,-1,P),I4),O4],[O4,I4]])]*2)
    l=rem(mm(d,left))
    r=rem(mm(d,right))
    assert same(add(mm(tr(l),l),mm(tr(r),r)),eye(16))
    Z=bd([B,B])
    elim=I
    ann=block([[elim,tr(times(-1,G))]])
    assert same(mm(ann,U),times(0,I))
    base=[x+y for x,y in zip(mm(ann,add(mm(Z,l),r,-1)),mm(ann,add(mm(Z,r),l)))]
    assert rank(base)==8
    def draw(raw):
        x=times(12,eye(16))
        y=bd(raw)
        s=rem(add(mm(l,x),mm(r,y)))
        t=rem(add(mm(l,y),mm(r,x),-1))
        k=inv(add(t,mm(Z,s)))
        q=rem(mm(k,U))
        v=rem(add(times(2,B),mul(tr(U),s,q),-2))
        return rem(mm(x,q)),rem(mm(y,q)),v
    steps=[]
    for v in T:
        y=[]
        for w in T:
            delta=add(v,w,-1)
            if rank(delta)==1:y.append(next(t for t in delta if any(t)))
        steps.append(y)
    assert sum(map(len,steps))==288
    def corner(a):
        return [q[:8]for q in a[:8]]
    def normalize(v):
        norm=pow(next(t for t in v if t%P),-1,P)
        return tuple(t*norm%P for t in v)
    l0=corner(l)
    r0=corner(r)
    rays=set()
    num=0
    for i,j in product(range(48),repeat=2):
        y=bd([T[i],T[j]])
        s=add(times(12,l0),mm(r0,y))
        t=add(mm(l0,y),times(12,r0),-1)
        q=inv(add(t,mm(B,s)))
        assert q is not None
        for a,h in [(i,q[:4]),(j,q[4:])]:
            for step in steps[a]:
                rays.add(normalize(mm([step],h)[0]))
                num+=1
    assert num==27648
    second={normalize(mm([v],G)[0])for v in rays}
    assert not rays.intersection(second) and len(rays)==len(second)
    same_side={normalize(mm([v],I)[0])for v in rays}
    assert rays.intersection(same_side)==rays
    z=check(4,grid(4),base,draw,4)
    z.update(corners=48**4,directed_each=num,rays_each=len(rays),
             shared=len(rays.intersection(second)))
    return z


def main():
    assert all(P%k for k in range(2,1001))
    assert spectral(c)==4 and spectral(c5)==6
    a=three()
    b=four()
    out=dict(site_quadrics=4,active_tests=5,prime=P,
             three=a,four=b,rejected=['changed sign on site quadratic',
                        'extra independent active direction','add fifth to first',
                       'reuse the first pair projection without rotating'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/60_projection.json').write_text(json.dumps(out,indent=2)+'\n')
    print(a,b)


if __name__=='__main__':
    main()
