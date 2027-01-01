#!/usr/bin/env python3
"""Weighted traces on regular graph reductions, without a geometric isogeny."""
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


def adj(a):
    n=len(a)
    b=eye(n)
    for k in range(1,n+1):
        h=mm(a,b)
        t,u=divmod(-sum(h[i][i]for i in range(n)),k)
        assert not u
        if k<n:b=add(h,times(t,eye(n)))
    b=times((-1)**(n-1),b)
    t*=(-1)**n
    assert t and mm(a,b)==times(t,eye(n))
    return t,b


def det(a):
    if not a:return 1
    return sum((-1)**i*x*det([r[:i]+r[i+1:]for r in a[1:]])
               for i,x in enumerate(a[0])if x)


def wedge(a):
    return [det([list(v)for v in zip(*(cols[i]for i in z))])
            for cols in [tr(a)]for z in combinations(range(8),len(a))]


def trace(a):
    return sum(a[i][i]for i in range(len(a)))


def equal_mass(a):
    # The Hessian of det(C+tS)^2 at zero and the returning pairing.
    for h in c5:
        x=anti(h,a)
        q=inner(x,x)-trace(x)**2
        y=mm(h,a)
        s=4*trace(y)**2-2*trace(mm(y,y))
        assert q==2*inner(a,a)-s


def basis(v):
    rows=[]
    for y in v:
        z=rows+[y]
        if det(mm(z,tr(z))):rows=z
    return rows


def main():
    B=block([[O4,K,L],[tr(K),O4,K],[tr(L),tr(K),O4]])
    U=block([[I4,O4],[O4,I4],[I4,I4]])
    def corner(p):
        x=add(times(25,bd([T[i]for i in p])),times(3,B))
        d,y=adj(x)
        z=mm(y,U)
        t=mm(tr(U),z)
        equal_mass(t)
        return x,d,z,t
    # The labels at each level are taken from the original site.
    start=[0,0,0]
    data={k:[]for k in range(1,4)}
    a,d,z,t=corner(start)
    neg=False
    for j in [[1,0,0],[14,0,0],[1,4,0],[1,4,6],[13,8,0]]:
        b,e,w,h=corner(j)
        v=basis(add(b,a,-1))
        r=len(v)
        assert 1<=r<=3
        assert add(times(e,t),times(d,h),-1)==mul(tr(z),add(b,a,-1),w)
        n=0
        for q in [[],[eye(12)[2]],[eye(12)[6]],[eye(12)[9],eye(12)[3]]]:
            if r+len(q)>4:continue
            m=r+len(q)
            left=wedge(mm(v+q,z))
            right=wedge(mm(v+q,w))
            if not any(left):
                assert not any(right)
                continue
            assert any(right)
            n+=1
            # Unscaled alpha is adj(X)U/d. Test the signed top wedge on one side.
            assert [x*e**(m-1)for x in left]==[x*d**(m-1)for x in right]
            i=next(i for i,x in enumerate(left)if x)
            dl=Q(left[i],d**m)
            dr=Q(right[i],e**m)
            assert d*d*dl*dl==e*e*dr*dr
            neg|=abs(d)*dl*dl!=abs(e)*dr*dr
        assert n
        rays=mm(v,z)
        assert det(mm(rays,tr(rays)))>0
        data[r].append(dict(end=j,extra_tests=n-1,det_ratio=str(Q(d,e))))
    assert neg and all(data.values())
    # An actual pair of independent directions may collapse under restriction.
    v=eye(12)[:1]+eye(12)[4:5]
    u=block([[I4,O4],[I4,O4],[O4,I4]])
    assert det(mm(v,tr(v)))and not any(wedge(mm(v,u)))
    bad=add(c5[0],times(2,c5[1]))
    z=anti(c5[0],bad)
    assert inner(z,z)-trace(z)**2!=2*inner(bad,bad)-4*trace(mm(c5[0],bad))**2
    out=dict(changes=data,axes=5,rejected=['absolute determinant without squaring',
            'injectivity after collapsing directions','drop the matrix-square Hessian term'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/62_trace.json').write_text(json.dumps(out,indent=2)+'\n')
    print('tests by spatial rank',[sum(1+y['extra_tests']for y in x)for x in data.values()])


if __name__=='__main__':
    main()
