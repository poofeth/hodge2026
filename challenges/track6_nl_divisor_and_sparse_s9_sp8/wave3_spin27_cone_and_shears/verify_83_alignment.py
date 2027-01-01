#!/usr/bin/env python3
"""Rigidity of the scalar assignment on aligned copies, and a two-slot square."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from math import gcd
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
I4=eye(4)
O4=times(0,I4)
D=add(add(word('XI'),word('ZI')),word('JJ'))
K=word('JX')
order=[2*i+j for j in range(2) for i in range(4)]


def block(a,b,c,d):
    return [x+y for x,y in zip(a,b)]+[x+y for x,y in zip(c,d)]


def alt(a):
    return [[a[i][j] for j in order] for i in order]


MOD=1009
UPPER=[(i,j) for i in r8 for j in range(i,8)]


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


U=alt(P)
W=mm(word('IJ'),D)
F=add(word('JJ'),word('XI'),-1)


def inv_mod(m):
    a=[[x%MOD for x in row]+v for row,v in zip(m,I)]
    for k in r8:
        p=next(i for i in range(k,8) if a[i][k])
        a[p],a[k]=a[k],a[p]
        z=pow(a[k][k],-1,MOD)
        v=[x*z%MOD for x in a[k]]
        for i in r8:
            if k!=i and a[i][k]:
                z=a[i][k]
                a[i]=[(x-z*y)%MOD for x,y in zip(a[i],v)]
        a[k]=v
    return [r[8:] for r in a]


def labels():
    out=[]
    for t,y in product(T,repeat=2):
        a=add(times(12,W),mm(F,t),-1)
        b=add(times(12,F),mm(W,t))
        w=block(a,O4,O4,times(12,I4))
        v=block(b,times(12,K),mm(tr(K),a),y)
        p=add(U,mm(w,inv_mod(v)),-2)
        assert not any(z%MOD for r in add(mm(add(U,p,-1),v),w,-2) for z in r)
        out.append([[x%MOD for x in r] for r in p])
    return out


def flags():
    rows = range(len(T))
    levels = [2+sum(t[i][i] for i in range(4))//24 for t in T]
    assert all(mm(a,a)==times(144,I4) and a==tr(a) for a in T)
    hs = [add(times(12,I4),a) for a in T]
    edges = [(i,j) for i,j in product(rows,repeat=2) if levels[j]==levels[i]+1 and
              mm(hs[i],hs[j])==times(24,hs[i])]
    assert len(edges)==144
    assert all((levels[i]==0 or any(b==i for a,b in edges)) and
               (levels[i]==4 or any(a==i for a,b in edges)) for i in rows)
    assert levels[0]==4 and levels[-1]==0
    full = [(48*i+k,48*j+k) for k in rows for i,j in edges]
    full.extend((48*k+i,48*k+j) for k in rows for i,j in edges)
    return full


def forms(i):
    t,y = T[i//48], T[i%48]
    z = add(times(12,W),mm(F,t),-1)
    x = add(times(12,F),mm(W,t))
    return (block(z,O4,O4,times(12,I4)),block(x,times(12,K),mm(tr(K),z),y),
            block(times(5,t),O4,O4,y))


def exact_label(i):
    z,x,_ = forms(i)
    n = 8
    h = [u+v for u,v in zip(x,[r[:] for r in I])]
    for j in r8:
        l = next(i for i in range(j,n) if h[i][j])
        h[l], h[j] = h[j], h[l]
        t = h[j][j]
        r = h[j] = [Q(v,t) for v in h[j]]
        for k in r8:
            if k!=j:
                t = h[k][j]
                h[k] = [v-t*y for v,y in zip(h[k],r)]
    a = add(U,mm(z,[r[8:] for r in h]),-2)
    assert a==tr(a) and mm(add(U,a,-1),x)==times(2,z)
    return a


def rank(a):
    # Fraction-free elimination, only eight columns in this use.
    b = {}
    for v in a:
        z = v[:]
        for i,x in enumerate(z):
            if z[i]:
                if i not in b:
                    b[i] = z
                    break
                z = [q*b[i][i]-z[i]*w for q,w in zip(z,b[i])]
    return len(b)


def scalar():
    data = list(map(forms, range(2304)))
    vs = labels()
    g = flags()
    flat = [tuple(y[i][j] for i,j in UPPER) for y in vs]
    assert len(set(flat))==2304
    # X_i^t (V_j-V_i) X_j / 2, computed before division.
    bad = 0
    for i,j in g:
        b,x,m = data[i]
        d,y,n = data[j]
        p = add(mm(tr(b),y),mm(tr(x),d),-1)
        assert p==times(12,add(n,m,-1)) and rank(p)==1
        bad += int(p!=times(12,block(add(T[j//48],T[i//48],-1),O4,O4,
                                       add(T[j%48],T[i%48],-1))))
    r = rank_mod([[z-y for z,y in zip(flat[j],flat[i])] for i,j in g])
    assert r==36 and bad==len(g)//2
    # A matched zero at the common vertex, and eight independent
    # linear conditions on two apparent translation parameters.
    h = [row for i,j in g for row in add(vs[i],vs[j],-1)]
    assert rank_mod(h)==8
    return dict(corners=len(flat),ascending_edges=len(g),prime=MOD,
                difference_span=r,parameter_identification_rank=8,
                scalar_assignment_dimension=16,wrong_first_multiplier_failures=bad)


def collision():
    p,q,s,t,r,z=681,1676,749,1217,461,1203
    a,b,c,d,e,f=map(exact_label,[p,q,s,t,r,z])
    assert add(a,b)==add(c,d)
    assert not {p,q}&{s,t,r,z}
    assert [rank(add(i,j,-1)) for i in (a,b) for j in (c,d,e,f)]==[3,3,4,4]*2
    steps = [add(e,c,-1),add(f,d,-1)]
    assert [rank(k) for k in steps]==[1,1]
    assert rank(add(*steps))==2
    def mat(u):
        return mm(u,u)
    jump = add(add(mat(a),mat(b)),add(mat(c),mat(d)),-1)
    assert any(map(any,jump))
    # In the physical line algebra the two routes use the same labels
    # and opposite products. Reverse one edge sign as a control.
    g = set(flags())
    assert all((i,j) in g or (j,i) in g for i,j in [(s,r),(t,z)])
    def direction(m):
        row=next(row for row in m if any(row))
        from math import lcm
        l=lcm(*(x.denominator for x in row))
        v=[int(x*l) for x in row]
        w=gcd(*v)
        return [x//w for x in v]
    u,v=map(direction,steps)
    assert rank([u,v])==2
    def path(x,y):
        return [x[i]*y[j]-x[j]*y[i] for i in r8 for j in range(i+1,8)]
    x,y=path(u,v),path(v,u)
    assert any(x) and all(i+j==0 for i,j in zip(x,y)) and any(i-j for i,j in zip(x,y))
    # A wrong corner substituted at the shared source breaks the coincidence.
    assert add(a,b)!=add(c,f)
    return dict(source=[[p,q],[s,t]],other_corners=[[r,t],[s,z],[r,z]],
                individual_spatial_ranks=[[4,3],[3,4]],total_spatial_ranks=[1,1,2],
                directions=[u,v],wedge_squared=sum(k*k for k in x),
                separate_square_jump_rank=rank(jump),separate_square_jump00=jump[0][0])


def main():
    out = dict(scalar=scalar(),two_slot=collision(),
               rejected=['wrong first block graph multiplier',
                         'wrong corner in the additive coincidence','one path sign reversed'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/83_alignment.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
    print(out)


if __name__=='__main__':
    main()
