#!/usr/bin/env python3
"""Normalize a translated family of reflection slopes.

Check the shift restriction on all Pauli axes and both compressed equations
on two noncoordinate flags. Integer and rational arithmetic only.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
N = range(8)


def word(name):
    z = [[1]]
    for s in name:
        a = dict(I=[[1,0],[0,1]],X=[[0,1],[1,0]],J=[[0,1],[-1,0]],Z=[[1,0],[0,-1]])[s]
        z = [[x*y for x in r for y in q] for r in z for q in a]
    return z


I = word('III')
C = [word(s) for s in ('XII','ZII','JJI','JXJ','JZJ')]


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def tr(a):
    return list(map(list,zip(*a)))


def mm(a,b,*others):
    t = tr(b)
    r = [[dot(p,q) for q in t] for p in a]
    return mm(r,*others) if others else r


def scale(a,t):
    return [[t*x for x in p] for p in a]


def add(a,b,t=1):
    return [[x+t*y for x,y in zip(p,q)] for p,q in zip(a,b)]


def solve(a):
    # Determinant and inverse by pivoted row reduction.
    h = len(a)
    z = [list(map(Q,r))+[int(i==j) for j in range(h)] for i,r in enumerate(a)]
    d = 1
    for i in range(h):
        j = next(j for j in range(i,h) if z[j][i])
        if j != i:
            z[i], z[j] = z[j], z[i]
            d = -d
        d *= z[i][i]
        z[i] = [t/z[i][i] for t in z[i]]
        for j in range(h):
            if i!=j and z[j][i]:
                z[j] = [t-z[j][i]*v for t,v in zip(z[j],z[i])]
    return d,[p[h:] for p in z]


def restrict(g,l):
    # l contains independent row vectors spanning the subspace.
    if not l:
        return scale(I,0),Q(1)
    gi,a = solve(mm(l,g,tr(l)))
    return mm(tr(l),a,l),gi/solve(mm(l,tr(l)))[0]


def shift_axes():
    # <{P,C_j}, B> on symmetric words B of trace zero.
    sy = [word(p) for p in product('IXJZ',repeat=3) if p.count('J')%2==0]
    assert len(sy)==36
    def residual(m):
        v = []
        for a in C:
            z = add(mm(m,a),mm(a,m))
            z = add(z,I,-Q(sum(z[i][i] for i in N),8))
            v += sum(z,[])
        return v
    a = list(map(residual,sy))
    assert [p for p,h in zip(sy,a) if not any(h)] == [p for p in sy if p in C]
    assert all(dot(r,s)==0 for r,s in combinations(a,2))
    assert dot(a[0],a[0]) and not any(residual(C[2]))
    assert any(residual(add(C[2],word('IIX'))))
    return len(sy),sum(bool(dot(r,r)) for r in a)


def flag(shift,other,seed):
    u = Q(24,25)
    c = 1-u*u
    T = add(scale(I,Q(4,5)), shift,-Q(3,5))
    ti = solve(T)[1]
    g,gi = mm(T,T),mm(ti,ti)
    assert g == add(I,shift,-u) and mm(g,gi)==I
    axes = [(shift,shift,u)]+[(p,scale(p,Q(25,7)),0) for p in other]
    for p,q,s in axes:
        assert mm(T,q,T)==add(p,I,-s)
        assert scale(mm(ti,q,ti),c)==add(p,I,s)
    b = [[int(i==j)+(i+seed+2*j)%5-2 if i>=j else 0 for j in N] for i in N]
    for i in N:
        b[i][i]=1
    dual = tr(solve(b)[1])
    data = []
    for k in range(9):
        l,r=b[:k],dual[k:]
        h,d=restrict(g,l)
        k0,e=restrict(gi,r)
        p = restrict(I,l)[0]
        assert add(p,restrict(I,r)[0])==I
        assert e==d/solve(g)[0]
        X,Y = mm(T,h),mm(ti,k0)
        P,N0 = mm(X,T),mm(Y,ti)
        assert add(P,N0)==I and mm(P,P)==P
        for f,q,s in axes:
            assert mm(X,add(f,I,-s),tr(X))==mm(P,q,P)
            assert mm(Y,add(f,I,s),tr(Y))==scale(mm(N0,q,N0),c)
        data.append((p,P,d,X,Y,d*d/c**k))
    seen_bad = 0
    for k in N:
        p,P,d,_,y,ru=data[k]
        q,Q0,e,x,_,rw=data[k+1]
        a=d/e
        D,D0=add(q,p,-1),add(Q0,P,-1)
        assert mm(x,D,tr(x))==scale(D0,a)
        assert mm(y,D,tr(y))==scale(D0,1/a)
        assert rw*a==ru/(c*a)
        assert mm(D,D)==D and mm(D0,D0)==D0
        seen_bad += int(e/c**(k+1)*a != d/c**k/(c*a))
    assert seen_bad>0 and data[0][-1]==data[-1][-1]==1
    return dict(determinant_ratios=[str(z[2]) for z in data],
                rank_multipliers=[str(z[-1]) for z in data],bad_unsquared_edges=seen_bad)


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    n,r=shift_axes()
    assert (n,r)==(36,31)
    q=add(scale(C[0],Q(3,5)),C[1],Q(4,5))
    y=add(scale(C[1],Q(3,5)),C[0],-Q(4,5))
    a=flag(q,[y,*C[2:]],1)
    b=flag(C[4],C[:4],3)
    # Exchanging the signs on one side changes a mean term.
    assert mm(q,q)==I and add(q,I,Q(24,25))!=add(q,I,-Q(24,25))
    z = dict(independent_symmetric_axes=n,shift_condition_rank=r,
             permitted_dimension=n-r,shift='24/25',flags=[a,b],
             compressed_equations=2*9*5*2,edge_checks=16,
             controls=['off-Clifford symmetric shift','unsquared determinant',
                       'changed sign on the complementary block'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/22_shift.json').write_text(json.dumps(z,indent=2)+'\n')
    print('22 reflection normalization passed',r,a['bad_unsquared_edges'],b['bad_unsquared_edges'])


if __name__ == '__main__':
    main()
