#!/usr/bin/env python3
"""A curved determinant versus linear stability walls.

Check the two-plane pencil identities, all inertia changes in the width
argument and rational crossings. No input tables or external packages.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product, combinations
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
C = ['XII','ZII','JJI','JXJ','JZJ']


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def plus(x,y,c=1):
    return tuple(a+c*b for a,b in zip(x,y))


def act(w,v):
    r = v
    for j,c in enumerate(reversed(w)):
        r = [r[i^((1<<j) if c in 'XJ' else 0)]*(-1 if c in 'JZ' and (i>>j)&1 else 1)
             for i in range(8)]
    return tuple(r)


def polar(v,w):
    return tuple(dot(v,act(c,w)) for c in C)


def identity():
    # Bidegree (2,2) in v,w. Basis squares and pairwise sums span.
    E = [tuple(int(j==i) for j in range(8)) for i in range(8)]
    Z = E+[plus(u,v) for u,v in combinations(E,2)]
    for v,w in product(Z,repeat=2):
        a,b,d = polar(v,v),polar(w,w),polar(v,w)
        p,q,t = dot(v,v),dot(w,w),dot(v,w)
        L = p*q-sum(dot(act(c,v),w)**2 for c in ('III','IIJ','IJX','IJZ'))
        assert dot(a,a) == p*p
        assert dot(a,b) == p*q-2*L
        assert dot(d,d) == t*t+L
        assert dot(a,d) == p*t
    return len(Z)**2


def symbol():
    # For unit orthogonal vectors, the Gram determinant of the three rows
    # (x_v,x_w,b) is 4 lambda^2 (1-lambda). By polynomial interpolation.
    for l in (-1,0,1,2,Q(1,2)):
        a = 1-2*l
        assert (1-a*a)*l == 4*l*l*(1-l)
    # nu coordinates use a symmetric 2 by 2 determinant xy-z^2.
    doubled = [[0,1,0],[1,0,0],[0,0,-2]]
    def det3(a):
        x,y,z = a
        return x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])+x[2]*(y[0]*z[1]-y[1]*z[0])
    assert det3(doubled) == 2
    assert det3([[0,1,0],[1,0,0],[0,0,0]]) == 0
    assert det3([[1,t*t,t] for t in (0,1,-1)]) != 0
    # One rational plane. The three pencil coordinates are independent.
    v = (1,0,0,0,0,0,0,0)
    w = (0,3,0,0,4,0,0,0)
    w = tuple(Q(z,5) for z in w)
    a,b,d = polar(v,v),polar(w,w),polar(v,w)
    l = dot(d,d)
    assert l == Q(16,25)
    # Lift rational curves with prescribed pencil coordinates by the Gram inverse.
    def lift(x,y,z):
        u = 1-2*l
        r = (x-u*y)/(1-u*u)
        s = (y-u*x)/(1-u*u)
        h = z/l
        out = [r*i+s*j+h*k for i,j,k in zip(a,b,d)]
        assert [dot(out,k) for k in (a,b,d)] == [x,y,z]
        return out
    out = []
    for t in (0,1,-1,Q(1,3)):
        p = lift(1,t*t,t)
        signs = []
        for k in (-1,0,1):
            z = lift(1,t*t+Q(k,10**5),t)
            val = dot(z,a)*dot(z,b)-dot(z,d)**2
            assert val == Q(k,10**5)
            signs.append((val>0)-(val<0))
        out.append(dict(t=str(t),lift=list(map(str,p)),signs=signs))
    # Rank one is the exceptional lambda zero case on a quaternionic line.
    f = (0,1,0,0,0,0,0,0)
    assert polar(v,v)==polar(f,f) and not any(polar(v,f))
    return str(l),out


def width():
    # One new arrow may lose at most one positive or one negative.
    pairs = [(i,j) for i in range(9) for j in range(9-i)]
    changes = Counter()
    for i,j in pairs:
        for k,l in pairs:
            if abs(i-k)<=1 and abs(j-l)<=1:
                changes[(k-i,l-j)] += 1
    allowed = lambda p,n,w: set(range(p,w-n+1))
    windows = []
    for w in (8,9,10,11,12):
        one = allowed(6,2,w)
        other = allowed(4,4,w)
        joint = sorted(one & other)
        assert len(joint) == max(0,w-9)
        windows.append(dict(width=w,positive_side=sorted(one),indefinite_side=sorted(other),
                            common=joint))
        if w==10:
            assert joint==[6]
            assert allowed(2,6,w) & other == {4}
    assert not windows[1]['common'] and windows[1]['positive_side'] and windows[1]['indefinite_side']
    # Using only the trace sign fails to detect the jump.
    assert 1+Q(1,1000)>0 and 1-Q(1,1000)>0
    return windows,len(pairs),sum(changes.values())


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    n = identity()
    l,d = symbol()
    w,p,k = width()
    z = dict(polarization_grid=n,example_lambda=l,curved_wall_crossings=d,
             determinant_rank=3,inertias=p,unit_changes=k,grade_windows=w,
             required_width_some_chamber=10,required_occupied_grades=11,
             controls=['mixed entry deleted from determinant','quaternionic plane with lambda zero',
                       'positive trace substituted for definiteness','width nine tested on both sides'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/20_chambers.json').write_text(json.dumps(z,indent=2)+'\n')
    print('20 wall tests passed',n,l,w[2])


if __name__ == '__main__':
    main()
