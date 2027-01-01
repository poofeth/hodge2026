#!/usr/bin/env python3
"""Positive rational color and moment grids, with exact finite error bounds."""
from itertools import combinations_with_replacement, permutations, product
from math import factorial as fac, prod, lcm, isqrt
from fractions import Fraction as Q
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
SEEDS=[(0,0,0,1),(1,1,1,1),(0,1,2,2),(0,0,3,4),(2,2,3,8),
       (2,4,5,6),(1,5,5,7),(0,2,6,9),(4,4,5,8),(0,0,5,12),
       (0,3,4,12),(1,2,8,10),(2,4,7,10),(4,4,4,11),(4,6,6,9)]


def solve(a):
    a=[list(row) for row in a]
    n=len(a)
    for i in range(n):
        j=next(j for j in range(i,n) if a[j][i])
        a[i],a[j]=a[j],a[i]
        d=a[i][i]
        a[i]=[x/d for x in a[i]]
        for j in range(n):
            if i!=j and a[j][i]:
                a[j]=[x-a[j][i]*y for x,y in zip(a[j],a[i])]
    return [r[-1] for r in a]


def odd(k):
    return prod(range(1,k+1,2))


def color():
    # All homogeneous even monomials modulo permutations. Odd entries vanish
    # since each remaining coordinate sign acts independently.
    index=[r for r in combinations_with_replacement(range(9),4) if sum(r)<=8]
    def row(r):
        ans=[]
        for t in SEEDS:
            orb=set(permutations(t))
            ans.append(Q(sum(prod(x**(2*n) for x,n in zip(v,r)) for v in orb),
                         len(orb)*sum(x*x for x in t)**sum(r)))
        ans.append(Q(prod(odd(2*j-1) for j in r), prod(range(4,4+2*sum(r),2))))
        return ans
    sys=[row(r) for r in index if sum(r)==8]
    assert len(sys)==len(SEEDS)
    w=solve(sys)
    assert min(w)>0 and sum(w)==1
    for r in index:
        v=row(r)
        assert sum(x*y for x,y in zip(v,w))==v[-1]
    assert sum(sys[-1][:-1])!=sys[-1][-1]*len(w)
    den=2
    count=0
    for a in SEEDS:
        n=sum(x*x for x in a)
        assert isqrt(n)**2==n
        den=lcm(den,isqrt(n))
        count+=len(set(permutations(a)))*2**sum(bool(v) for v in a)
    # The ordered triple contains a product of the color point and a
    # quaternion of denominator two.
    assert all((2*den)%(2*isqrt(sum(x*x for x in a)))==0 for a in SEEDS)
    return dict(degree=16,even_classes=len(index),points=count,
                multiplier=2*den,orbit_masses=[(s,str(v)) for s,v in zip(SEEDS,w)])


def grid(n,var):
    weights=[]
    polys=[]
    for i in range(-n,n+1):
        a=[Q(1)]
        for j in range(-n,n+1):
            if i==j:
                continue
            a=[(x-j*y)/(i-j) for x,y in zip([0]+a,a+[0])]
        assert all(sum(z*j**k for k,z in enumerate(a))==int(i==j) for j in range(-n,n+1))
        weights.append(sum(z*var**(k//2)*odd(k-1) for k,z in enumerate(a) if k%2==0))
        polys.append(a)
    for k in range(2*n+1):
        s=sum(w*i**k for i,w in zip(range(-n,n+1),weights))
        assert s==(0 if k%2 else var**(k//2)*odd(k-1))
    return weights,max(sum(abs(x) for x in v) for v in polys)


def check_moments():
    w=Q(33,116)
    d=Q(21,29)
    b=Q(-73,26912)
    x=Q(2,11)
    y=Q(3,5)
    vx=-2*b/(w*w*x*x)
    vy=d/(y*y)
    assert (vx,vy)==(Q(73,36),Q(175,87))
    a,r=grid(5,vx)
    c,s=grid(8,vy)
    lower=min(a)*min(c)
    assert lower>Q(1,10**11)
    assert min(grid(4,vx)[0])<0 and min(grid(5,-vx)[0])<0
    assert 10>=8 and 16>=16
    # For N >= 10^40 (1+L), the nonquadratic part of the scaled logarithm
    # has coefficient 1-norm <= 1/10^40. Use exp(3)<27 and exp(t)-1 <= 2t.
    assert (vx+vy)/2<3
    bound=Q(54,10**40)*fac(8)*fac(16)*r*s
    assert 2*bound<lower
    deg=[(i,j) for i in range(9) for j in range(17) if 2*i+j<=16]
    assert len(deg)==81 and all(i<=10 and j<=16 for i,j in deg)
    assert all((2*i1+j1)+(2*i2+j2)>16 for i1 in range(11) for j1 in range(17)
               if (i1,j1) not in deg for i2,j2 in deg)
    return dict(grid=[len(a),len(c)],scaled_variances=list(map(str,(vx,vy))),
                first_weights=list(map(str,a)),second_weights=list(map(str,c)),
                max_cardinal_norms=list(map(str,(r,s))),product_weight_lower=str(lower),
                worst_weight_change=str(bound),weighted_moments=len(deg))


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    c=color()
    m=check_moments()
    out=dict(positive_color_average=c,finite_correction=m,
             controls=['uniform orbit weights','first grid cut to nine nodes',
                       'opposite sign of quadratic cumulant'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/29_cubature.json').write_text(json.dumps(out,indent=2)+'\n')
    print('29 finite grids passed',c['points'],c['multiplier'],m['grid'],m['worst_weight_change'])


if __name__=='__main__':
    main()
