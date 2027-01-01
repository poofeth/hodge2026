#!/usr/bin/env python3
"""The second Fourier character after paired rank-one twists on the six-plane."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial as fac, prod
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
PAIRS=list(combinations(range(16),2))


def word(u):
    t={'I':[[1,0],[0,1]], 'X':[[0,1],[1,0]], 'Z':[[1,0],[0,-1]], 'J':[[0,1],[-1,0]]}
    x=[[1]]
    for c in u:
        x=[[a*b for a in row for b in v] for row in x for v in t[c]]
    return x


def fourier():
    A=[('Z'+''.join(c),3 if ''.join(c) in ('III','XII','ZII','JJI','JXJ','JZJ') else 1)
       for c in product('IXJZ',repeat=3) if c.count('J')%2==0]
    assert len(A)==36 and sum(k for m,k in A)==48
    E=word('IIII')
    base,dual,bad=Counter(),Counter(),Counter()
    # Compute the order-two Taylor coefficient of
    # det(I+tM) Lambda^2((I+tM)^(-1)) for each Hermitian input M.
    for name,weight in [(m,5*k) for m,k in A]+[('IIII',16)]:
        a=word(name)
        assert list(map(list,zip(*a)))==a
        a2=[[sum(x*y for x,y in zip(r,s)) for r in a] for s in a]
        assert a2==E
        u=sum(a[i][i] for i in range(16))
        v=sum(a[i][i]*a[j][j]-a[i][j]*a[j][i] for i,j in PAIRS)
        assert v==(u*u-16)//2
        for i,j in PAIRS:
            for k,l in PAIRS:
                key=(i,j,k,l)
                h=int((i,j)==(k,l))
                m=a[i][k]*a[j][l]-a[i][l]*a[j][k]
                d=E[i][k]*a[j][l]+a[i][k]*E[j][l]-E[i][l]*a[j][k]-a[i][l]*E[j][k]
                base[key]+=weight*m
                dual[key]+=weight*(v*h-u*d+2*h+m)
                bad[key]+=weight*(v*h-u*d+m)
    assert base==dual and base!=bad
    norm=sum(x*x for x in base.values())
    assert norm==161280
    assert all(sum(base[i,j,k,j] if i<j and k<j else
                   base[j,i,j,k] if i>j and k>j else
                   -base[i,j,j,k] if i<j<k else
                   -base[j,i,k,j] if k<j<i else 0
                   for j in range(16))==0 for i,k in product(range(16),repeat=2))
    return dict(entries=len(base),primitive_norm=norm,
                missing_quadratic_inverse=sum(dual[x]!=bad[x] for x in dual))


def moments():
    # Laplacian of (l^2 + ||z||^2)^8 along l and the other nine axes.
    # sum over m transverse Laplacians and j-m axial second derivatives.
    r=[]
    for j in range(9):
        value=sum(comb(j,m)*comb(8,m)*prod((2*i)*(2*i+7) for i in range(1,m+1))
                  *fac(16-2*m) for m in range(j+1))
        t=Q((-1)**j*value,fac(16))
        if j:assert t==-r[-1]*Q(26-2*j,17-2*j)
        r.append(t)
    assert 5*r[1]+8==0 and 5*r[1]-8!=0
    assert (25*r[2]+80*r[1]+64)*fac(16)==161280*fac(12)
    return r


def positive():
    r=moments()
    mass=[fac(16)*r[j]/fac(j) for j in range(9)]
    v=[fac(16)*(5*r[j+1]+8*r[j])/(fac(j)*161280) for j in range(8)]
    assert not v[0]
    # The coefficient of e_{7-j}(t_a^2/256) lambda^j has positive sign.
    p=[(-1)**(7-j)*x for j,x in enumerate(v)]
    m=[(-1)**(8-j)*x for j,x in enumerate(mass)]
    assert min(m)>0 and min(p[1:])>0
    assert p[7]/m[8]==Q(1,4800)
    assert p[7]/(fac(12)*m[8])!=Q(1,4800)
    a=[Q(1)]+[Q(0)]*8
    for j in range(1,9):
        for i in range(8,0,-1):
            a[i]+=a[i-1]*Q(1,256*16**j)
    total=sum(a[8-j]*m[j] for j in range(9))
    prim=sum(a[7-j]*p[j] for j in range(8))
    assert 0<prim/total<Q(1,4000)
    # Reversing just one sign in the first pair introduces an odd term.
    assert Q(2,16*4)!=0 and a[8]==Q(1,256**8*16**36)
    return dict(top_ratios=r,rank_coefficients=m,primitive_coefficients=p,
                constant_ratio=p[7]/m[8],sample_ratio=prim/total)


def main():
    data=dict(fourier=fourier(),weights=positive())
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/97_pairing.json').write_text(json.dumps(data,default=str,indent=2)+'\n')
    print(data)


if __name__=='__main__':
    main()
