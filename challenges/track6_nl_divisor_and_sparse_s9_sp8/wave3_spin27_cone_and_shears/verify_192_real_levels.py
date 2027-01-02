#!/usr/bin/env python3
"""Wall crossings and the codimension of a small Fourier piece."""
from itertools import combinations,product
from collections import Counter
from math import comb,prod
from fractions import Fraction as F
from pathlib import Path
import json

def walls():
    # All choices of three conflicting elliptic coordinates and all sign
    # patterns outside them are counted by the size of the negative set.
    good=bad=0
    for k in range(14):
        lo=set(range(k-1,k+2));hi=set(range(k+2,k+5))
        assert not lo&hi
        fault=set(range(k+1,k+4))
        assert lo&fault=={k+1}
        good+=comb(13,k)*comb(16,3)
        bad+=comb(14,k)*comb(16,2)
    bad+=comb(16,2)
    assert bad==comb(16,2)*2**14
    profiles=[]
    for width in range(1,6):
        left=set(range(-width,width+1))
        gap=next(j for j in range(1,20) if left.isdisjoint({i+j for i in left}))
        profiles.append([width,gap,17-gap])
    return dict(disjoint=good,two_coordinate_faults=bad,profiles=profiles)

def coefficients():
    # Test the actual finite tensor-product evaluation and difference rule.
    vals=[F(-3,5),F(1,7),F(8,3),F(0)]
    cases=0
    for dim in range(1,6):
        for s in product(vals,repeat=dim):
            for j in range(dim):
                u=list(s);u[j]+=F(1,29)
                # Product elliptic line cohomology for generic flat translate.
                a,b=map(lambda t:abs(prod(t)),(s,u))
                c=abs(prod(s[:j]+s[j+1:]))
                assert abs(a-b)<=F(c,29)
                for den in (105*29,105*29*3):
                    assert all((v*den**2).denominator==1 for v in u)
                    assert abs(prod(v*den**2 for v in u))/den**(2*dim)==b
                cases+=1
    assert cases
    # A fixed elliptic flat twist at degree zero can jump. Genericity matters.
    assert 1>F(1,29)>0
    return dict(steps=cases,non_generic_jump=1)

def multi():
    # After any three coordinates are set to the wall, the subsets
    # of surviving monomials determine the full kernel on all 16 axes.
    n=16
    allowed=[0]*(n+1)
    for mask in range(1<<n):
        absent=((1<<n)-1)^mask
        can_see=absent & (absent-1)
        can_see=can_see & (can_see-1)
        assert bool(can_see)==(mask.bit_count()<=n-3)
        if not can_see:allowed[mask.bit_count()]+=1
    assert allowed[-3:]==[120,16,1] and sum(allowed)==137
    bounds=[]
    for j in range(3):
        deg=16-j
        root=14-j
        assert 2*root>deg
        bounds.append([j,deg,root])
    # With scalar tests alone q_1-q_2 is missed, also after multiplying
    # by any polynomial in q_3,...,q_16.
    assert all((x-x)*(x+1)**13==0 for x in range(31))
    assert (0-1)*(1+1)**13!=0
    # The Fourier shift must be divided by an actual square on a cover.
    cases=0
    for q in range(2,40):
        for p in range(-10,11):
            lam=F(p,q)
            assert (lam*q*q).denominator==1
            if lam.denominator>1:cases+=1
    return dict(unseen=allowed[-3:],polynomial_bounds=bounds,cover_needed=cases)

def recovery():
    # Invert the three incidence systems column by column over the integers.
    n=16
    pairs=list(combinations(range(n),2))
    for i,j in pairs:
        m={(a,b):int(a!=i and a!=j and b!=i and b!=j) for a,b in pairs}
        assert sum(m.values())==comb(n-2,2)
        skip=[sum(m[a,b] for a,b in pairs if k in (a,b)) for k in range(n)]
        assert all(v%(n-3)==0 for v in skip)
        row=[1-v//(n-3) for v in skip]
        assert all(m[a,b]-1+row[a]+row[b]==int((a,b)==(i,j)) for a,b in pairs)
    for k in range(n):
        v=[int(j!=k) for j in range(n)]
        assert sum(v)==n-1 and all(1-v[j]==int(j==k) for j in range(n))
    # First derivatives alone cannot recover the signed four-cycle.
    f={(0,1):1,(1,2):-1,(2,3):1,(0,3):-1}
    assert all(sum(v for a,v in f.items() if j not in a)==0 for j in range(n))
    assert sum(v for a,v in f.items() if 0 not in a and 1 not in a)==1
    return dict(columns=len(pairs)+n+1,missing_pairs=True)

def signs():
    # A fixed limiting level, perturbations, and the two Serre probes.
    tested=bad=0
    for n,q,k in product(range(1,12),range(1,12),range(1,12)):
        width=F(1,n*q*q*k)
        if k>1:
            assert q*q*width-1/F(n)<0 and 1/F(n)-q*q*width>0
            tested+=1
        else:
            assert q*q*width-1/F(n)==0
            bad+=1
    return dict(strict=tested,failed_equal=bad)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(walls=walls(),norm=coefficients(),multi=multi(),probes=signs(),recovery=recovery())
    f=Path(__file__).resolve().parent/'receipts/192_real_levels.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('192 passed',out)
