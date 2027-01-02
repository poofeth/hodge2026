#!/usr/bin/env python3
"""Directional projection tests and the normal degree count after shortening."""
from math import comb,factorial,isqrt
from itertools import combinations,product
from pathlib import Path
import json


def coeffs(d):
    p=d-2
    # In the plane volume form a changed coordinate can be used at most once.
    # Replace slots by the last two forms; record the sorted subset and sign.
    def v(ch):
        r=[ch.get(i,i)for i in range(p)]
        assert len(set(r))==p
        return tuple(sorted(r)),(-1)**sum(i>j for k,i in enumerate(r)for j in r[k+1:])
    c0=[v({})]
    c1=[v({i:a})for i in range(p)for a in [p,p+1]]
    c2=[v({i:p,k:p+1})for i,k in combinations(range(p),2)]
    total=c0+c1+c2
    assert set(x for x,s in total)==set(combinations(range(d),p))
    assert len(total)==comb(d,2) and len(c2)==comb(p,2)
    return [d,len(c0),len(c1),len(c2),sum(s<0 for x,s in total)]


def substitution():
    ncases=wrong=0
    for m,b in product(range(1,55),range(3)):
        n=3*m+4
        a=n+1-b
        # Each monomial y'^a*t^b is expanded in y'=y+t*w.
        for q in range(3-b):
            assert a-q>=n-1 and comb(a,q)>0
            ncases+=1
        assert a-1-(2-b)<n-1 and comb(a-1,2-b)>0
        wrong+=1
        for i in range(4):
            assert a+b+i>=n+1
    assert wrong
    return dict(tests=ncases,one_too_short=wrong)


def bound(d):
    # Using just the polynomial sections from a finite projection to P^d,
    # enough even without inserting the actual large polar degree.
    p=d-2
    a=comb(d,2)*d*(d-1)*4**p
    data=[]
    for D in (1,11,130,1009,1000000,10**12):
        m=max(4+p,isqrt(a*D)+1)
        n=3*m+4
        L=lambda k:comb(k+p-1,p)
        cost=D*(L(n+1)+2*p*L(n)+comb(p,2)*L(n-1))
        N=comb(m+d,d)
        assert m*m>a*D and n+p<=4*m
        assert cost*factorial(p)<=D*comb(d,2)*(4*m)**p
        assert N>cost
        den=2*(D//2+1)*(D+1)
        assert (den*233-1)//den==232 and (den*233)//den==233
        data.append([D,m,N.bit_length(),cost.bit_length(),den])
    return dict(d=d,sufficient_factor_squared=a,samples=data)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(wedges=[coeffs(d)for d in [4,16]],orders=substitution(),cost=[bound(d)for d in [4,16]])
    target=Path(__file__).resolve().parent/'receipts/276_signed_cost.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('276 passed',out)
