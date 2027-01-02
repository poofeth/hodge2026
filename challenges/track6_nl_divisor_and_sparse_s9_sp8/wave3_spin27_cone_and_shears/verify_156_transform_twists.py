#!/usr/bin/env python3
"""Integral interpolation with arbitrary values in the Newton basis, including torsion."""
from collections import Counter
from itertools import product
from math import comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent

def binom(a,b):
    if a<0:return (-1)**b*comb(b-a-1,b)
    return comb(a,b)

def correction(u,d=4):
    # (i,k) denotes twist by H^-i after multiplication pullback [k].
    out=Counter()
    pairs=0
    for j in range(d):
        remaining=[0,binom(u,j)]+[0]*(d-j-1)
        for r in range(1,d-j+1):
            n=remaining[r]
            if not n:continue
            # Delta_1^(r-1) (f(n)-f(0))
            for a,b in product(range(j+1),range(r)):
                w=(-1)**(j-a+r-1-b)*comb(j,a)*comb(r-1,b)
                out[a,n+b]+=w
                out[a,b]-=w
                pairs+=abs(w)
            for s in range(r,d-j+1):
                remaining[s]-=binom(n,s-r+1)
            assert not any(remaining[:r+1])
        assert not any(remaining)
    return Counter({i:k for i,k in out.items() if k}),pairs

def coefficients(out,d=4):
    return {(j,r):sum(v*binom(a,j)*binom(n,r) for (a,n),v in out.items())
            for j in range(d+1) for r in range(d+1-j)}

def test(u):
    lhs=Counter({(u,1):1,(u,0):-1})
    rhs,pairs=correction(u)
    assert pairs<=35 and sum(abs(v) for v in rhs.values())<=2*pairs
    assert max(i for i,n in rhs)<=3
    assert coefficients(lhs)==coefficients(rhs)
    assert all(sum(v for (i,n),v in rhs.items() if i==a)==0 for a in range(4))
    # A shifted multiplication map must be seen even with signed contributions.
    bad=rhs.copy()
    i,n=max(rhs,key=lambda e:abs(e[1]))
    bad[i,n]-=1;bad[i,n+1]+=1
    assert coefficients(lhs)!=coefficients(bad)
    # Arbitrary torsion-valued choice of Newton coefficients.
    def value(counter,m):
        return sum(c*pow(3,j)*pow(2,r) for (j,r),c in coefficients(counter).items())%m
    for m in (2,3,4,6,15,31,64,625,1729):assert value(lhs,m)==value(rhs,m)
    return dict(u=str(u),pairs=pairs,collected=sum(abs(v) for v in rhs.values())//2,
                exponent_digits=max(len(str(abs(n))) for i,n in rhs),
                dimension_five_error=coefficients(lhs,5)!=coefficients(rhs,5))

def ext_ranges():
    # Restriction has comparison cone in degrees >=4 on each Hom of flat types.
    rows=[]
    for l in range(5):
        starts=[4-i+j for i,j in product(range(-l,1),repeat=2)]
        assert min(starts)==4-l
        rows.append(dict(span=l,cone=min(starts),isomorphism_through=min(starts)-1,
                         first_injection=min(starts)))
    assert rows[1]['isomorphism_through']==2
    assert rows[2]['isomorphism_through']==1 and rows[2]['first_injection']==2
    assert rows[3]['isomorphism_through']<1
    return rows

def support():
    # A formal Euler polynomial for arbitrary finite support coefficients.
    cnt=0
    for d in range(1,8):
        for j in range(d+1):
            s=d+1-j
            for n,r in product(range(-4,5),range(d-j+1)):
                assert sum((-1)**(s-i)*comb(s,i)*binom(n+i,r) for i in range(s+1))==0
                cnt+=1
            assert sum((-1)**(s-i)*comb(s,i)*binom(i,s) for i in range(s+1))==1
    return cnt

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    rows=[test(u) for u in [*range(-17,19),10**4,-10**7,10**24,10**40+3]]
    assert max(row['pairs'] for row in rows)==35
    assert all(row['dimension_five_error'] for row in rows if abs(int(row['u']))>=4)
    out=dict(interpolation=rows,restriction=ext_ranges(),support=support())
    f=ROOT/'receipts/156_transform_twists.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('156 passed',len(rows),rows[-1],out['support'])
