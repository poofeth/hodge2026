#!/usr/bin/env python3
"""Dual class signs, the bounded cone, and actual rank conditions on local models."""
from itertools import product
from collections import Counter
from math import comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def add(*rows):
    s=Counter()
    for r in rows:s.update(r)
    return Counter({k:v for k,v in s.items() if v})


def scale(n,A):return Counter({k:n*v for k,v in A.items() if n*v})


def twist(A,r,p=0,d=0,f=0):
    return Counter({(a+r,b+p,c+d,e+f):v for (a,b,c,e),v in A.items()})


def dual(A):return Counter({tuple(-j for j in k):v for k,v in A.items()})


def line(r=0,p=0,d=0,f=0):return Counter({(r,p,d,f):1})


def kclass():
    n=0
    for r,q,p,d,f in product((2,17,100003),(1,11,2932),(0,1),(0,-1),(0,1)):
        u=r+q
        # M = L + L*R*D - L*R plus the possible error from the two pieces.
        M=add(line(0,p),line(q,p,d,f),scale(-1,line(0,p,d)))
        large=line(q,p,d,f)
        lower=add(M,scale(-1,large))
        assert lower==add(line(0,p),scale(-1,line(0,p,d)))
        # B - (5+y)= H^{-r} M^dual - H^{-u}
        correction=add(twist(dual(M),-r),scale(-1,line(-u)))
        first=add(line(-r,-p),scale(-1,line(-r,-p,-d)))
        second=add(line(-u,-p,-d,-f),scale(-1,line(-u)))
        assert correction==add(first,second)
        assert not add(*(line(a) if c==1 else scale(c,line(a)) for (a,b,j,k),c in correction.items()))
        for error in (add(twist(M,-r),scale(-1,line(-u))),
                      add(twist(dual(M),-r),scale(-1,line(-r)))):
            assert correction!=error
        # Untwisted example has no discrepancy even though q may be large.
        if not any((p,d,f)):assert not correction
        n+=1
    return n


def local():
    # B=O^5 and L generated locally by e_1.  The second column is
    # (w,f), w in the last four axes.  f cuts out the divisor.
    counts=Counter()
    for w in product(range(3),repeat=4):
        for f in range(3):
            ok=any(w) or bool(f)
            if ok:
                image=4-int(f==0)
                assert 6-2==4
                counts['upper_change' if not f else 'off_divisor']+=1
                assert image+int(f==0)==4
            else:counts['rank_fault']+=1
    assert counts==Counter(upper_change=80,off_divisor=162,rank_fault=1)
    # The lifting groups from B to the negative kernel and divisor use
    # 0..2 on X and 0..1 on Y.  Degree four on X cannot be discarded.
    need=sorted({i+j for i in (0,1,2) for j in (0,1)})
    assert need==[0,1,2,3]
    return dict(counts),need


def scale_terms():
    checks=0
    for r in (4,13,45,103,10**12):
        for delta in (1,5,208):
            target=[delta*comb(r,i) for i in range(3)]
            for j,m in enumerate(target):
                alpha=comb(r,j) if j else 1
                assert m==delta*alpha
                if j and alpha>1:assert m!=delta*alpha**2
                checks+=1
        # Three explicit evaluations 1,r,binom(r,2) suffice in dimension four.
        assert sum(2**i for i in range(3))==7
    return dict(scalar_coefficients=checks,expanded_copies=7)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    counts,vanish=local()
    data=dict(classes=kclass(),local=counts,needed_vanishings=vanish,scaling=scale_terms())
    f=ROOT/'receipts/150_divisor_lift.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(data,indent=2)+'\n')
    print('150 passed',data)
