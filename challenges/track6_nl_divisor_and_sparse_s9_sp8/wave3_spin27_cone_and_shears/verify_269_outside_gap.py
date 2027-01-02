#!/usr/bin/env python3
"""Fourth moment test with non-symmetric outer lists and signed controls."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement,accumulate
from pathlib import Path
import json


def mom(v,k):return sum(x**k for x in v)


def maj(u,y):
    x=sorted(u,reverse=True);z=sorted(y,reverse=True)
    return len(x)==len(z) and sum(x)==sum(z) and all(
        i<=j for i,j in zip(accumulate(x),accumulate(z)))


def test():
    n=equal=miss=sh=0
    for P in range(1,6):
        def phi(x):return max(x**4-P**2*x*x,0)
        v=(P,P,0,-P,-P)
        for k in (1,2,3):
            by={}
            # precomputed list of the right length with identical first two moments
            for u in combinations_with_replacement(range(-P-1,P+2),5+k):
                by.setdefault((sum(u),mom(u,2)),[]).append(u)
            for y in combinations_with_replacement((-P-1,-P,0,P,P+1),k):
                if P not in [abs(x) for x in y]:continue
                for u in by.get((sum(y),mom(y,2)),[]):
                    if not maj(u,y+v):continue
                    a=mom(u,4)-P*P*mom(u,2)
                    b=sum(map(phi,u));c=sum(map(phi,y))
                    assert a<=b<=c==mom(y,4)-P*P*mom(y,2)
                    assert (a==c)==(u==tuple(sorted(y+(0,)*5)))
                    n+=1;equal+=a==c
                    sh+=any(0<abs(t)<P for t in u)
                    miss+=a<c and mom(u,3)==mom(y,3)
    assert 0<equal<n and miss and sh
    return dict(tests=n,equalities=equal,short_levels=sh,fourth_omission=miss)


def signs():
    u=(-12,)*5+(-5,)*5+(0,)*5+(5,)*5+(12,)*5
    y=(-13,)*5+(0,)*10+(13,)*5
    v=(-10,-10,0,10,10)
    b={-5:-75,0:151,5:-75}
    assert maj(u,y+v) and max(map(abs,v))<13 and sum(b.values())==1
    assert all(mom(u,k)==mom(y,k) for k in (1,2,3))
    assert sum(e*t for t,e in b.items())==0
    z=sum(e*t*t for t,e in b.items())
    assert mom(u,4)-mom(y,4)==Q(96,5)*z<0
    # Same ranks at positive level, but a zero differential there.
    # V=L_p plus a kernel K of rank 4 in O^5 of degree -p.
    # Use the extreme admissible list for K.
    p=13
    l=(p,0,0,0,0,0);c=(p,)
    assert maj(l,c+(p,0,0,0,-p))
    assert all(mom(l,k)==mom(c,k) for k in range(1,5))
    return dict(signed_weight=z,deficit=mom(y,4)-mom(u,4),
                positive_loss=sum(x for x in u if x>0)-sum(x for x in y if x>0),
                endpoint=p,nonexact_top_rank=1)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(lists=test(),faults=signs())
    target=Path(__file__).resolve().parent/'receipts/269_outside_gap.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('269 passed',out)
