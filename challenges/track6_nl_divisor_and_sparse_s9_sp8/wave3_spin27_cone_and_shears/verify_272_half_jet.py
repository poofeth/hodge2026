#!/usr/bin/env python3
"""Diagonal pairs across the shortening threshold, including a basis change."""
from pathlib import Path
from itertools import product
import json


def split():
    good=fault=0
    for h in range(1,73):
        l=(h+1)//2
        for a,b in product(range(h+1),repeat=2):
            if a+b<h:continue
            assert max(a,b)>=l
            good+=1
        if h>=2:
            # At the next length for even h, both h/2 arrows survive.
            a=h//2;b=h-a
            assert h>=l+1 and a+b==h and max(a,b)<l+1
            assert min(a,b)>0
            fault+=1
    return dict(product_tests=good,oversteps=fault)


def change():
    # Truncated polynomial ring; a column and following row in rank two.
    tests=bad=0
    for h in range(2,35):
        l=(h+1)//2
        for a in range(l):
            for c in (-3,-1,1,4):
                # d=(x^a,c*x^a)^t, q=(x^(h-a)-c*x, x).
                # Use P=(1,0;-c,1) to transform d; q to q times P inverse.
                def v(i):return [int(j==i)for j in range(h)]
                d=v(a);e=[c*t for t in d]
                q=[x-c*y for x,y in zip(v(h-a),v(1))]
                r=v(1)
                assert not any(x-c*y for x,y in zip(e,d))
                assert not any(x+c*y for x,y in zip(q[:l],r[:l]))
                assert not any(sum(d[i]*q[j-i]+e[i]*r[j-i] for i in range(j+1))for j in range(h))
                bad+=any(x-c*y for x,y in zip(q[:l],r[:l]))
                tests+=1
    assert bad
    return dict(tests=tests,wrong_basis=bad)


def diagonal():
    # Koszul dimensions for the relative polynomial ring.
    ranks=[1]
    for _ in range(2):ranks=[a+b for a,b in zip([0]+ranks,ranks+[0])]
    assert ranks==[1,2,1]
    exponents=[2*(j+1)for j in range(len(ranks))]
    assert exponents[-1]==6 and exponents[-2]<6
    return dict(ranks=ranks,annihilator=exponents)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(length=split(),matrix=change(),diagonal=diagonal())
    target=Path(__file__).resolve().parent/'receipts/272_half_jet.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('272 passed',out)
