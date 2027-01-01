#!/usr/bin/env python3
"""Integral compression of a high polar twist times a flat line difference."""
from collections import Counter
from itertools import product
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def choose(n,r):
    v=1
    for j in range(r):
        v,rem=divmod(v*(n-j),j+1)
        assert rem==0
    return v


def terms(d,u):
    # Each tuple (j,r,n) means (R-1)^j (P-1)^(r-1) (P^n-1).
    out=[]
    for j in range(d):
        c=Counter({1:choose(u,j)})
        for r in range(1,d-j+1):
            n=c[r]
            if not n:continue
            out.append((j,r,n))
            for i in range(1,d+2-r-j):
                c[i+r-1]-=choose(n,i)
        assert not any(c.values())
    return out


def expand(rows):
    out=Counter()
    for j,r,n in rows:
        for a,b,k in product(range(j+1),range(r),(0,1)):
            out[a,b+n*k]+=choose(j,a)*choose(r-1,b)*(-1)**(j-a+r-b-k)
    return {v:c for v,c in out.items() if c}


def moments(line,d):
    return {(a,b):sum(k*choose(x,a)*choose(y,b) for (x,y),k in line.items())
            for a in range(d+1) for b in range(d+1-a)}


def test(u,d=4):
    rows=terms(d,u)
    a=expand(rows)
    assert max(x for x,_ in a)<=d-1
    assert sum(a.values())==0
    raw=sum(2**(j+r) for j,r,_ in rows)
    assert sum(abs(v) for v in a.values())<=raw
    assert raw<=2+sum((k-1)*2**k for k in range(2,d+1))
    rhs={(u,1):1,(u,0):-1}
    m=moments(rhs,d)
    assert moments(a,d)==m
    # Remove a highest correction, or change the final flat exponent.
    bad=rows[:-1]
    assert moments(expand(bad),d)!=m
    last=rows[-1]
    assert moments(expand(bad+[(last[0],last[1],last[2]+1)]),d)!=m
    return dict(u=u,products=len(rows),expanded_pairs=raw//2,
                pairs_after_cancellation=sum(v for v in a.values() if v>0),
                largest_polar=max(x for x,_ in a))


def main():
    cases=[test(u) for u in (-110,-1,0,1,2,3,4,5,10,4096,1234367,10**24)]
    more=[test(u,d) for d in (1,2,3,5,6) for u in (-2,0,4,137)]
    assert max(r['expanded_pairs'] for r in cases)==35
    # Dimension five would keep the omitted polar degree-four term.
    assert moments(expand(terms(4,11)),5)!=moments({(11,1):1,(11,0):-1},5)
    return dict(fourfold=cases,other_dimensions=len(more),pair_bound=35,
                corrected_rank=5+35,wrong_dimension_rejected=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=main()
    p=HERE/'receipts/142_flat.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('142 passed',out['fourfold'][-1])
