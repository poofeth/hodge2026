#!/usr/bin/env python3
"""Finite and periodic labels, true closing ranks, and fan spectator algebras."""
from collections import Counter
from itertools import product
from math import comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def coordinate(n,shift):
    ts=range(n)
    target=lambda t:(t-shift)%n
    close=lambda t:shift+target(t)-t
    assert len({target(t) for t in ts})==n
    box=Counter()
    broken=0
    for a,b in product(ts,repeat=2):
        if a==b:continue
        assert (target(b)-target(a))%n==(b-a)%n
        # In the actual slope lattice equality of spectator changes
        # is required as an integer, with no congruence allowed.
        broken+=int(target(b)-target(a)!=b-a)
        box[(close(a)==0,close(b)==0)]+=1
    assert broken==2*shift*(n-shift)
    assert box[True,True]==(n-shift)*(n-shift-1)
    assert box[False,False]==shift*(shift-1)
    assert box[True,False]==box[False,True]==shift*(n-shift)
    return [close(t) for t in ts],broken


def example():
    n=9;shift=2
    diff,broken=coordinate(n,shift)
    # The first of eight coordinates is fixed, all seven others move.
    ranks=Counter()
    for wrap in product([False,True],repeat=7):
        r=1+sum(wrap)
        ranks[r]+=n*(n-shift)**(8-r)*shift**(r-1)
    assert sum(ranks.values())==n**8 and ranks[1]==n*(n-shift)**7
    assert ranks[8]==n*shift**7
    expanded={k+1:n*comb(7,k)*shift**k*(n-shift)**(7-k) for k in range(8)}
    assert ranks==expanded
    assert diff.count(n)==shift and diff.count(0)==n-shift
    # The abstract torus always closes. With actual slopes the wrapped
    # coordinates change the spatial rank at the boundary.
    planted=next(k for k,x in enumerate(diff) if x)
    assert 1+int(diff[planted]!=0)==2
    # A copy of the spectator with no shift has a genuine parallel closing arrow.
    assert coordinate(n,0)==([0]*n,0)
    return dict(levels=n,shift=shift,translated=7,periodic_mismatches=0,
                true_ranks=dict(sorted(ranks.items())),total=n**8,
                unmatched_pairs_per_coordinate_line=broken,
                unmatched_directed_pairs=7*n*broken*(n-shift)**6,
                zero_shift_control=0,one_wrap_spatial_rank=2)


def fan(dropped):
    # With slopes forgotten, use R_j=E_j0+E_5j' and their transposes.
    pair={1:2,2:1,3:4,4:3}
    ls=[j for j in pair if j not in dropped]
    sig=[]
    adj=[set() for i in range(6)]
    for i in range(6):
        sig.append(tuple(int(i==j)+int(i==5)-int(i==0)-int(i==pair[j]) for j in ls))
    for j in ls:
        for a,b in [(j,0),(5,pair[j])]:
            adj[a].add(b);adj[b].add(a)
    seen={0}
    for _ in range(6):seen.update(set().union(*(adj[k] for k in seen)))
    return len(set(sig)),len(seen)


def mixed():
    # E = v v^t a + w w^t b. The rank-one summand parallel
    # to the first direction has a unique coefficient.
    trials=0
    for a,b,r,s in product([-3,-1,1,2],[-2,-1,1,4],range(-3,4),[-2,-1,1,3]):
        # v=(1,0) is in the permitted closing space. w=(r,s) is outside.
        x,y,z=a+b*r*r,b*r*s,b*s*s
        choices=[k for k in range(-6,7) if (x-k)*z==y*y]
        assert choices==[a]
        trials+=1
    # Fault if no transverse direction is imposed.
    assert len([k for k in range(-6,7) if (3-k)*0==0])==13
    return dict(transverse_decompositions=trials,parallel_choices=13)


def main():
    tests=[fan(set())]+[fan({i}) for i in range(1,5)]
    assert all(t==(6,6) for t in tests)
    assert fan({1,2})[1]==4
    out=dict(box=example(),fan_diagonal_and_reachable=tests,
             dropped_pair_reachable=fan({1,2})[1],mixed=mixed())
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/105_periodic.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':main()
