#!/usr/bin/env python3
"""Gap in valuations, composition through short pairs, and signed minors."""
from itertools import combinations_with_replacement, permutations, product
from math import prod
from pathlib import Path
import json


def gaps():
    total=bad=0
    for d in range(1,12):
        z=d//2+1
        for l in [1,2,3]:
            for A in combinations_with_replacement(range(z*l),d//2):
                c=next(t for t in range(0,z*l,l) if not any(t<=a<t+l for a in A))
                assert all(a<c or a>=c+l for a in A)
                assert all(c+l-a>=l for a in A if a<c+l)
                total+=1
            if z>1:
                A=list(range(0,(z-1)*l,l))
                assert len(A)==d//2 and all(any(t<=a<t+l for a in A)for t in A)
                bad+=1
    return dict(trials=total,one_fewer_interval=bad)


def paths():
    n=bad=0
    for c,l in product(range(1,12),range(1,10)):
        h=c+l
        for a in range(c):
            for t in range(h+1):
                if a+t<h:continue
                # The coefficient lies in the annihilator of x^a at length h.
                assert t>=l
                for b in range(h+1):
                    assert t+b>=l
                    bad+=b<l;n+=1
    return dict(paths=n,unconstrained_faults=bad)


def smith():
    n=wrong=0
    for d in range(1,7):
        for h in range(d+1,13):
            j=h//(d+1)
            for v in combinations_with_replacement(range(h+1),d+1):
                if sum(v)<h:continue
                n+=1
                assert sum(x<j for x in v)<=d
                wrong+=all(x<h for x in v)
    assert wrong
    return dict(tests=n,last_length_faults=wrong)


def det(a):
    n=len(a)
    def sign(p):return (-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])
    return sum(sign(p)*prod(a[i][j]for i,j in enumerate(p))for p in permutations(range(n)))


def slots():
    trials=bad=0
    for d in range(1,6):
        for j in range(d+1):
            S=[1]*j+[-1]*(d-j)
            A=[[sum(k**(i+t)*u for k,u in enumerate(S,2))for i in range(d+1)]for t in range(d+1)]
            assert det(A)==0
            B=[r[:-1]for r in A[:-1]]
            assert det(B)!=0
            A[-1][-1]+=1
            bad+=det(A)!=0;trials+=1
    assert trials==bad
    return dict(tests=trials,wrong_moment=bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(gap=gaps(),paths=paths(),smith=smith(),slots=slots())
    target=Path(__file__).resolve().parent/'receipts/275_short_trace.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('275 passed',out)
