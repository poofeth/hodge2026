#!/usr/bin/env python3
"""The global square test and its sharp one-gap and nonreduced failures."""
from itertools import combinations_with_replacement, product
from math import isqrt
from pathlib import Path
import json


def gaps():
    tests=weak=integer=0
    for r in range(1,7):
        for v in combinations_with_replacement(range(1,10),r):
            s=sum(v)
            q=(s*s+sum(d*d for d in v))//2
            p=isqrt(q)
            for d in set(v):
                gap=4*q-(s+d)**2
                assert gap==(s-d)**2+2*(sum(i*i for i in v)-d*d)
                assert (gap>0)==(r>1)
                weak+=gap==0
                integer+=p*p==q
                tests+=1
            if v==(1,1,1,2):
                assert [s+d-2*p for d in v]==[-2,-2,-2,-1]
    assert weak==9 and integer>weak
    return dict(tests=tests,integral=integer,one_gap_faults=weak)


def square():
    # Divisibility in one polynomial variable transverse to a multiple curve.
    # w=t^c represented in degree N+2p. v has degree at most N.
    nils=kept=esc=0
    for n,p in product(range(1,48),range(1,29)):
        c=n+2*p
        for j in range(c):
            if 2*j>=c:
                nils+=1
                if j<=n:
                    assert 0<=2*j-c<=n-2*p
                    esc+=1
                else:kept+=1
        assert (2*n<c)==(n<2*p)
    assert nils==kept+esc and kept and esc
    return dict(local_zero_squares=nils,out_of_degree=kept,permitted=esc)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(gaps=gaps(),square=square())
    target=Path(__file__).resolve().parent/'receipts/264_row_rescue.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('264 passed',out)
