#!/usr/bin/env python3
"""Integration with Adams operations and the Hopf polynomial calculations."""
from fractions import Fraction as F
from math import comb, factorial as fac
from itertools import permutations
from pathlib import Path
import json


def integration():
    trials=wrong=old=0
    for n in range(34):
        # v=O(-1)=1-z. Use line tests on and beyond the projective basis.
        inv=[F(comb(n+j,j),2**(n+j))for j in range(n+1)]
        partial=[sum(inv[:j+1])for j in range(n+1)]
        for k in range(2*n+4):
            target=(-1)**n*comb(k-1,n)if k else 1
            def integral(d):
                return sum((-1)**i*comb(d,i)*partial[n-i]
                           for i in range(min(d,n)+1))
            assert integral(2*k)==target
            old+=integral(k)!=target
            wrong+=2*integral(2*k)!=target
            trials+=1
    assert old and wrong
    return dict(tests=trials,wrong_power=old,missing_denominator=wrong)


def tor():
    bad=0
    for r in range(1,34):
        for k in range(1,6):
            trace=k*(k+1)//2-k*(k-1)//2
            rolls=[(-1)**i*comb(r,i)*trace for i in range(r+1)]
            assert sum((-1)**i*w for i,w in enumerate(rolls))==k*2**r
            bad+=sum(rolls)!=k*2**r
    assert bad
    return bad


def falling(d,n):
    if d>n:return 0
    return fac(n)//fac(n-d)


def hopf():
    # graph Fourier coefficients in Q[t]/t^33.
    trials=faults=0
    for n in (0,1,2,37,2001):
        for k in range(34):
            value=sum((-1)**(33-i)*comb(33,i)*comb(n+i,k) for i in range(34))
            assert value==int(k==33)
            trials+=1
            faults+=value!=0
    # Surjections of j labelled terms onto k boxes from finite differences.
    bad=0
    for j in range(34):
        for k in range(j,35):
            count=sum((-1)**(k-i)*comb(k,i)*i**j for i in range(k+1))
            assert count==fac(j)*(k==j)
            bad+=count!=int(k==j)
    # Graded signs by cancellation on repeated and distinct words.
    pairs=0
    for j in range(2,8):
        scores={}
        orbit={}
        for perm in permutations(range(j)):
            sign=(-1)**sum(a>b for i,b in enumerate(perm)for a in perm[:i])
            label=tuple(max(1,x)for x in perm)
            scores[label]=scores.get(label,0)+sign
            orbit[perm]=sign
        assert set(scores.values())=={0}and len(orbit)==fac(j)
        assert 2*len(scores)==len(orbit)
        pairs+=len(scores)
    dims=[F(falling(j,32),fac(j))for j in range(34)]
    assert sum(dims)==2**32 and dims[4]==35960 and not dims[-1]
    assert faults and bad and pairs
    return dict(tests=trials,overdegree=faults,missing_factorial=bad,
                cancelled_pairs=pairs,fourth_dimension=int(dims[4]))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(integration=integration(),unsigned_faults=tor(),hopf=hopf())
    target=Path(__file__).resolve().parent/'receipts/254_kimura.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('254 passed',out)
