#!/usr/bin/env python3
"""Surface Hilbert index and the two complementary rank-two tests."""
from itertools import product
from math import comb,factorial
from pathlib import Path
from functools import lru_cache
import json


@lru_cache(None)
def h(t,e,x):
    return sum((-1)**(l+j)*comb(12,l)*comb(2,j)*(x-t*l-e*j)**16
               for l in range(13)for j in range(3))


def tests():
    total=wrong=0
    for t,e,b,k in product([3,6],[3,4],[1,151],[-31,0,6,17]):
        K=12*t+2*e
        R=k*e
        delta=-384*b*factorial(14)*t**12*e**2
        y=sum((-1)**(l+j)*comb(12,l)*comb(2,j)*(-384*b)*(R-t*l-e*j)**14
              for l in range(13)for j in range(3))
        assert y==delta
        goal=5*h(t,e,R)+delta
        c=2*h(t,e,K+e)-4*h(t,e,R)-delta
        assert c
        total_index=h(t,e,R)
        for P,C in [(R,c+79),(K-R,-79)]:
            a=K+e-P
            m=10**9
            T=m*e-a+P
            assert K+m*e-2*a==T-e
            assert a+P==K+e
            N=h(t,e,T)+C
            assert N-1>h(t,e,T-e)
            total_index+=h(t,e,K+e)+h(t,e,T)-N
            wrong+=N-1<=h(t,e,T+e)
            total+=1
        assert total_index==goal and total_index+c!=goal
    assert total==wrong
    return dict(tests=total,wrong_dual=wrong)


def deletion():
    trials=broken=0
    for n in range(3,26):
        # Any n evaluations have full rank by Vandermonde.
        w=[(-1)**i*comb(n,i)for i in range(n+1)]
        assert all(w)
        assert all(sum(c*x**j for x,c in enumerate(w))==0 for j in range(n))
        broken+=sum(c*x**n for x,c in enumerate(w))!=0
        trials+=1
    assert trials==broken
    return dict(trials=trials,one_more_condition=broken)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(twists=tests(),deletion=deletion())
    path=Path(__file__).resolve().parent/'receipts/299_two_twists.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('299 passed',out)
