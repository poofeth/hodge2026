#!/usr/bin/env python3
"""Filtered H^1, simultaneous twists, curve versus surface failures."""
from itertools import product
from math import comb,isqrt
from pathlib import Path
import json

def threshold(C):
    def m(v):
        return (isqrt(8*v+1)-1)//2
    a=m(C)
    b=m(C+comb(a+1,2))
    return a,b
def check():
    tests=0
    for C in range(25000):
        a,b=threshold(C)
        assert 0<=a<=b and comb(a+1,2)<=C<comb(a+2,2)
        assert comb(b+1,2)-comb(a+1,2)<=C<comb(b+2,2)-comb(a+1,2)
        assert b*b<=4*C
        tests+=1
    return dict(checked=tests,rows=[[C,*threshold(C)]for C in (0,1,2,3,100,500,10**8,10**50)])

def cohomology():
    # K_{j-1} -> K_j -> H^1(F(j)) with kernel of dimension b_j
    # and image in the last vector space of dimension t_j.
    counts=bad=0
    rows={(k,k,0,0) for k in range(4)}
    for _ in range(5):
        new=set()
        for K,initial,s,used in rows:
            for e in range(4):
                for kept in range(e+1):
                    for lost in range(K+1):
                        nxt=K-lost+kept
                        assert used+lost<=initial+s+e-nxt
                        counts+=1
                        bad+=used+lost>initial+s+e-nxt-initial
                        new.add((nxt,initial,s+e,used+lost))
        rows=new
    assert bad>0
    return dict(transitions=counts,forget_initial=bad,states=len(rows))

def profiles():
    tests=0
    for C in (0,2,3,7,800):
        lo,hi=threshold(C)
        for d,r,b in product((4,16),(2,5,17),(0,3,25)):
            t=max(1,b+hi)
            n=4*r*t+2*d-3
            for z in range(b+lo,b+hi+1):
                assert n-(t-z)>=4*r*z+2*d-3
                assert comb(z-b+2,2)>C
                tests+=1
    # The torsion warning over a discrete valuation ring. Successive
    # quotients each cost one generator although the first module has one.
    sizes=[]
    for exponent in (2,3,20):
        generator_counts=[int(k!=0)for k in range(exponent,-1,-1)]
        assert sum(generator_counts[:-1])>generator_counts[0]
        sizes.append([exponent,generator_counts[0],sum(generator_counts)])
    return dict(margins=tests,dvr=sizes)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(window=check(),steps=cohomology(),ranks=profiles())
    f=Path(__file__).resolve().parent/'receipts/240_telescope.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('240 passed',out)
