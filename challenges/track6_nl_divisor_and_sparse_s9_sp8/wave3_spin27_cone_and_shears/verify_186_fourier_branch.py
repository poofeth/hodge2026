#!/usr/bin/env python3
"""Recover graded ranges and test uniform estimates on a moving branch."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

def restriction():
    count=0;row=[]
    for a,J,b in product([3,4,16,39],range(11),[1,7,381,2**20]):
        x=F(4*J+1,a)**2
        D=F(16*b,a*a)
        y=x
        for i in range(1,13):
            y=5*y+2*D/5
            assert y==5**i*x+F(2,5)*D*(5**i-1)/4
        if a==3 and J in (0,3) and b==1:row.append([a,J,b,str(y)])
        count+=1
    assert 5**12==244140625
    return dict(flag_length=12,multiplier=5**12,examples=row,tests=count)

def exponents():
    cnt=bad=0
    for j,m,k,n in product(range(-15,16),range(1,16),(1,2),range(-12,13)):
        d=F(abs(j))+F(1,4)
        if m+abs(n)>k*d:
            halves=[k*d-(m+n),k*d-(m-n)]
            assert min(halves)<0 and 8-k>0
            bad+=int(max(halves)>=0)
            cnt+=1
    assert bad
    eps=F(1,17)
    assert eps<F(1,8) and 4*eps>F(1,8)
    return dict(tests=cnt,one_half_faults=bad,cover_fault=[str(eps),str(4*eps)])

def split():
    # Exactness in the gap needs to hold on fibers. Unit pivots can
    # be canceled even after varying the retained free modules.
    samples=0
    for width in range(1,31):
        for j in range(-width,width+1):
            for l in range(-width,j+1):
                s=4*l+2-4*j
                assert (s>1)==(l==j)
                assert all(s+1-4*z<0 for z in range(1,13))
                degrees=[(0 if s>1 else 16)+p for p in [-1,0,1]]
                assert not set(degrees).intersection(range(2,15))
                assert (max(degrees)<=1)==(l==j)
                samples+=1
    # A differential t between the truncation degrees gives a counterexample
    # to commutation with base change when the fiber gap is absent.
    # Over k[t], ker(t)=0, but over t=0 the kernel is k.
    def rank_at_zero(poly):return int(poly[0]!=0)
    def rank_over_field(poly):return int(any(poly))
    t=[0,1]
    assert 1-rank_over_field(t)==0 and 1-rank_at_zero(t)==1
    return dict(level_pairs=samples,omitted_fiber_gap=[0,1],min_cut_degree=16-12-1)

def conservation():
    # A central monad with rank 5, ch_1=0, and pure Z second
    # would require a positive polar remainder for positivity
    # if arbitrary individual signed second terms were allowed.
    n=bad=0
    for a,b,d in product(range(-12,13),range(1,17),range(1,9)):
        r=[a,5-2*a,a]
        levels=[-d,0,d]
        assert sum(r)==5 and sum(x*y for x,y in zip(r,levels))==0
        M=sum(x*y*y for x,y in zip(r,levels))
        assert M==2*a*d*d
        lam=[M+b*e for e in [48,-8,8,0]]
        assert (min(lam)>=0)==(a*d*d>=4*b)
        bad+=int(min(lam)<0 and M>=4*b)
        n+=1
    assert bad>0
    return dict(tests=n,half_threshold_faults=bad)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(restriction=restriction(),exponents=exponents(),split=split(),sign=conservation())
    f=Path(__file__).resolve().parent/'receipts/186_fourier_branch.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('186 passed',out)
