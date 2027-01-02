#!/usr/bin/env python3
"""Four shifted Euler moments of a middle term, dual facets and integral outer cost."""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb
from pathlib import Path
import json

N=16
def values(q,m,k):
    # Four elementary moments of k highs and N-k lows.
    return [sum(F(comb(k,i)*comb(N-k,j-i),comb(N,j))*q**i*m**(j-i)
                for i in range(j+1)) for j in range(5)]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def poly(x,t):return sum(a*t**j for j,a in enumerate(x))
def verify():
    U=[values(1,-1,k) for k in range(N+1)]
    # Use column-linear combinations in elementary-moment coordinates.
    w=[1,0,12,0,-13]
    r=[dot(w,u)for u in U]
    assert [i for i,x in enumerate(r)if not x]==[0,8,16]and min(r)==0
    assert all(x==F(k*(N-k)*(8-k)**2,210)for k,x in enumerate(r))
    # The ratio 13/12 is optimal among symmetric combinations with
    # zero evaluation at both endpoints. The two controls fail at 8 or 16.
    assert min(dot([1,0,13,0,-14],u) for u in U)<0
    assert min(dot([1,0,12,0,-14],u) for u in U)<0
    return dict(penalty=list(map(str,r)),middle=list(map(str,U[8])),optimal_coefficient=12)
def square_cases():
    # Normalization of the mixed characteristic term from the integral
    # diagonal pair data of the Gaussian marking.
    sums=[6 if i//2==j//2 else (4 if i%2==j%2 else 2)
          for i,j in combinations(range(16),2)]
    assert sum(sums)==384 and F(sum(sums),len(sums))==F(16,5)
    assert min(sums)==2
    def gain(u):return (1-u*u)*(1+13*u*u)
    out={n:gain(n) for n in range(6)}
    assert out=={0:1,1:0,2:-159,3:-944,4:-3135,5:-7824}
    assert 5+14<F(192,5)*F(1,2)<=5+15
    assert 5+14-159<0
    return dict(primitive_factor='16/5',penalty_by_integer=out,necessary_flats_at_half=15)
def all_signs():
    # Nonconstant multi-affine test polynomial. Form the distribution by
    # evaluation on the opposite signs, then recover all mixed entries.
    n=6;args=[F(-3,2),F(7,3)]
    slopes=[[F((i+v)%4-1,2)for i in range(n)]for v in range(5)]
    weights=[1,3,4,8,5];mass=sum(weights)
    tests=0
    from math import prod
    p={}
    for t in product(args,repeat=n):
        p[t]=sum(w*prod((x-y)/(args[1]-args[0])*(1 if y==args[0] else -1)
                        for x,y in zip(s,t))for s,w in zip(slopes,weights))
        assert p[t]>0
    assert sum(p.values())==mass
    for j in range(n+1):
        for I in combinations(range(n),j):
            obs=sum(w*prod((sum(args)-t[i])for i in I)for t,w in p.items())
            exp=sum(w*prod(s[i] for i in I)for s,w in zip(slopes,weights))
            assert obs==exp
            tests+=1
    assert sum(w*t[0]for t,w in p.items())!=sum(w*s[0]for s,w in zip(slopes,weights))
    return dict(dimension=n,rank=mass,recaptured=tests)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(symmetric=verify(),integers=square_cases(),orientation=all_signs())
    f=Path(__file__).resolve().parent/'receipts/233_twist_signs.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('233 passed',out)
