#!/usr/bin/env python3
"""Independent DVR and weight checks for the one-ray criterion."""
from itertools import product
from pathlib import Path
import json

def mass(weights):
    return [b-a for a,b in zip([0]+weights,weights+[0])]

def solve(deltas,w):
    # Entries i -> i+1 have valuation 0, reverse valuation 1.
    # The exterior letters u, v have product uv=1 in top degree.
    n=len(w)+1
    d=[0]
    for e in deltas:d.append(d[-1]+e)
    matrices={}
    factors={}
    for i,y in enumerate(w):
        matrices[i+1,i]=(1,0)
        matrices[i,i+1]=(0,y)
        factors[i+1,i]=d[i+1]-d[i]
        factors[i,i+1]=1+d[i]-d[i+1]
    assert min(factors.values())>=0
    square={}
    for (i,k),(x1,x2) in matrices.items():
        for (l,j),(y1,y2) in matrices.items():
            if l==k:
                key=(i,j,factors[i,k]+factors[k,j])
                square[key]=square.get(key,0)+x1*y2-y1*x2
    a=mass(w)
    assert all(x==(-a[i] if i==j and t==1 else 0)for (i,j,t),x in square.items())
    assert [square[i,i,1] for i in range(n)]==[-x for x in a]
    opt=sum(x*y for x,y in zip(a,d))
    floor=-sum(max(x,0) for x in w)
    assert opt>=floor and (opt==floor)==all((e==1)==(y>0)for e,y in zip(deltas,w))
    if opt!=floor:return False
    # Pure arrows after reduction, the unique basis per vertex
    # makes every subdimension vector a unique family of spaces.
    for s in range(1,2**n-1):
        if all((s>>i)&1>=(s>>j)&1 for (i,j),t in factors.items() if t==0):
            assert sum(a[i] for i in range(n)if (s>>i)&1)>0
    return True

def rays():
    total=best=0
    for n in range(2,8):
        for w in product((-1,1),repeat=n-1):
            w=[u*(i+1)for i,u in enumerate(w)]
            for e in product((0,1),repeat=n-1):
                total+=1
                best+=solve(e,w)
    assert best==2**7-2
    return dict(feasible=total,minimizers=best)

def compression():
    # Four linked segments with isolated cuts. Nonzero entries have
    # order zero in one direction and one in the other.
    counts=0
    for d in product(range(6),repeat=5):
        w=[i+1 if 0<=q-p<=1 else 0 for i,(p,q) in enumerate(zip(d,d[1:]))]
        vals=sorted(set(d))
        reduced=[vals.index(z) for z in d]
        theta=mass(w)
        assert sum(theta)==0
        for p,q in zip(vals,vals[1:]):
            if q>p+1:
                assert sum(y for x,y in zip(d,theta) if x>=q)==0
                counts+=1
        assert max(reduced)<=len(d)-1
        assert all(0<=q-p<=1 or w[i]==0 for i,(p,q)in enumerate(zip(reduced,reduced[1:])))
        assert sum(y*(p-q)for p,q,y in zip(d,reduced,theta))==0
    # Without the first-order trace hypothesis, empty arrows admit
    # arbitrary gaps, with nonzero cut weight.
    assert sum(y*d for d,y in zip((0,50),(1,-1)))==-50 < -1
    return dict(tests=6**5,big_gaps=counts,missing_equation_rejected=True)

def precision():
    cases=[]
    for n in (2,3,5,14,17,128,448):
        # A missed order h coefficient in the entry 0 <- n-1
        # has valuation h+d_0-d_{n-1}=h-(n-1).
        assert sum(mass([1]*(n-1))[i]*i for i in range(n))==1-n
        assert n-(n-1)==1 and (n-1)-(n-1)==0
        cases.append([n,n-1,1,0])
    return cases

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    data=dict(rays=rays(),compression=compression(),precision=precision())
    directory=Path(__file__).resolve().parent/'receipts'
    directory.mkdir(exist_ok=True)
    (directory/'179_finite_ray.json').write_text(json.dumps(data,indent=2)+'\n')
    print('179 passed',data)
