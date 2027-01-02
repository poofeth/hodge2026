#!/usr/bin/env python3
"""General-pair recovery versus the linear slope of the perturbed pencils."""
from math import isqrt
from itertools import product
from pathlib import Path
import json

def upper():
    rows=[]
    for d in (4,16):
        p=d-2;q=d+7;e=3;v=2;t=6
        C=17
        for n in (2,8,16,32,1024):
            R=(12*t if d==4 else 0)//e+p*n*v+3
            w=1+isqrt(q*R*R+C-1)
            extra=w*w-q*R*R-C
            assert 0<=extra<2*w
            assert (w-1)**2<q*R*R+C<=w*w
            assert w*w>q*(p*n*v)**2
            assert w<=n*((isqrt(q)+1)*(p*v+(12*t//e+3))+isqrt(C)+1)
            # Point counts in units where int_S H^2=1 with a fixed shift.
            points=w*w+19
            assert points==C+19+q*R*R+extra
            rows.append([d,n,R,w,extra,points])
    return rows
def bounds():
    cnt=bad=0
    for p,r,a in product((2,14),range(101),range(1,15)):
        l=p+1+a
        n=l+2*r-p+2
        original=l+r-p-1
        assert original+1<n-1
        assert original+r<n-1
        # Cost of ignoring the second multiplier in comparison.
        n0=l+r-p+2
        bad+=int(original+r>=n0-1)
        cnt+=1
    assert bad
    return dict(tests=cnt,too_short=bad)
def coprime():
    # x,y can share the data x*v,y*v only for regular v.
    # x,x*y instead allow the common rational solution 1/x.
    s=[(1,0),(0,1)]
    t=[(1,0),(1,1)]
    def survives(p,q,U):return all(i+p>=0 and j+q>=0 for i,j in U)
    for p,q in product(range(-4,5),repeat=2):
        assert survives(p,q,s)==(p>=0 and q>=0)
    assert survives(-1,0,t) and not survives(-1,0,s)
    return dict(pole=[-1,0],checks=81)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(cost=upper(),bounds=bounds(),poles=coprime())
    f=Path(__file__).resolve().parent/'receipts/220_point_cost.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('220 passed',out)
