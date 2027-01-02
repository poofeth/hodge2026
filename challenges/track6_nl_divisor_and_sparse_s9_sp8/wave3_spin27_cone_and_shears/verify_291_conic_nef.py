#!/usr/bin/env python3
"""Surface of conics. Check numerical intersections, scale exclusions and twists."""
from itertools import product
from pathlib import Path
from fractions import Fraction as Q
import json


def geometry():
    count=fault=0
    for d,n in product(range(1,28),[2,4,8,20]):
        D=n*d//2
        F=(0,1)
        C0=(1,-D)
        C1=(1,0)
        A=(2,0)
        def pair(x,y):
            return x[0]*y[0]*D+x[0]*y[1]+x[1]*y[0]
        assert pair(C0,C1)==0 and pair(C0,C0)==-D
        assert pair(A,A)==4*D and pair(A,C1)==n*d
        assert pair(A,F)==2 and pair(A,C0)==0
        for b,a in product([-1,-7,0,5,7],[0,-1,-D]):
            x=(b,a)
            assert pair(x,C0)==a<=0
            assert pair(x,C1)<=D*pair(x,F)
            count+=1
        fault+=pair(C1,C1)!=4*D
    assert fault
    return dict(tests=count,missing_square=fault)


def scales():
    # X = aP+bQ on the plane. Write z=u/v at the common zero.
    tests=excluded=wrong=0
    for p in (11,17):
        for a,b,s in product(range(p),range(1,p),range(1,p)):
            bad=[]
            for c in range(1,p):
                test=any((z*z+a)%p==(z*c*s+b)%p==0 for z in range(p))
                assert test==((a*c*c*s*s+b*b)%p==0)
                if test:bad.append(c)
                wrong+=test!=((a*c*c+b*b)%p==0)
                tests+=1
            assert len(bad)<=2
            excluded+=len(bad)
    assert wrong and excluded
    return dict(tests=tests,excluded=excluded,omitted_s=wrong)


def bound():
    checks=loss=0
    for r,U in product([1,2,3,5,17,100,10**10],[1,3,12,10**4]):
        W=24*(r+1)*U
        before=4*U**2+r*W**2+r-Q(1,2)
        cap=300*(r+1)**3*U**2
        assert before<=2*cap
        loss+=before>cap
        m=cap+1
        R=(r+1)*m+r*U
        for N in [2,3,4,16,1000]:
            for deg in [r*U,-r*U]:
                assert R-N>=(r+1)*m+deg-N-1
                checks+=1
    assert loss
    return dict(tests=checks,missing_half=loss)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(geometry=geometry(),scales=scales(),bound=bound())
    p=Path(__file__).resolve().parent/'receipts/291_conic_nef.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('291 passed',out)
