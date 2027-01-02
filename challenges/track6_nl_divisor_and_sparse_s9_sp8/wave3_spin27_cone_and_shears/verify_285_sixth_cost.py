#!/usr/bin/env python3
"""Flag estimates for both tails with independent recurrence and index faults."""
from math import comb
from pathlib import Path
import json


def bounds():
    tests=one=bad=0
    # All single-column surface profiles. The inequalities summed in this step are linear.
    for m in range(6,32):
        js=range(-m-2,m+3)
        for i in range(-m+4,m-1):
            a=[int(u==i)for u in js]
            b=[int(u==2-i)for u in js]
            assert sum(a)==sum(b)==1
            for j in range(-m,m+1):
                Y1=sum(x for u,x in zip(js,a)if u<=j)
                Y2=sum(x for u,x in zip(js,a)if u>j)
                Y1p=sum(x for u,x in zip(js,b)if u<=1-j)
                assert Y2==Y1p and Y1+Y2==1
                one+=Y2!=sum(x for u,x in zip(js,b)if u<=-j)
                X1=sum(max(0,j-u+1)*x for u,x in zip(js,a))
                assert X1<=max(0,m+j)
                if j>=0:
                    X2=sum(x*max(0,min(j,u-1))for x,u in zip(a,js))
                    assert X2<=m
                    bad+=X2!=sum(x*max(0,min(j,u))for x,u in zip(a,js))
                tests+=1
    assert one and bad
    return dict(tests=tests,shift_fault=one,strict_tail_fault=bad)


def powers():
    # Compare numerical growth of the actual section formula and its leading term.
    H=37
    out=[]
    for q in [3,12,101,1000,1000000]:
        U=5*(H*comb(2*q+3,2)+comb(2*q+3,1))
        B=2*U+101*(q+2)**2
        m=q+B+4;J=2*m*B;N=m+J+2
        assert all(x>0 for x in [B,m,J,N])
        assert B<5000*q*q and m<5002*q*q
        assert N<51000000*q**4 and 3*m*J<8*10**11*q**6
        out.append([q,N//q**4,3*m*J//q**6])
    # Euler correction exact with no outside contributions.
    h=[0,7,37,14,0]
    chi=sum((-1)**i*a for i,a in enumerate(h))
    assert h[2]==chi+h[1]+h[3] and h[2]>h[1]+h[3]
    return dict(table=out,missed_euler=chi)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(flag=bounds(),powers=powers())
    p=Path(__file__).resolve().parent/'receipts/285_sixth_cost.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('285 passed',out)
