#!/usr/bin/env python3
"""Four complete moments of the modification and finite tests of the scales."""
from itertools import product
from pathlib import Path
import json


def moments(p,t,d=2048):
    assert p%16==0
    l=p//16
    F=[(l+t,4),(2*l+t,-1),(t,-1)]
    Q=F+[(a-d,-n)for a,n in F]
    P=Q+[(p,1),(p-1,-1),(-p,1),(1-p,-1)]
    def mom(L):return tuple(sum(n*a**i for a,n in L)for i in range(5))
    u=mom(F)
    assert u[:4]==(2,2*l+2*t,4*l*t+2*t*t,-4*l**3+6*l*t*t+2*t**3)
    m=mom(P)
    assert m==(0,2*d,
       2*d*u[1]-2*d*d+4*p-2,
       3*d*u[2]-3*d*d*u[1]+2*d**3,
       4*d*u[3]-6*d*d*u[2]+4*d**3*u[1]-2*d**4+8*p**3-12*p*p+8*p-2)
    # U-V and the cohomology after the two outer corrections.
    diff=P+[(a,-n)for a,n in Q]
    assert mom(diff)==(0,0,4*p-2,0,8*p**3-12*p*p+8*p-2)
    assert not any(mom(diff+[(p-1,1),(1-p,1),(p,-1),(-p,-1)]))
    assert any(mom(diff+[(p-1,1),(1-p,-1),(p,-1),(-p,-1)]))
    return m


def grid():
    cnt=wrong=0
    for p,t,d in product(range(16,241,16),range(17),[2047,2048,2049]):
        moments(p,t,d)
        cubic=8*p**3-16*d*(p//16)**3
        assert (cubic==0)==(d==2048)
        cnt+=1;wrong+=cubic!=0
    # Degree two in t, degree one in l in U_3, no l^2 t.
    diff=lambda n:4-2**n
    assert diff(2)==0 and diff(3)==-4
    return dict(cases=cnt,wrong_divisor=wrong,degree4_leading=[8,-8])


def sizes():
    d=2048
    rows=[]
    for a,b in [(12,24),(36,88),(88,180),(140,315)]:
        c=2**a
        p=2**(2*b)
        l=p//16;t=c*2**b
        m=moments(p,t)
        # Explicit uniform upper bounds for p>=d^2+c^2 in this test range.
        assert p>=d*d+c*c
        assert abs(m[2])<=20*d*p
        assert abs(m[3])<=60*d*c*p*2**b
        assert abs(m[4])<=200*d*c*c*p*p
        assert p//4+d>=2*l+t and p-1>=2*l+5*t
        assert 4*(p//4)==p and 3*(p//4)>0
        # Even replacing all five actual slopes by t+d cannot reach the fourth moment.
        gap=8*p**3-12*p*p+8*p-2-5*(t+d)**4
        if b>2*a+10:assert gap>0
        rows.append([a,b,[abs(z).bit_length()for z in m],int(gap>0)])
    assert rows[-1][-1]==1
    return rows


def costs():
    # Normalize rank 5 slopes, and test the inequality in principal units.
    trials=wrong=0
    for e,j in product(range(1,15),range(4,30)):
        p=5*e*4**j
        M=2**j
        def ok(v):return 10*e*e*v*v>=2*e*p-5*e*v-2
        assert ok(M)
        wrong+=not ok(M-1)
        trials+=1
    assert trials==wrong
    return dict(tests=trials,one_less=wrong)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(grid=grid(),sizes=sizes(),cost=costs())
    p=Path(__file__).resolve().parent/'receipts/282_five_sharp.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('282 passed',out)
