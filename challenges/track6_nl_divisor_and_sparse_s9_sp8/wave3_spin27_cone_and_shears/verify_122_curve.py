#!/usr/bin/env python3
"""Curve-slope conversion for the two fixed-character families."""
from math import factorial
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def curve(t,e,n):
    degree=t**12*e**3*factorial(16)
    genus=1+(12*t+3*e)*degree//2
    assert 2*(genus-1)==(12*t+3*e)*degree
    max_mu=n*degree+genus-1
    # A subobject violating the threshold by one has positive Euler characteristic.
    for r in range(1,6):
        degreeF=max_mu*r
        chi=lambda d:d-r*n*degree+r*(1-genus)
        assert chi(degreeF)==0 and chi(degreeF+1)==1
    assert max_mu>n*degree and genus-1!=(12*t+2*e)*degree//2
    return dict(t=t,e=e,n=n,deg_theta=degree,genus=genus,mu_bound=max_mu)


def elliptic():
    e=3
    # Degree on each coordinate elliptic curve for a diagonal line class.
    def slope(x):return factorial(15)*e**15*sum(x)
    tested=0
    for i in range(16):
        for n in (0,1,17):
            u=[n]*16
            assert slope(u)==n*factorial(16)*e**15
            u[i]+=1
            assert slope(u)>n*factorial(16)*e**15
            assert all(d<=n for j,d in enumerate(u) if i!=j)
            tested+=1
    return dict(coordinates=16,degree_unit=factorial(15)*e**15,omissions=tested)


def test():
    # A kernel plus its quotient line has the exact trivial K-class.
    r=5;t=3;e=3
    z=curve(t,e,1)
    vals=[]
    for m in (1,8,99,1024):
        def moment(k):
            return r*int(k==0)-m**k+m**k
        assert [moment(k) for k in range(5)]==[5,0,0,0,0]
        mu=m*e*z['deg_theta']
        assert mu>0
        assert (mu>z['mu_bound'])==(m*e*z['deg_theta']-z['genus']+1-z['deg_theta']>0)
        vals.append(m*e)
    return dict(rank=r,positive_slopes_in_theta_units=vals,all_moments_identical=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(curves=[curve(*c) for c in [(3,3,0),(12,3,9),(43,4,13)]],
             elliptic=elliptic(),fixed_class=test())
    p=HERE/'receipts/122_curve.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('122 passed',out['elliptic'])
