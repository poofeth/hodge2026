#!/usr/bin/env python3
"""Cyclic quotient local tests, normal degrees, and independent global examples."""
from itertools import product
from fractions import Fraction as F
from pathlib import Path
import json


def local():
    tests=faults=0
    for n in range(2,32):
        for a,b in product(range(2*n+1),repeat=2):
            j=(a-b)%n
            g=(0,0)if j==0 else (j,0)if a>=b else (0,n-j)
            u,v=a-g[0],b-g[1]
            assert min(u,v)>=0 and (u-v)%n==0
            s=min(u,v)
            assert (u-s)%n==(v-s)%n==0
            if j:
                assert (j,n)==(0+j,n-j+j)
                assert (n,n-j)==(j+(n-j),n-j)
                faults+=(a-b-((j+1)%n))%n!=0
            tests+=1
        for j in range(1,n):
            length=sum(i<j and i<n-j for i in range(n))
            assert length==min(j,n-j)<=n//2
    assert faults
    return dict(monomials=tests,wrong_character_faults=faults)


def global_examples():
    tests=lost=wrong=0;examples=[]
    # On P^4 take x,y,z general of degrees a,b,c with a+b=Nc.
    # Entries x,z^(N-j),z^j,y. Source -a,-c(N-j), target 0,jc-a.
    for n in range(2,21):
        for j,c in product(range(1,n),range(1,4)):
            m=n*c
            for a in range(1,m):
                b=m-a
                assert b==(j*c-a)+c*(n-j)
                s2=F((j*c-a)**2-a**2-(c*(n-j))**2,2)
                s3=F((j*c-a)**3+a**3+(c*(n-j))**3,6)
                P=F(m**4,12)+s2*s2-2*m*s3
                l=min(j,n-j)
                h=a*b*c;K=-5
                chi2=-(K+m+c)*h*l-l*(l-1)*c*h
                assert chi2%2==0
                assert P==chi2+(2*m+K)*l*h==m*h*l*(1-F(l,n))
                assert 0<P<=m*(n-1)*h
                lost+=l>1 and P!=m*h*(1-F(1,n))
                wrong+=P!=chi2+(m+K)*l*h
                tests+=1
                if (n,j,c,a)in ((2,1,1,1),(7,3,2,4),(12,5,1,7)):
                    examples.append([n,j,c,a,b,l,int(P)])
    assert lost and wrong==tests
    return dict(tests=tests,reduced_faults=lost,missing_twist=wrong,examples=examples)


def budget():
    n=bad=0
    for d,k,w in product(range(1,17),range(9),range(1,17)):
        first=d*(d+k)**2
        used=w*first//16
        finite=(first-used)*(d+k)
        assert finite+used*d<=d*(d+k)**3
        assert 12*d*(d+k)**3<16*(d+k)**4
        bad+=finite>0
        n+=1
    assert bad
    return dict(tests=n,missed_isolated=bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(local=local(),global_cases=global_examples(),budget=budget())
    path=Path(__file__).resolve().parent/'receipts/253_transverse_curve.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('253 passed',out)
