#!/usr/bin/env python3
"""Double Koszul, curve layers, both dual section counts and quartic thresholds."""
from itertools import product
from math import comb, factorial
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json


@lru_cache(None)
def fourfold(t,x,r,b):
    return sum((-1)**i*comb(12,i)*(r*(x-i*t)**16-384*b*(x-i*t)**14)
               for i in range(13))


def koszul():
    n=lost=dual=0
    for e,t,b,m,u in product((3,5,7,8),(1,2,5),(1,127),range(1,6),(0,2,7,71)):
        a=[u,-u,2*u,-2*u,-m]
        kap=F(12*t,e);d=m+kap+1;k=kap+2*d
        h=t**12*e**4*factorial(16);nu=d*d*h
        s=sum(i*i for i in a)
        def surface(j,r=1,b=0):
            return sum((-1)**q*comb(2,q)*fourfold(t,int(e*(j-q*d)),r,b)
                       for q in range(3))
        chi=surface(0)
        assert 12*chi==nu*(k*k+13*kap**2/24+2*kap*d+3*d*d)
        assert 2*(surface(m)-chi)==(m-k)*m*nu
        E=sum(surface(-x,5,b)for x in a)
        assert E==25*chi+nu*(F(5*s,2)-F(8*b,e**2)-5*m*k/2)
        dual+=sum(surface(x,5,b)for x in a)!=E
        lost+=E!=25*chi+nu*(F(5*s,2)-F(8*b,e**2))
        assert m-k+kap==m-2*d<0
        n+=1
    assert dual==lost==n
    return dict(tests=n,wrong_dual=dual,lost_canonical=lost)


def sections():
    n=bad=cases=miss=0
    for q in range(-180,181):
        t=F(q,7)
        for nu in (1,5,70):
            it=sum(nu*(t-i)+1 for i in range(int(t//1)+1))
            assert it<=nu*(t+2)**2/2
            bad+=it>nu*(t+1)**2/2
            n+=1
    for x in product(range(-3,4),repeat=5):
        m=-sum(x)
        if m<1:continue
        kap=F(12,7);d=m+kap+1;k=kap+2*d
        s=sum(a*a for a in x)
        deltas=[a-b for a,b in product(x,repeat=2)]
        assert sum(i*i for i in deltas)==10*s-2*m*m
        squares=sum((i+m+2)**2+(i+m+k+2)**2 for i in deltas)
        rhs=20*s-4*m*m+25*((m+2)**2+(m+k+2)**2)
        assert squares==rhs
        assert rhs-5*s+5*m*k<=15*s+378*d*d
        miss+=squares!=sum((i+m+2)**2+(i+m+2)**2 for i in deltas)
        cases+=1
    assert bad and cases==miss
    return dict(line_tests=n,small_shift=bad,orientations=cases,missed_twist=miss)


def compare():
    # Keep exact margins in the worst permitted directions.
    cost=25*(F(3,2)**2+F(7,2)**2)+15
    assert cost<=378
    c=F(1,4)-F(1,30)
    assert c==F(13,60)
    gap=lambda x:c*x*x-15*x-378
    assert gap(100)>0 and 2*c*100>15 and gap(81)<0
    assert 8*100>=16*5
    assert 4*100<5*9**2
    assert 4*100>=5*8**2
    return dict(cost=str(cost),at_ten=str(gap(100)),fault_nine=str(gap(81)))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(koszul=koszul(),sections=sections(),quartic=compare())
    target=Path(__file__).resolve().parent/'receipts/258_jacobian_surface.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('258 passed',out)
