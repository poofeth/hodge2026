#!/usr/bin/env python3
"""Rank-unrestricted curve failures: the flag class and all omitted-direction bounds."""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb
from random import Random
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parent

def elementary(x,j):
    return sum(prod(v) for v in combinations(x,j))
def prod(x):
    s=1
    for z in x:s*=z
    return s

def flags():
    count=0
    for roots in product(range(-3,6),repeat=4):
        c=[elementary(roots,j) for j in range(5)]
        m=c[1];A=m*m-c[2];B=m**3-2*m*c[2]+c[3]
        # Coefficient of h^2 in (m-h) prod(h+root)
        J=m*c[2]-c[3]
        assert J==m*A-B
        if all(x>0 for x in roots):assert J>0 and B>0
        count+=1
    # In 4x5 matrices impose rank<=2 on the first three columns and <=3 on all.
    strata=[]
    for r in range(3):
        for s in range(r,min(3,r+2)+1):
            dimension=(7-r)*r+2*r+(s-r)*(4-r+2-(s-r))
            assert dimension<=17
            strata.append([r,s,20-dimension])
    assert [z for z in strata if z[2]==3]==[[2,3,3]]
    return dict(roots=count,strata=strata)

def omitted():
    rng=Random(161)
    count=0;neq=0
    for _ in range(100):
        x=[rng.randrange(-150,50) for _ in range(16)]
        U=rng.randint(1,50);k=rng.randint(1,7);m=rng.randint(1,200)
        if sum(x)>=0:x[0]-=sum(x)+100
        s=F(-sum(x),16)
        p=[-F(y)/(16*s) for y in x]
        b=(sum(y*y for y in p)-1)/2
        assert sum(p)==1
        vs=0
        for i in range(16):
            y=x[:i]+x[i+1:]
            w=F(sum(y),15);v=F(elementary(y,2),105)
            h=b+p[i]*(1-p[i]);vs+=h
            val=F(105,1)/(16*s)**2*((U-5*k)*w-v)
            target=h-F(7,16*s)*(U-5*k)*(1-p[i])
            assert val==target
            d=F(105,1)/(16*s)**2*(-m*w-((U-5*k)*w-v))
            assert d==F(7,16*s)*(m+U-5*k)*(1-p[i])-h
            neq+=int(h!=b-p[i]*(1-p[i]))
            count+=1
        assert vs==14*b
    assert neq>0
    return dict(tests=count,sign_faults=neq)

def extremal():
    cnt=0;admissible=0
    # Bound 2b <= c-a+16ac-1 and obstruction when a+2c<1.
    for i,j in product(range(41),range(1,41)):
        a,c=F(i,40),F(j,40)
        if a+2*c>=1:continue
        assert 0<2/(1+a)-1/(1-c)<=1
        gap=c+2*a-(c-a+16*a*c-1)/2
        assert gap>0
        if 16*a>=1:
            assert gap>=(16*a*a-7*a+3)/4 and (16*a*a-7*a+3)/4>=F(143,256)
        cnt+=1
    worst=None
    for j in range(1,16):
        for z in range(1,450):
            c=F(z,500)
            a=((16-j)*c-1)/j
            if a<=0 or a>5:continue
            b=((16-j)*c*c+j*a*a-1)/2
            assert 2*b==c-a+16*a*c-1
            lo=-a+b/(1+a)
            hi=c+b/(1-c)
            if lo>0:
                admissible+=1
                assert hi>2*lo
                worst=hi/lo if worst is None else min(worst,hi/lo)
    # Equal-weight scalar test alone permits a finite escape.
    p=[-F(1)]*3+[F(4,13)]*13
    b=(sum(y*y for y in p)-1)/2
    assert sum(p)==1 and b>0
    t=F(2,3)*14*b/15
    assert t*15<=14*b<=2*t*15
    assert any(not t*(1-x)<=b+x*(1-x)<=2*t*(1-x) for x in p)
    return dict(bounded_box=cnt,positive_pairs=admissible,least_test_ratio=str(worst),
                scalar_only=[str(b),str(t)],completed_square=[16,-7,3])

def curves():
    # Minimum possible Hilbert function of a length-n projective scheme.
    for n in range(1,401):
        assert sum(n-min(j+1,n) for j in range(n))==n*(n-1)//2
        assert n-n*(n-1)//2==1-(n-1)*(n-2)//2
    return 400

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(flag=flags(),omitted=omitted(),extrema=extremal(),genera=curves())
    f=ROOT/'receipts/161_curve_escape.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('161 passed',out['extrema'],out['omitted'])
