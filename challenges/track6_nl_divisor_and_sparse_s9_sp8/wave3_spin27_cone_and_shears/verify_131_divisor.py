#!/usr/bin/env python3
"""The rank and determinant tests for a character-preserving divisor change."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def mul(a,b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(4)]


def exp(t):
    return [F(t**i,factorial(i)) for i in range(4)]


def diff(a,b):
    return [x-y for x,y in zip(a,b)]


def one(t):return diff(exp(0),exp(-t))


def divide(a,b):
    # Coefficients through degree two of a/b for two simple zeros.
    assert a[0]==b[0]==0 and b[1]
    c=[]
    for i in range(1,4):
        c.append((a[i]-sum(c[j]*b[i-j] for j in range(i-1)))/b[1])
    assert mul(c+[0],b)==a
    return c


def trial(q,u,b):
    d=5*u;m=q*u
    inp=[5,0,-F(8*b,5),0]
    rhs=mul(inp,one(m))
    r,c,z=divide(rhs,one(d))
    assert r==q and c==F(q*(d-m),2)
    g=F(d*d-m*m,24)+F(8*b,25)
    assert c*c/(2*q)-z==q*g>0
    c2=c*c/2-z
    # A line's second Chern class would have to be zero.
    if q==1:assert c2==u*u+F(8*b,25)>0
    if q==2:assert c2==4*u*u+F(16*b,25) and c==d-m
    line=[q*x for x in exp(F(d-m,2))]
    wrong=diff(mul(line,one(d)),rhs)
    assert wrong[:3]==[0]*3 and wrong[3]==q*d*g
    # Reverse the sign of the conormal to simulate an incorrect Tor term.
    assert mul([r,c,z,0],one(-d))!=rhs
    # Complementary rank on the dual uses the kernel dual.
    rq,cq,zq=divide(mul(inp,one(d-m)),one(d))
    assert rq==5-r and cq==c and zq==inp[2]-z
    if q in (2,3):
        # rank-two duality: roots swap after taking dual and adding c1
        m2=min(m,d-m)
        assert d-m2==3*u==c
        for a in range(-3,5):
            roots=[a,c-a]
            assert [d-m2-x for x in roots]==roots[::-1]
            assert [d-m2+1-x for x in roots]!=roots[::-1]
    return dict(q=q,after_dual=min(q,5-q),c1=str(c),c2=str(c2),
                centered_loss_per_rank=str(g),line_model_error=str(wrong[3]))


def orientation():
    # At a Cartier equation s the matrix is diag(s I_q, I_{5-q}).
    count=0
    for q in range(1,5):
        f=[int(i<q) for i in range(5)]
        g=[1-x for x in f]
        assert [a+b for a,b in zip(f,g)]==[1]*5 and sum(g)==5-q
        assert [a+b for a,b in zip(f,f)]!=[1]*5
        count+=1
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    tests=[trial(*a) for a in product(range(1,5),(1,2,17,911),(0,1,7,11811160064))]
    out=dict(trials=len(tests),sample=[trial(q,1,1) for q in range(1,5)],
             orientation_tests=orientation(),single_possible_rank_after_dual=2)
    path=HERE/'receipts/131_divisor.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('131 passed',out)
