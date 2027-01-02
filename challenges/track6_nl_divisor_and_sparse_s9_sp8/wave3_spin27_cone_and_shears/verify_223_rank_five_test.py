#!/usr/bin/env python3
"""Newton identities and an independent Sturm certificate for ranks through five."""
from fractions import Fraction as F
from itertools import permutations,combinations
from math import gcd,lcm,factorial,prod
from pathlib import Path
import json

B=[[1]*5,[1,F(7,4),F(5,2),F(13,4),4],[1,F(5,2),F(31,6),9,14],
   [1,F(13,4),9,F(441,20),F(231,5)],[1,4,14,F(231,5),154]]
def trim(a):
    while len(a)>1 and a[-1]==0:a.pop()
    return a
def add(*a):
    r=[F(0)]*max(map(len,a))
    for v in a:
        for j,x in enumerate(v):r[j]+=x
    return trim(r)
def scale(a,x):
    return trim([u*x for u in a])
def mul(*a):
    v=[F(1)]
    for b in a:
        w=[F(0)]*(len(v)+len(b)-1)
        for i,x in enumerate(v):
            for j,y in enumerate(b):w[i+j]+=x*y
        v=trim(w)
    return v
def ev(a,t):
    r=0
    for u in a[::-1]:r=r*t+u
    return r
def det(a):
    n=len(a)
    return add(*(scale(mul(*(a[i][p[i]]for i in range(n))),(-1)**sum(i>j for i,j in combinations(p,2)))
                 for p in permutations(range(n))))
def sturm(f):
    r=[f,[i*v for i,v in enumerate(f)if i]]
    while True:
        q,p=r[-2].copy(),r[-1]
        while len(q)>=len(p)and any(q):
            q=add(q,scale([F(0)]*(len(q)-len(p))+p,-F(q[-1])/p[-1]))
        if not any(q):break
        r.append(scale(q,-1))
    assert len(r[-1])==1
    return r
def changes(s,y):
    a=[ev(p,y)if y is not None else p[-1]for p in s]
    a=[x>0 for x in a if x]
    return sum(i!=j for i,j in zip(a,a[1:]))
def primitive(p):
    n=lcm(*(x.denominator for x in p))
    a=[int(x*n)for x in p]
    g=gcd(*a)
    return [x//g for x in a],str(F(g,n))
def coeffs(r):
    s=[[F(2)],[F(1)]]
    c=[F(1,2),F(-3,r)]
    for j in range(2,9):s.append(add(s[-1],scale(mul(s[-2],c),-1)))
    C=[[F(1)]]+[scale(s[j],F(2*factorial(j)*r**(j-1),factorial(2*j)))for j in range(1,9)]
    assert C[:3]==[[1],[1],[0,1]]
    assert C[4]==[F(-r**3,1680),F(12*r*r,1680),F(36*r,1680)]
    return C
def test4():
    C=coeffs(4)
    # c_4 - 6/35*h^2 is a negative square, while 6/31 is necessary.
    p=add(C[4],[0,0,F(-6,35)])
    assert p==scale(mul([F(-2,3),1],[F(-2,3),1]),F(-3,35))
    assert B[2][2]==F(31,6)<F(35,6)
    h=F(2,3)
    assert ev(p,h)==0
    gap=ev(C[4],h)-F(6,31)*h*h
    assert gap<0
    # Dropping the lower-right test would admit this value.
    assert h>=F(4,7)
    return dict(maximum_ratio='6/35',necessary='6/31',gap=str(gap),
                ranks_2_3=[str(F(r,6))for r in (2,3)])
def test5():
    C=coeffs(5);M=[[scale(C[i+j],B[i][j])for j in range(5)]for i in range(5)]
    ds=[det([row[:k]for row in M[:k]])for k in range(2,6)]
    assert list(map(len,ds))==[2,4,7,11]
    q,n=primitive(ds[-1])
    assert q[-1]%17 and all(ev(q,a)%17!=0 for a in range(17))
    lo,hi=586945065817,731106764961
    X=[F(4,7),F(lo,10**12),F(lo+1,10**12),F(hi,10**12),F(hi+1,10**12),None]
    s=sturm(ds[-1])
    v=[changes(s,y)for y in X]
    assert [i-j for i,j in zip(v,v[1:])]==[0,1,0,1,0]
    assert [ev(ds[-1],p)>0 for p in X[:-1]]==[False,False,True,True,False]
    for p in ds[:-1]:
        t=sturm(p)
        assert changes(t,X[1])==changes(t,X[4])
        assert ev(p,F(2,3))>0
    good=F(2,3);bad=F(3,4)
    assert all(ev(p,good)>0 for p in ds)
    assert ev(ds[0],bad)>0 and ev(ds[-1],bad)<0
    return dict(B=[[str(x)for x in row]for row in B],newton=[[str(x)for x in row]for row in C],
                determinant_ascending=q,factor=n,sturm=v,lower_1e12=[lo,lo+1],upper_1e12=[hi,hi+1],
                no_rational_root_mod=17,positive=[str(ev(p,good))for p in ds],
                planted_fourth=str(bad),planted_det=str(ev(ds[-1],bad)))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(four=test4(),five=test5())
    f=Path(__file__).resolve().parent/'receipts/223_rank_five_test.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('223 passed',out['four'],out['five']['sturm'])
