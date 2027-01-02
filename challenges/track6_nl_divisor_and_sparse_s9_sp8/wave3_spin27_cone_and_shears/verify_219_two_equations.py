#!/usr/bin/env python3
"""Dyadic covers, polar section counts, and a special resultant family."""
from itertools import combinations_with_replacement,product
from math import comb,isqrt
from pathlib import Path
import json

def tiles(a):
    u=sorted([1<<(v.bit_length()-1) for v in a],reverse=True)
    Q=sum(v*v for v in a)
    m=1<<(isqrt(sum(v*v for v in u)).bit_length()-1)
    assert 16*m*m>Q and u[0]<=m
    grid=set();side=m;vacant=[(0,0)]
    for v in u:
        if not vacant:break
        while side>v:
            side//=2
            vacant=[(x+i*side,y+j*side)for x,y in vacant for i,j in product([0,1],repeat=2)]
        x,y=vacant.pop()
        for i,j in product(range(v),repeat=2):
            assert (x+i,y+j) not in grid
            grid.add((x+i,y+j))
    assert len(grid)==m*m and all(0<=x<m and 0<=y<m for x,y in grid)
    return [Q,m]
def pack():
    cnt=fail=0
    for n in range(1,7):
        for a in combinations_with_replacement([1,2,3,4,5,7,8,9,15],n):
            q,m=tiles(a)
            cnt+=1
            fail+=int(4*m*m<=q)
    assert fail
    return dict(tests=cnt,tightening_failures=fail)
def bounds():
    cnt=0
    for d,h,Q,b in product([4,5,16],[1,2,100,123445],[1,8,27,1000,1252231],[1,2,17,42,10000]):
        R=d*(1+isqrt(h*Q-1))
        r=(1+32*h*(d-1))*h*R
        assert comb(R+d,d)>h*Q*comb(R+d-2,d-2)
        s=32*h*(d-1)*b
        if b<=h*R:assert s+h*R<=r
        assert 2*comb(s-b+d,d-1)>=comb(s+d-1,d-1)
        assert b*comb(s+d-1,d-1)>32*h*b*b*comb(s+d-2,d-2)
        cnt+=1
    return cnt
def special():
    out=[]
    for d in (4,16):
        m=d//2
        # Degree at most 2m by the two-polynomial resultant.
        N=(8*m+1)**2
        assert 2*(m+1)>d
        assert 16*(2*m)**2<N
        assert N>2*m*isqrt(N)
        # The coefficient of the P^1 hyperplane in (H+m t)^2 is 2mH.
        assert (1+m)**2-m*m-1==2*m
        out.append(dict(d=d,m=m,N=N,forced_through=(N-1)//(2*m)))
    return out
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(pack=pack(),section_tests=bounds(),special=special())
    f=Path(__file__).resolve().parent/'receipts/219_two_equations.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('219 passed',out)
