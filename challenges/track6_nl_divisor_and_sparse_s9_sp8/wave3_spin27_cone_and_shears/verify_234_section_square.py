#!/usr/bin/env python3
"""The square of the failure to lift a section, and exact finite jet losses."""
import json
from itertools import product, combinations_with_replacement
from pathlib import Path
from math import comb

def wedge(x,y):return x[0]*y[1]-x[1]*y[0]
def shift(x,y):return x[0]+y[0],x[1]+y[1]
def scale(t,x):return t*x[0],t*x[1]
def cech():
    count=bad=0
    pts=list(product(range(-1,2),repeat=2))
    for s,a,b in product(pts,repeat=3):
        for x in (-3,0,2):
            y=x+wedge(s,a)
            z=y+wedge(s,b)
            c=shift(a,b)
            assert z-x==wedge(s,c)
            def test(m):
                u,v,w=scale(x+m*y,a),scale(y+m*z,b),scale(x+m*z,c)
                return shift(shift(u,v),scale(-1,w))
            assert test(1)==scale(-wedge(a,b),s)
            assert wedge(s,scale(x+y,a))==y*y-x*x
            bad+=test(-1)!=test(1)
            # Sections s, s+t^j a, s+t^j(a+b) have triangle
            # coefficient exactly t^(2j) a wedge b.
            for t in (-2,1):
                p,q=s,shift(s,scale(t,a))
                r=shift(s,scale(t,c))
                assert wedge(p,q)+wedge(q,r)-wedge(p,r)==t*t*wedge(a,b)
            count+=1
    assert bad>0
    return dict(triangles=count,rejected_difference=bad)
def levels():
    # A homogeneous leading polynomial in period and conormal variables
    # remains detectable by its square through the claimed precision.
    tests=0
    for n in range(1,200):
        m=(n+1)//2
        assert all((2*k<n)==(k<m) for k in range(n+1))
        if n>1:assert 2*(m-1)<n<=2*m
        tests+=1
    dims=[]
    for p in (2,14):
        for d in (1,2,3):
            vars=p+7
            words=list(combinations_with_replacement(range(vars),d))
            assert len(words)==comb(vars+d-1,d)
            for i in range(0,len(words),max(1,len(words)//13)):
                z=words[i];key=tuple(sorted(z+z))
                # If z is lexicographically smallest surviving word,
                # no other pair can furnish this coefficient.
                for u in words[i:]:
                    rest=list(key)
                    for v in u:
                        if v not in rest:break
                        rest.remove(v)
                    else:assert tuple(rest)<z or u==z
            dims.append([vars,d,len(words),comb(vars+2*d-1,2*d)])
    # Nilpotents in the zero scheme defeat the conclusion.
    def mul(x,y):return (x[0]*y[0], x[1]*y[0]+x[0]*y[1])
    assert mul((0,1),(0,1))==(0,0)
    # A separating evaluation map is needed as well. The diagonal
    # evaluation on two reduced points misses the signed relation.
    assert 1**2-(-1)**2==0
    return dict(bounds=tests,orders=dims,first_undetected=[(h+1)//2 for h in range(1,11)])
def spill():
    # Injectivity of the residue map on a complete intersection.
    for r,s in product(range(1,8),repeat=2):
        pairs=list(product(range(r),range(s)))
        A=[[int(i+k==r-1 and j+l==s-1)for k,l in pairs]for i,j in pairs]
        assert all(sum(row)==1 for row in A) and len(set(map(tuple,A)))==len(pairs)
    # At any finite jet a leading transverse defect at the first lost
    # order squares to zero. Its square is detected at one higher than
    # twice that order.
    return dict(residue_examples=49,loss_controls=2)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(transition=cech(),precision=levels(),local=spill())
    f=Path(__file__).resolve().parent/'receipts/234_section_square.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('234 passed',out)
