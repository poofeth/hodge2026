#!/usr/bin/env python3
"""Mixed determinant bound, complete intersections, and top cohomology."""
from itertools import product
from math import comb
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parent

def euler(a,j,s,t,dim,bad=False):
    # D=[a^2,2a; 2a,1] + diagonal 2 in the last fourteen positions.
    # Restrict to 12 t-polar divisors. An extra 1-polar cut gives dimension 3.
    def ambient(k):
        u=s-t*k
        z=(u+j*a*a)*(u+j)-4*j*j*a*a
        return z*(u+(a*a if bad else 2)*j)*(u+2*j)**13
    return sum((-1)**k*comb(12,k)*(ambient(k)-(dim==3)*(
          (s-1-t*k+j*a*a)*(s-1-t*k+j)-4*j*j*a*a
          )*(s-1-t*k+(a*a if bad else 2)*j)*(s-1-t*k+2*j)**13)
          for k in range(13))

def shift():
    rows=[]
    for dim,t in product((3,4),(3,6,12)):
        s=12*t+40+(dim==3)
        def f(a,bad=False):
            return sum((-1)**(2-j)*comb(2,j)*euler(a,j,s,t,dim,bad) for j in range(3))
        c=f(0)
        m=f(1)-c
        assert m>0 and c>0
        for a in (1,2,9,12,110,10**4,10**10):
            assert (a*a+4)*(1+4)>4*a*a
            if a>=9:assert (a*a+4)*(1+4)<4*a**4
            assert f(a)==c+m*a*a
        d=f(0,True);b=f(1,True)-d
        x=f(2,True)-d-4*b
        assert x>0 and x%12==0
        assert all(f(a,True)==d+a*a*(b-x//12)+a**4*(x//12) for a in (3,17,1200))
        rows.append(dict(dim=dim,t=t,constant=c,quadratic=m,bad_quartic=x//12))
    return rows

def choose(n,k):
    return comb(n,k) if n>=k else 0

def section(j,d):return choose(d+j,j)
def top(j,d):return choose(-d-1,j)

def test():
    # C=(x^m,y^m) in P^(j+2) projected to P^j. The free basis
    # x^i y^k has twist -(i+k). Use monomial generators of degree m.
    cnt=sensitive=0;worst=(0,1)
    for j,m in product((1,2),range(2,31)):
        allterms=list(product(range(m),repeat=2))
        k=2*m-j-3
        sec=lambda terms,s:sum(section(j,s-i-l) for i,l in terms)
        high=lambda terms,s:sum(top(j,s-i-l) for i,l in terms)
        val=high(allterms,0)
        assert val==sec(allterms,k)
        n=j+2
        total=sec(allterms,k+6)
        assert total==sum((-1)**i*comb(2,i)*section(n,k+6-i*m) for i in range(3))
        for z in range(1,m):
            gens=set((g,m-g) for g in (z,m-z,(m+1)//2))
            terms=[(i,l) for i,l in allterms if any(i>=g and l>=h for g,h in gens)]
            h0=sec(terms,m);hj=high(terms,m)
            assert h0<=sec(allterms,m) and hj<=len(gens)*val
            if m>=j+3:
                assert h0<=total and hj<=len(gens)*total
            if hj*worst[1]>worst[0]*len(gens)*val:
                worst=hj,len(gens)*val
            # Removing the generator twist invalidates the top bound in examples.
            sensitive+=int(high(terms,-m)>len(gens)*val)
            cnt+=1
    assert sensitive>0 and worst[0]>0
    return dict(tests=cnt,wrong_twist=sensitive,highest_fraction=worst)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(shifts=shift(),nonreduced=test())
    f=ROOT/'receipts/162_generated.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('162 passed',out['nonreduced'])
