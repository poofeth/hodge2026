#!/usr/bin/env python3
"""One-sided shifted cohomology recurrences with explicit middle-degree vanishing."""
from fractions import Fraction as F
from itertools import product
from math import ceil,comb,isqrt,factorial
from random import Random
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parent

def polynomial(t,e,b,n):
    return -384*b*sum((-1)**i*comb(12,i)*(e*n-t*i)**14 for i in range(13))

def index():
    cnt=0
    for t,e,b in product((1,4,13,25),(1,3,7,80),(1,-2,11811160064)):
        for n in (-123,-1,0,1,5,7,18,255,6*t,10**6+5):
            x=polynomial(t,e,b,n)
            v=-192*b*factorial(14)*t**12
            assert x==v*((e*n-6*t)**2+t*t) and x*b<0
            assert x!=v*(e*n-6*t)**2
            cnt+=1
    return cnt

def recurrences():
    rng=Random(913)
    tests=overlap=adjacent=faults=0
    # Work with sparse finite support in each residue class, extending
    # by zero. For a nonzero sequence, test the exact first/last obstruction.
    for _ in range(400):
        p={rng.randrange(-30,31):rng.choice((-5,-3,1,2,9)) for _ in range(8)}
        for P in (p,{i*4:(-1)**(i+1)*comb(5,i) for i in range(1,6)}):
            l,u=min(P),max(P)
            N=rng.randrange(1,24)
            s={rng.randrange(-32,33):rng.randrange(1,11) for _ in range(12)}
            conv=lambda n:sum(a*s.get(n+j,0) for j,a in P.items())
            a=min(s)-u;b=max(s)-l
            assert conv(a)==P[u]*s[min(s)]!=0
            assert conv(b)==P[l]*s[max(s)]!=0
            assert all(conv(n)==0 for n in (a-2,a-1,b+1,b+2))
            low=a>-N;high=b<N
            assert low==(min(s)>u-N) and high==(max(s)<l+N)
            if l+N<=u-N:
                overlap+=1
                k=l+N
                # A fault that hides all the index at that twist in H^2.
                v=polynomial(4,77,1,k)
                diffs=[0,0,v,0,0]
                assert sum((-1)**i*d for i,d in enumerate(diffs))==v!=0
                assert all(d==0 for i,d in enumerate(diffs) if i!=2)
                assert P[l]*diffs[2]!=0
                faults+=1
            if u-l==2*N-1:adjacent+=1
            tests+=1
    assert adjacent and overlap>0
    return dict(tests=tests,overlap=overlap,just_disjoint=adjacent,middle_faults=faults)

def window(t,e,b,M):
    h=factorial(16)*t**12*e**4
    k=F(12*t,e)
    val=F(3125)*M*M+F(992*b,5*e**2)
    w=isqrt(int(val));w+=int(w*w<val)
    q=w+ceil(k)+5
    assert q>w+k+4 and w*w>=val>(w-1)**2
    def P(i,n,shift):
        def u(j,l):
            x=e*(n-j)-t*l+shift
            return 5*x**16-384*b*x**14
        return sum((-1)**(j+l)*comb(4-i,j)*comb(12,l)*u(j,l)
            for j in range(5-i) for l in range(13))
    def U(i,n):
        return 5*(h*comb(n+q+i-1,i)+comb(n+q+i-1,i-1))
    for j in (-q,-q+1,q,2*q+1):
        if j>-q:
            for i in (2,3):assert U(i,j)-U(i,j-1)==U(i-1,j)
        assert U(1,j)==5*(h*(j+q)+1)
    diff=lambda v:[b-a for a,b in zip(v,v[1:])]
    for shp in (0,12*t):
        v=[P(3,n,shp) for n in range(5)]
        z=[U(3,n)-P(3,n,shp) for n in range(5)]
        for _ in range(3):v=diff(v);z=diff(z)
        assert v==[5*h]*2 and z==[0,0]
        # Duality on the flag has opposite signs in dimension three and two.
        for i in (2,3):
            assert P(i,q,shp)==(-1)**i*P(i,-q+4-i,12*t-shp)
    s=[U(2,q)-P(2,q,j) for j in (0,12*t)]
    m=q+1+max(s)
    v=[U(3,m)-P(3,m,j) for j in (0,12*t)]
    N=m+max(v)
    assert min(s+v)>=0 and q<m<N
    assert 4*((N+1)//2)>=2*N and 4*((N-1)//2)<2*N
    return dict(t=t,e=e,b=b,M=str(M),w=w,q=q,m=m,N=N,last_possible_a=(N-1)//2)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    rows=[window(*r) for r in [(3,3,1,0),(3,3,1,F(1,2)),(4,55,6,1),
               (6,75,2,3),(5,80,11811160064,2),(4,55,6,10**7)]]
    assert rows[0]['N']<rows[1]['N'] and rows[-1]['N']>rows[2]['N']
    out=dict(samples=rows,index_tests=index(),recurrences=recurrences())
    f=ROOT/'receipts/165_window.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('165 passed',out['recurrences'],out['index_tests'])
