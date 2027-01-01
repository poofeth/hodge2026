#!/usr/bin/env python3
"""The two filtrations after a rank-two elementary modification."""
from collections import defaultdict
from itertools import combinations,permutations,product
from math import comb
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def signed(s):
    f=defaultdict(int,{0:5})
    for k in range(6):
        for part in combinations([s*(2**j) for j in range(5)],k):
            f[1-sum(part)]+=(-1)**k
    return f


def mirror(f,m):
    indices=set(f)|{-m-i for i in f}|{0,-m}
    return {i:f.get(i,0)+f.get(-m-i,0)-5*((i==0)+(i==-m)) for i in indices}


def samples():
    count=0
    cases=[]
    for s in range(2,40,2):
        m=31*s-2
        f=signed(s)
        assert [sum(i**j*x for i,x in f.items()) for j in range(5)]==[5,0,0,0,0]
        assert not any(mirror(f,m).values())
        # A rank-five numerical presentation satisfying all prefix tests.
        r=0
        for k in sorted(f,reverse=True):
            r+=f[k]
            if f[k]<0:assert r>=4
        bad=f.copy()
        # Add an independent fifth difference with the same outer endpoints.
        for j in range(6):bad[-3-j]+=(-1)**j*comb(5,j)
        assert all(sum(i**j*x for i,x in bad.items())==(0 if j else 5) for j in range(5))
        assert max(f)==max(bad) and min(f)==min(bad)
        assert any(mirror(bad,m).values())
        assert not any(mirror(bad,m)[j] for j in (max(f),min(f)))
        assert any(mirror(f,m+1).values())
        count+=1
        if s==2:cases.append(dict(u=m//2,m=m,levels=len(f),low_signed_rank=f[0],
                                    outside_errors=sum(bool(a) for a in mirror(bad,m).values())))
    return dict(cases=count,sample=cases[0],inside_faults=count,wrong_center_faults=count)


def flags():
    # At one point take T as the first two coordinates of G.  The pullback
    # and pushout construction has final coordinates (G*, G).
    tests=0
    for r,s in product(range(1,5),range(1,4)):
        t=r;v=5;g=t+v
        G=set(range(g));dual=set(range(g,2*g))
        T=set(range(t));Ts=set(range(g,g+t))
        E=G-T;Es=dual-Ts
        J=G|Es;P=E|Es;Jbig=G|dual
        assert Jbig-J==Ts and J-T==P and J-Es==G
        assert len(P)==10 and len(Jbig)==2*g
        # Give the quotient E and its dual the two expected levels.
        # Matched extra pairs in T and G may use independent levels.
        m=20
        wt={k:(r*k-s if k<t else 0) for k in G}
        wt.update({g+k:-m-wt[k] for k in G})
        def proj(a,i):return {k for k in a if wt[k]==i}
        for i in set(wt.values()):
            assert proj(G,i)|proj(dual,i)==proj(T,i)|proj(Ts,i)|proj(E,i)|proj(Es,i)
            assert len(proj(P,i))==5*((i==0)+(i==-m))
        tests+=1
    moves=0
    for a in permutations((4,2,0,-2,-4)):
        b=list(a)
        for i in range(len(b)):
            j=i
            while j and b[j]>b[j-1]:
                b[j],b[j-1]=b[j-1],b[j]
                j-=1;moves+=1
        assert b==[4,2,0,-2,-4]
    return dict(fiber_tests=tests,elementary_exchanges=moves,
                rank_per_center=5,total_auxiliary_rank=10)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(reflection=samples(),flags=flags())
    p=HERE/'receipts/133_filtrations.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('133 passed',out)
