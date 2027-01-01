#!/usr/bin/env python3
"""The two generated halves and the degree of their Plucker graphs."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def e(r,k):
    from math import prod
    return sum(prod(s) for s in combinations(r,k))


def chern_tests():
    count=0
    for r in product((-2,-1,0,1,3),repeat=4):
        a,b,c,d=[e(r,k) for k in range(1,5)]
        assert sum(x**4 for x in r)==a**4-4*a*a*b+2*b*b+4*(a*c-d)
        count+=1
    assert (1**4+1**4)!=2**4-4*2**2+2*1+4  # one wrong c4
    # Integral in units of the top theta power.
    square=Q(176,65)
    ztheta=-Q(8,5)
    assert square-ztheta**2==Q(48,325)
    def bound(q,b):
        return -2*q*q-4*q*b*ztheta + q*q+2*q*b*ztheta+b*b*square
    for q,b in product(range(8),repeat=2):
        assert 65*bound(q,b)==-65*q*q+208*q*b+176*b*b
    lo,hi=Q(3895145378334,10**12),Q(3895145378335,10**12)
    assert bound(lo,1)>0>bound(hi,1)
    assert bound(3,1)>0>bound(4,1)
    # Deliberately dropping the primitive norm yields a false test.
    q=Q(389,100)
    assert bound(q,1)>0>bound(q,1)-(square-ztheta**2)
    return dict(newton_trials=count,primitive_square=str(square-ztheta**2),
                coefficients=[-65,208,176],root_bracket=[str(lo),str(hi)],
                missed_primitive_detected=True)


def word(s):
    out=[[1]]
    m={'I':[[1,0],[0,1]],'X':[[0,1],[1,0]],'Z':[[1,0],[0,-1]],'J':[[0,1],[-1,0]]}
    for x in s:
        out=[[v*w for v in a for w in b] for a in out for b in m[x]]
    return out


def mm(a,b):
    cols=list(zip(*b))
    return [[sum(u*v for u,v in zip(x,y)) for y in cols] for x in a]


def axes():
    g=[word(s+'I') for s in ('JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ')]
    eps=word('IIIJ')
    out=[]
    for k in range(4):
        for s in combinations(g,k):
            for z in 'IXJZ':
                a=mm(word('III'+z),eps)
                for t in reversed(s):
                    a=mm(t,a)
                if all(a[i][j]==-a[j][i] for i in range(16) for j in range(i+1)):
                    vec=[a[i][j] for i,j in combinations(range(16),2)]
                    assert sum(u*u for u in vec)==8
                    out.append((k,vec))
    return out


def plane(x,y,ax):
    # The pairs represent columns with entries 1 and i.
    a=[int(i==x[0]) for i in range(16)]
    b=[int(i==x[1]) for i in range(16)]
    c=[int(i==y[0]) for i in range(16)]
    d=[int(i==y[1]) for i in range(16)]
    def minors(u,v):
        return [u[i]*v[j]-u[j]*v[i] for i,j in combinations(range(16),2)]
    re=[u-v for u,v in zip(minors(a,c),minors(b,d))]
    im=[u+v for u,v in zip(minors(a,d),minors(b,c))]
    assert sum(t*t for v in [re,im] for t in v)==4
    out=[0]*4
    for k,r in ax:
        out[k]+=sum(sum(a*b for a,b in zip(r,v))**2 for v in (re,im))
    assert sum(out)==32
    return out


def positivity():
    a=axes()
    dims=[sum(i==k for i,_ in a) for k in range(4)]
    assert dims==[1,21,63,35]
    lam=[48,-8,8,0]
    assert sum(x*y for x,y in zip(dims,lam))==384
    def spectrum(q,b):
        return [2*q-b*z for z in lam]
    assert min(spectrum(23,1))<0==min(spectrum(24,1))
    assert min(spectrum(24,-1))>0
    raw=[n*e for n,e in zip(dims,spectrum(24,1))]
    goal=[Q(32*v,sum(raw)) for v in raw]
    assert goal==[0,7,15,10]
    planes=[plane((0,2),(4,6),a),plane((0,2),(7,5),a),plane((0,2),(5,7),a)]
    assert planes==[[0,16,16,0],[0,0,16,16],[0,8,8,16]]
    def avg(wts):
        return [Q(sum(x*y for x,y in zip(col,wts)),sum(wts)) for col in zip(*planes)]
    assert avg([3,4,1])==goal
    assert avg([3,3,2])!=goal
    assert avg([3,1,4])!=goal
    return dict(dims=dims,eigenvalues_at_24=spectrum(24,1),
                threshold=24,trace=raw,projectors_per_32=planes,
                mixture=[3,4,1],wrong_weights_rejected=True)


def graph():
    def hilbert(s,t):
        return sum((-1)**j*comb(12,j)*(s-j*t)**16 for j in range(13))
    def top(diff):
        cur=list(diff)
        for _ in range(4):
            cur=[b-a for a,b in zip(cur,cur[1:])]
        assert len(set(cur))==1
        return cur[0]
    def samples(k,d,t):
        return [hilbert(m*(k+2*d),t) for m in range(8)]
    for d,t in product((0,2,7,11,43),(3,10,18)):
        h=samples(6,d,t)
        assert top(h)==factorial(16)*t**12*(6+2*d)**4
        assert samples(6,d+1,t)!=h
    return dict(plucker_coordinates=comb(8,4),graph_tests=15,
                pair_factor='k+2d',wrong_degree_rejected=True)


def main():
    result=dict(fourfold=chern_tests(),ambient=positivity(),bounded=graph())
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/112_degree.json').write_text(json.dumps(result,indent=2)+'\n')
    print('112 passed: the universal quadratic and the ambient bound of 24')


if __name__=='__main__':
    main()
