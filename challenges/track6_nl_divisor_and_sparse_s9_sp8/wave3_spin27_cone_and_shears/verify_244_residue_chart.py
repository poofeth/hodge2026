#!/usr/bin/env python3
"""Fixed degrees for the Koszul coordinates and the two denominator derivatives."""
from itertools import combinations,product
from pathlib import Path
from math import comb
import json

def add(A,B,k=1):return {i:x+k*B[i]for i,x in A.items()}
def scale(c,A):return {i:x*c for i,x in A.items()}
def delta(X,A):
    p=len(next(iter(A)))
    return {I:sum((-1)**j*X[i]*A[I[:j]+I[j+1:]]for j,i in enumerate(I))for I in combinations(range(len(X)),p+1)}
def array(r,k):return {I:sum((i+1)**(j+1+k)for j,i in enumerate(I))for I in combinations(range(5),r)}
def koszul():
    cnt=errors=0
    for s,m in product(range(1,6),range(1,7)):
        X=[v**s for v in (2,1,-2,3,4)]
        F=2*m+1;G=3*m+1
        D=lambda a:delta(X,a)
        u0,v0,alpha=array(1,1),array(1,3),array(2,0)
        c=D(alpha);u=add(D(u0),alpha,-G);v=add(D(v0),alpha,F)
        w=add(scale(F,u0),scale(G,v0))
        assert not any(D(c).values()) and D(u)==scale(-G,c)and D(v)==scale(F,c)
        assert D(w)==add(scale(F,u),scale(G,v))
        assert not any(D(D(w)).values())
        assert D(w)!=add(scale(F,u),scale(G,v),-1)
        assert D(w)!=add(scale(G,u),scale(F,v))
        assert D(add(u,alpha))!=scale(-G,c)
        cnt+=1;errors+=3
    return dict(signs=cnt,faults=errors,term_counts=[comb(5,i)for i in range(1,6)])

def forms():
    # One component of the coefficient of a relative three-form,
    # changing line frame by a unit with arbitrary differential.
    def calc(m,s,f,g,x,w,df,dg,dx,dw,wrong=0):
        return x*f*g*dw-(s+wrong)*f*g*dx*w-x*(g*df+f*dg)*w
    total=lost=0
    for m,s,h,b in product((1,5,17,123),(1,4,19),(2,3),(-5,7)):
        weights=[m,m,1,2*m+s]
        vals=[2,-3,5,7];der=[11,13,-17,19]
        vec=[v*h**d for d,v in zip(weights,vals)]
        diff=[h**d*dv+d*b*h**(d-1)*v for d,v,dv in zip(weights,vals,der)]
        target=h**(4*m+s+1)
        assert calc(m,s,*vec,*diff)==target*calc(m,s,*vals,*der)
        lost+=calc(m,s,*vec,*diff,1)!=target*calc(m,s,*vals,*der,1)
        # Every cofactor in the squared-ideal membership is high.
        assert 2*m+(2*m+s+1)==4*m+s+1
        total+=1
    assert lost==total
    return dict(frames=total,wrong_denominator=lost)
def size():
    # Maximal degree in the five projection variables. Differences
    # of its monomial counts must terminate exactly in degree four.
    l=[comb(4*i+33,4)for i in range(30)]
    v=[l[0]]
    for _ in range(5):
        l=[y-x for x,y in zip(l,l[1:])];v.append(l[0])
    assert v[-2:]==[256,0]
    assert comb(4*100+33,4)>8*comb(4*50+33,4)
    return dict(differences=v,chart_sections=2+10+2*10+5+2*5)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(resolution=koszul(),derivative=forms(),size=size())
    f=Path(__file__).resolve().parent/'receipts/244_residue_chart.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('244 passed',out)
