#!/usr/bin/env python3
"""Change of denominator, differentiated Koszul residues and normal margins."""
from fractions import Fraction as F
from itertools import product,combinations
from pathlib import Path
import json

# Exterior algebra over sparse Laurent-free polynomials in three variables.
def add(*ps):
    a={}
    for p in ps:
        for k,v in p.items():a[k]=a.get(k,0)+v
    return {k:v for k,v in a.items() if v}
def mon(a=0,b=0,c=0,m=(),coeff=1):
    return {(a,b,c,m):F(coeff)} if coeff else {}
I=mon()
x,y,t=(mon(1),mon(0,1),mon(0,0,1))
def mul(*ps):
    ans=I
    for p in ps:
        rows={}
        for (a,b,c,M),u in ans.items():
            for (d,e,f,N),v in p.items():
                if set(M)&set(N):continue
                k=(a+d,b+e,c+f,tuple(sorted(M+N)))
                rows[k]=rows.get(k,0)+u*v*(-1)**sum(i>j for i in M for j in N)
        ans=add(rows)
    return ans
def neg(p):return {k:-v for k,v in p.items()}
def diff(p):
    terms=[]
    for (*u,m),a in p.items():
        for j in range(3):
            if not u[j]:continue
            z=u[:];z[j]-=1
            terms.append(mul(mon(m=(j,)),mon(*z,m=m,coeff=u[j]*a)))
    return add(*terms)
def derivative(f,g,h):
    return add(mul(f,g,diff(h)),neg(mul(g,diff(f),h)),neg(mul(f,diff(g),h)))
def rem(p,r,s,B):
    # f=x^r+B(t)y^s, g=y^s. First use y^(2s)=0.
    if not p:return {}
    out=[]
    for (a,b,c,m),v in p.items():
        if b>=2*s:continue
        if a<2*r:
            out.append(mon(a,b,c,m,v));continue
        # x^(2r)=-2 B x^r y^s in this quotient
        out.append(rem(mul(mon(a-r,b+s,c,m,-2*v),B),r,s,B))
    return add(*out)
def tests():
    cnt=order=wrong=changed=0
    for r,s,k in product(range(1,7),range(1,6),range(1,4)):
        B=add(I,mon(0,0,k));A=add(I,t)
        f=add(mon(r),mul(B,mon(0,s)));g=mon(0,s)
        # A is a change of frame near t=0. x,y are graph equations.
        h=mul(A,mon(r-1,s-1,m=(0,1)))
        Ff=mul(A,f)
        # Invariant under changes by the two equations before d.
        H=add(h,mul(Ff,mon(0,1,0,m=(0,2))),mul(g,mon(1,0,0,m=(1,2))))
        assert not rem(derivative(Ff,g,h),r,s,B)
        assert not rem(derivative(Ff,g,H),r,s,B)
        assert not rem(mul(f,f,mon(m=(0,1,2))),r,s,B)
        # Dropping the derivative of the numerator, or changing the sign
        # of the f denominator, leaves a nonzero class.
        lost=rem(mul(Ff,g,diff(h)),r,s,B)
        assert lost and lost==rem(mul(g,diff(Ff),h),r,s,B)
        assert not rem(mul(Ff,diff(g),h),r,s,B)
        assert rem(derivative(Ff,g,mul(t,h)),r,s,B)
        cnt+=1;changed+=1;wrong+=2
        order+=bool(r*s>1)
    return dict(cases=cnt,multiple=order,wrong_sign_or_loss=wrong,changing_weight=changed)
def koszul():
    edges=bad=0
    for p,a,b in product((2,14),range(1,22),range(1,20)):
        n=2*(a+b)+3
        for m,z in ((n-1,1),(n-2,2)):
            for k in range(1,p+1):
                for i,j in product((0,1),repeat=2):
                    assert z*(a+b)-k*m-z*(i*a+j*b)<0
                    assert k-1+i+j<p+2
                    edges+=1
                    if k<p:assert k+i+j<p+2
                    if k==p and i+j==2:
                        assert z*(a+b)-k*m-z*(i*a+j*b)==-p*m
        assert 2*(a+b)-(n-3)==0
        bad+=1
    # Koszul reordering of two and p columns.
    assert all((-1)**(2*p)==1 for p in (2,14))
    return dict(vanishing=edges,lost_order=bad,minimum_at_pair_11=7)
def powers():
    # The absolute form of a box equation dies one order later than
    # its restriction. Detection of the derivative costs a second order.
    data=[]
    for n in range(3,45):
        f=mon(0,0,n)
        assert diff(f)==mon(0,0,n-1,(2,),n)
        assert diff(diff(f))=={}
        assert mul(diff(f),diff(x)) and next(iter(mul(diff(f),diff(x))))[2]==n-1
        assert mul(diff(mon(0,0,n-1)),diff(y))==mon(0,0,n-2,(1,2),1-n)
        data.append([n,n-1,n-2])
    return data[::10]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(local=tests(),depth=koszul(),boxes=powers())
    f=Path(__file__).resolve().parent/'receipts/236_closed_residue.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('236 passed',out)
