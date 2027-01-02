#!/usr/bin/env python3
"""The triple of sections, isotropic intersection bound and its negative-fourth test."""
import json
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
from random import Random

ROOT=Path(__file__).resolve().parent

def elementary(x):
    e=[1,0,0,0]
    for a in x:
        for j in (3,2,1):e[j]+=a*e[j-1]
    return [F(a,comb(len(x),i)) for i,a in enumerate(e)]

def dual_data():
    # c(O^8-E^*) * c(E^*) = 1,  J=mH-h on the incidence surface.
    n=0
    for m,a,b,d in product(range(1,8),range(-2,7),range(-4,6),range(-5,8)):
        c=[1]
        for j in range(1,5):c.append(-sum(c[j-i]*[1,m,a,b,d][i] for i in range(1,j+1)))
        E=[(-1)**j*y for j,y in enumerate(c)]
        assert E[1]==m
        assert E[2]==m*m-a
        assert m*E[2]-E[3]==m*a-b
        assert m*m*E[2]-2*m*E[3]+E[4]==a*a-d
        n+=1
    return n

def degrees():
    # The matrix of H,N,J has N^2=0.  Pairings are sums of Lorentz products
    # on conjugate numerical components, all with the same Gram matrix.
    def dot(u,v):return u[0]*v[0]-sum(a*b for a,b in zip(u[1:],v[1:]))
    rng=Random(228)
    c=0
    for k in range(1,9):
        for _ in range(50):
            H=[30]+[rng.randrange(-7,8) for _ in range(7)]
            N=[5,3,4,0,0,0,0,0]
            J=[rng.randrange(-9,10) for _ in H]
            pair=lambda u,v:k*dot(u,v)
            assert pair(N,N)==0 and pair(H,H)>0 and pair(N,H)>0
            v=F(pair(J,N),pair(H,N))
            w=[a-v*b for a,b in zip(J,H)]
            assert pair(w,w)<=0 and pair(w,N)==0
            assert pair(J,J)<=2*v*pair(H,J)-v*v*pair(H,H)
            c+=1
    # Without control of components the total intersection test can fail.
    H=[2,1,0];N=[1,1,0];Z=[0,0,0]
    parts=[(H,N,Z),(H,Z,H)]
    p=lambda i,j:sum(dot(r[i],r[j]) for r in parts)
    assert p(0,1)>0 and p(1,2)==0 and p(2,2)>0
    return c

def test(U,l):
    q=k=1;R=U-q;m=R+5*k
    # The lower fifteen eigenvalues have bounded errors from U/2.
    x=[-l]+[F(U,2)]*15
    w,v,z=elementary(x)[1:];y,t=elementary(x[1:])[1:3]
    # The scalar slice takes b=0.  This controls the leading terms.
    c2,c3,c4=15,35,70
    A=c2+5*k*R
    a=A-q*w
    sq=A*A-2*A*q*w+q*q*v
    b=c3+R*c2+q*((U-5*k)*w-v)
    d=c4+R*c3-q*((U*U-5*k*U+c2)*w+(-2*U+5*k)*v+z)
    a1=(A-q*y)/16
    b1=(c3+R*c2+q*((U-5*k)*y-t))/16
    jh=m*a-b
    jn=m*a1-b1
    hn=F(m*m,16)-a1
    hh=m*m-a
    jj=sq-d
    upper=2*jh*jn/hn-hh*(jn/hn)**2
    return dict(U=U,exceptional=l,second=a,third=b,fourth=d,delta=sq-m*b,
                hh=hh,hn=hn,jh=jh,jn=jn,jj=jj,upper=upper,
                fourth_scaled=d/abs(w)/U**2,upper_scaled=upper/abs(w)/U**2)

def patterns():
    rows=[]
    # Give the exceptional eigenvalue size O(U^2) so even c2(E) stays positive.
    for U in (100,500,3000,10**4,10**5,10**8):
        for l in (U**2,8*U**2,12*U**2):
            d=test(U,l)
            if U>=500:
                assert all(d[a]>0 for a in ('second','third','delta','hh','hn','jh','jn'))
                assert d['fourth']<0 and d['jj']>d['upper']
                assert abs(d['fourth_scaled']+F(1,4))<=F(30,U)
                assert abs(d['upper_scaled'])<=F(60,U)
            if l==8*U**2:
                # H alone may fail to rule out these lists.
                if U>=500:assert d['jj']*d['hh']<d['jh']**2
                rows.append({k:str(v) if isinstance(v,F) else v for k,v in d.items()})
    return rows

def vertical():
    # Over evaluation rank j on a stratum of dimension d, zeros are
    # incidence conditions of rank j on X x P^2.
    rows=[]
    for d,j in ((4,4),(1,3),(0,2),(0,1),(1,2),(1,1),(0,0)):
        z=d+2-j
        rows.append([d,j,z])
    assert all(r[-1]<2 for r in rows[1:5])
    assert all(r[-1]==2 for r in rows[5:])
    return rows

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(chern=dual_data(),hodge=degrees(),patterns=patterns(),vertical=vertical())
    f=ROOT/'receipts/158_incidence_surface.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('158 passed',out['chern'],out['hodge'],out['patterns'][-1]['fourth_scaled'])
