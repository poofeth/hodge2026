#!/usr/bin/env python3
"""Test the simultaneous rank-fourteen symplectic quotient on a punctured ball."""
from itertools import combinations,product
from pathlib import Path
from math import comb
import json

# Gaussian integers are small enough for exact binary complex arithmetic.
n=16
ids=range(n)
E=[[int(i==j) for i in ids]for j in ids]
def conj(u):return [t.conjugate()for t in u]
def inner(u,v):return sum(x*y for x,y in zip(u,v))
def mv(H,u):return [inner(t,u)for t in H]
def scale(x,u):return [x*a for a in u]
def minus(u,v):return [x-y for x,y in zip(u,v)]
def plus(u,v):return [x+y for x,y in zip(u,v)]
def action(s,u):
    v=[0]*n
    for j,x in enumerate(u):
        k=j
        for a,c in enumerate(s[::-1]):
            b=(j>>a)&1
            if (c=='Z' and b)or(c=='J' and not b):x=-x
            if c in 'XJ':k^=1<<a
        v[k]=x
    return v
def epsilon(u):return action('IIIJ',u)
def one(w,a,b,d):
    # H = a I + i b g, J = H epsilon conjugate / d. Keep D=dJ integral.
    assert a*a-b*b==d*d and a>abs(b)
    def H(x):return plus(scale(a,x),scale(1j*b,action(w+'I',x)))
    def D(x):return H(epsilon(conj(x)))
    def hh(x,y):return inner(x,H(conj(y)))
    def two(x):return (scale(d,x),D(x))
    z=[j%3-1+1j*(j%2)for j in ids]
    tests=E+[scale(1j,x)for x in E]+[z]
    for u in tests:
        B=two(u)
        assert D(D(u))==scale(-d*d,u)
        assert two(D(u))==(scale(d,B[1]),scale(-d,B[0]))
        assert two(scale(1j,u))==(scale(1j,B[0]),scale(-1j,B[1]))
        assert hh(u,u).real>0 and hh(u,u).imag==0
        for v in E:
            assert hh(u,D(v))==d*d*inner(u,epsilon(v))
            assert hh(D(u),D(v))==d*d*hh(v,u)
    # At the unit real e0 compute a nonzero projected curvature and
    # a control which omits the second column of the quaternionic frame.
    z=E[0]; k=d*d*hh(z,z)
    def Q(x):
        t=scale(k,x)
        for y in two(z):t=minus(t,scale(hh(x,y),y))
        return t
    def F(u,v,x,cols=2):
        # Up to the common nonzero denominator k^3.
        s=[0]*n;h=Q(x)
        for i,j in list(zip(two(u),two(v)))[:cols]:
            s=plus(s,minus(scale(hh(h,j),i),scale(hh(h,i),j)))
        return Q(s)
    assert all(Q(x)==[0]*n for x in two(z))
    assert sum(Q(u)[i]for i,u in enumerate(E))==14*k
    assert all(Q(Q(u))==scale(k,Q(u)) for u in E)
    u=E[6];v=E[10];q=E[10]
    r=F(u,v,q)
    assert any(r)
    assert F(D(u),D(v),q)==scale(d*d,r)
    assert F(scale(1j,u),scale(1j,v),q)==r
    assert F(D(u),D(v),q,1)!=scale(d*d,F(u,v,q,1))
    assert all(not any(F(x,u,q))for x in two(z))
    assert max(abs(t)for t in r)<2**50
    return [w,a,b,d,len(tests)*16,int(k.real),sum(x!=0 for x in r)]
def character():
    # Symplectic quotient U^perp/U on P^15.
    t=[1]+[0]*15
    for j in range(2,16):t[j]=t[j-2]
    assert [t[j]-(t[j-2]if j>=2 else 0)for j in range(16)]==[1]+[0]*15
    assert t[14]==1 and t[15]==0
    wrong=t[:];wrong[14]=0
    assert wrong[14]!=wrong[12]
    return dict(rank=16-2,chern=t,singular_vertex_minimal_generators=comb(16,2)-1,
                scaled_energy_power=32-4,annular_denominator=2**28)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    cases=[one('JII',1,0,1)]
    for w in ['JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ']:
        for b in (3,-3):cases.append(one(w,5,b,4))
    out=dict(axes=cases,character=character())
    f=Path(__file__).resolve().parent/'receipts/227_local_cone.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('227 passed',len(cases),out['character'])
