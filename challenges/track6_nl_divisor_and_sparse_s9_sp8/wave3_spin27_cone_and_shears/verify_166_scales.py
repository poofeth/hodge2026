#!/usr/bin/env python3
"""Integral two-scale cohomology obstruction in Z[zeta_5]."""
import json
from math import gcd,isqrt
from itertools import product
from pathlib import Path
ROOT=Path(__file__).resolve().parent
O=(1,0,0,0);Z=(0,0,0,0);z=(0,1,0,0)

def add(a,b):return tuple(u+v for u,v in zip(a,b))
def neg(a):return tuple(-v for v in a)
def sub(a,b):return add(a,neg(b))
def scale(a,n):return tuple(n*v for v in a)
def mul(a,b):
    x=[0]*5
    for i,u in enumerate(a):
        for j,v in enumerate(b):x[(i+j)%5]+=u*v
    return tuple(t-x[4] for t in x[:4])

def power(a,n):
    assert n>=0
    v=O
    while n:
        if n%2:v=mul(v,a)
        n//=2
        if n:a=mul(a,a)
    return v

def ev(coeff,t):
    v=Z
    for c in coeff[::-1]:v=add(scale(O,c),mul(t,v))
    return v

def cofactor(a):
    v=O
    for i in (2,3,4):v=mul(v,ev(a,power(z,i)))
    return v

def norm(a):
    v=mul(a,cofactor(a))
    assert v[1:]==Z[1:] and v[0]>=0
    return v[0]

def divisible(a,d):
    N=norm(d)
    return all(i%N==0 for i in mul(a,cofactor(d)))

def choice(p,q):
    return [s for s in (1,-1) if (s*p-3*q)%20 and (3*s*p+q)%20]

def roots(s):
    a=sub(O,z); b=sub(O,power(z,2*s%5))
    g=[5,-10,10,-5,1]
    u=ev([1]*(2*s%5),z)
    assert ev(g,a)==ev(g,b)==Z and mul(u,a)==b
    assert norm(a)==norm(b)==5 and norm(u)==1
    return a,b,u

def data(p,q,s):
    a,b,u=roots(s)
    m=min(p,q)
    d=sub(mul(power(u,m),power(b,p-m)),power(a,q-m))
    assert mul(d,power(a,m))==sub(power(b,p),power(a,q))
    n=norm(d)
    assert n%5
    if s in choice(p,q):
        assert n*625*2**(p+q)>3**(p+q)
    return a,b,d,n

def egcd(a,b):
    if b==0:return 1,0
    i,j=egcd(b,a%b)
    return j,i-(a//b)*j

def short(a,b):
    if a>b:
        y,x,k=short(b,a)
        return x,y,k
    n=isqrt(b)+1
    l=sorted(((i*a)%b,i) for i in range(n+1))
    k,x=min((v-u,j-i) for (u,i),(v,j) in zip(l,l[1:]) if v>u)
    y=(k-a*x)//b
    assert 0<k<=n and abs(x)+abs(y)<=2*n+1 and k==a*x+b*y
    return x,y,k

def cleared(a,b,x,y):
    # 5^(|x|+|y|) times alpha^x beta^y
    def single(t,n):return power(scale(t,5),n) if n>=0 else power(cofactor(t),-n)
    return mul(single(a,x),single(b,y))

def checkpowers(p,q):
    s=choice(p,q)[0]
    a,b,d,n=data(p,q,s)
    i,j=egcd(p,q)
    assert p*i+q*j==1
    L=5**(abs(i)+abs(j))
    v=cleared(a,b,i,j)
    assert divisible(sub(power(v,p),scale(a,L**p)),d)
    assert divisible(sub(power(v,q),scale(b,L**q)),d)
    x,y,k=short(p,q)
    assert divisible(sub(scale(power(v,k),5**(abs(x)+abs(y))),
                         scale(cleared(a,b,x,y),L**k)),d)
    if n>1:
        assert not divisible(add(sub(power(v,p),scale(a,L**p)),O),d)
    return dict(p=p,q=q,norm=n,short=[x,y,k],sign=s)

def prime_factors(n):
    t=2;out=[]
    while t*t<=n:
        if not n%t:
            out.append(t)
            while not n%t:n//=t
        t+=1
    if n>1:out.append(n)
    return out

def examples():
    out=[]
    for p,q in ((1,2),(1,3),(2,3),(3,4),(4,5),(1,6),(3,7),(7,8),(8,11)):
        for s in (1,-1):
            a,b,d,n=data(p,q,s)
            r=prime_factors(n)
            assert all(all(w%i for i in range(2,isqrt(w)+1)) for w in r)
            out.append(dict(p=p,q=q,s=s,norm=n,primes=r,over14=[w for w in r if w>14]))
    assert any(row['over14'] for row in out)
    return out

def residue():
    n=both=plus=minus=bad=0
    for p,q in product(range(20),repeat=2):
        v=choice(p,q)
        if not p%5 and not q%5:
            bad+=int(not v);continue
        assert v
        n+=1;both+=int(len(v)==2)
        plus+=int(v==[1]);minus+=int(v==[-1])
    assert both>0 and plus==minus>0 and bad
    return dict(pairs=n,either=both,plus_only=plus,minus_only=minus,noncoprime_faults=bad)

def heights():
    cnt=0
    for p,q in product(range(1,24),repeat=2):
        if p==q or gcd(p,q)>1:continue
        data(p,q,choice(p,q)[0])
        cnt+=1
    tests=[]
    for q in (10**2,10**4,10**6,10**8):
        # Nearby scales with no fixed difference, or a fixed affine condition.
        u,v,k=short(q+1,q+isqrt(q))
        tests.append(dict(a=q+1,c=q+isqrt(q),small=[u,v,k]))
        assert max(abs(u),abs(v),k)<=isqrt(q)+2
        assert short(q,q+1)==(-1,1,1)
    return dict(norm_tests=cnt,large=tests)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    assert power(z,5)==O and ev([1]*5,z)==Z
    out=dict(residues=residue(),rays=examples(),bounds=heights(),
             powers=[checkpowers(p,q) for p,q in ((1,2),(2,3),(9,4),(11,7),(17,13),(21,22))])
    f=ROOT/'receipts/166_scales.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('166 passed',out['residues'],out['bounds']['norm_tests'])
