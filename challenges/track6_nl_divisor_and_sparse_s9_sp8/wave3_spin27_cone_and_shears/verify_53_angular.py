#!/usr/bin/env python3
"""Sharp angular bound for all finite direct rank-448 pencils. Exact arithmetic."""
from pathlib import Path
from math import lcm
import json

ROOT=Path(__file__).resolve().parent

# Generate the 26 radial coefficients afresh by the method of verifier 48.
from functools import lru_cache
from fractions import Fraction as Q
from math import prod, factorial as f, comb
from itertools import product
from collections import Counter
cache=lru_cache(None)
def sortedp(*a):return tuple(sorted(a,reverse=True))
@cache
def parts(n,k=16):
 if n==0:return ((),)
 return tuple((j,)+v for j in range(min(k,n),0,-1) for v in parts(n-j,j))
def sym(a):
 return prod(f(k) for k in Counter(a).values())
def split(a):
 v=Counter(a)
 for k in product(*(range(z+1) for z in v.values())):
  b=tuple(i for i,h in zip(v,k) for _ in range(h))
  c=tuple(i for (i,m),h in zip(v.items(),k) for _ in range(m-h))
  yield b,c,prod(comb(h,j) for h,j in zip(v.values(),k))
@cache
def monomial(a):
 if len(a)<=1:return {a:1}
 y=Counter()
 for b,c,h in split(a[1:]):
  t=(-1)**len(b)*f(len(b))*h
  for z,r in monomial(c).items():
   y[sortedp(a[0]+sum(b),*z)]+=t*r
 return y
@cache
def spectral(a):
 if not a:return 1
 k=sum(a)
 y=0
 for b in product(*(range(j+1) for j in a)):
  l=sum(b)
  if not l:continue
  v=f(2*l)//prod(f(2*j) for j in b)
  c=sortedp(*(q-z for q,z in zip(a,b) if q>z))
  y-=8*v*spectral(c)
 assert y%k==0
 return y//k
N=8
@cache
def diff(a,n):
 # matrix (2 d)^n
 if n==0:return {(a,0):1}
 y=Counter()
 for (b,m),weight in diff(a,n-1).items():
  for i,r in enumerate(b):y[b[:i]+b[i+1:],m+r-1]+=weight*2*r
  if m:
   y[b,m-1]+=weight*(m+N)
   for i in range(1,m):y[sortedp(*b,i),m-1-i]+=weight
 return y
@cache
def dr(a,n):
 x=Counter()
 for (b,i),w in diff(a,n).items():
  if i:x[sortedp(*b,i)]+=w
  else:x[b]+=w*N
 return x
@cache
def pair(a,b):
 if a==():return 1
 if a[0]>b[0]:a,b=b,a
 return sum(r*pair(a[1:],k) for k,r in dr(b,a[0]).items())


def mul(a,b):
    out=Counter()
    for h,x in a.items():
        for k,y in b.items():
            z=tuple(i+j for i,j in zip(h,k))
            if z[0]<=1:out[z]+=x*y
    return out


def radial():
    p=[{(0,)*4:4}]
    for j in range(1,9):
        t=Counter()
        for m in range(1,min(4,j)+1):
            v={(0,)*4:j} if m==j else p[j-m]
            for key,val in v.items():
                z=tuple(i+(l==m) for l,i in enumerate(key,1))
                if z[0]<=1:t[z]+=(-1)**(m+1)*val
        p.append(t)
    out=Counter()
    for j in range(9):
        z=Counter()
        for a in parts(j):
            if len(a)>4:continue
            h=(-1)**j*Q(spectral(a),sym(a))
            for b,x in monomial(a).items():z[b]+=x*h
        for b in parts(j):
            u=sum(x*pair(a,b) for a,x in z.items())
            v={(0,)*4:u/Q(sym(b)*2**len(b)*prod(b))}
            for k in b:v=mul(v,p[k])
            for h,r in v.items():out[h+(8-j,)]+=r
    assert all(x.denominator==1 for x in out.values())
    return {h:int(x) for h,x in out.items() if x}



class Poly(dict):
    """A sparse polynomial in three independent nonnegative variables."""
    @staticmethod
    def as_poly(t):
        if isinstance(t,Poly):return t
        return Poly({(0,0,0):Q(t)}) if t else Poly()

    def __add__(self,x):
        z=Poly(self)
        for i,v in self.as_poly(x).items():
            t=z.get(i,0)+v
            if t:z[i]=t
            else:z.pop(i,None)
        return z

    __radd__=__add__

    def __neg__(self):
        return Poly({i:-v for i,v in self.items()})

    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return -self+x

    def __mul__(self,x):
        z=Counter()
        t=self.as_poly(x)
        for (i,j,k),v in self.items():
            for (r,s,u),w in t.items():
                z[i+r,j+s,k+u]+=v*w
        return Poly({i:v for i,v in z.items() if v})

    __rmul__=__mul__

    def __truediv__(self,v):return self*Q(1,v)

    def __pow__(self,n):
        assert n>=0
        if not n:return self.as_poly(1)
        return self*self**(n-1)


x,y,z=[Poly({tuple(int(i==j) for i in range(3)):Q(1)}) for j in range(3)]
b,c,d=x+y+z,y+z,z
a=b+c+d
q=b*c+c*d+d*b
e=b*c*d
A=a*a-q
B=a*q-e
C=a*e
kappa=Q(2436,3433)
m2=Q(1,14*12)
single=Q(16*8*10*7*9,7)
double=Q(8*10*12*14,49)
r_unit=single*16/m2
s_unit=Q(16,49)/m2**2
nu=4*kappa*2*double*128/m2**2
alpha=12*24*r_unit/nu


def spectral_identities():
    # Identities of symmetric functions of the three singular values.
    w=(b+c,b+d,c+d)
    assert sum(i**2 for i in w)==2*A
    assert prod(w)==B
    assert sum(i**4 for i in w)==2*A**2-8*C
    assert sum(i**6 for i in w)==2*A**3-24*A*C+3*B**2
    assert min((a*b).values())>0
    for t in (b,c,d):
        assert all(v>=0 for v in (b*(a-b)-t*(a-t)).values())
    # Lorentz time shift, with the three spatial axes treated independently.
    for u,v,w in ((b,c,d),(c,b,d),(d,b,c)):
        assert q+a*(v+w)-v*w==(a+u)*(v+w)
        assert e+a*v*w==(a+u)*v*w
        assert 2*a*(a+u)-(a+u)*(v+w)==(a+u)**2
    assert 4*a*b*b+(a-b)**2*b==(a+b)**2*b


def radial_forms(g):
    # Shift of length one. Only terms involving the derivative of e_1
    # or its constant coefficient survive.
    P=[Poly() for _ in range(9)]
    P1=Poly()
    grad=[Poly(),Poly(),Poly()]
    for (h,i,j,l,r),t in g.items():
        v=(-1)**(i+l)*t
        m=v*A**i*B**j*C**l
        if h:
            assert h==1
            P1+=m
        else:
            P[r]+=m
            if i:grad[0]+=i*v*A**(i-1)*B**j*C**l
            if j:grad[1]+=j*v*A**i*B**(j-1)*C**l
            if l:grad[2]+=l*v*A**i*B**j*C**(l-1)
    return P,P1,grad


def positive_weight(P):
    # Cover the two harmonics by 3 B^2 and A^2, and check 16T - Delta.
    m=3*r_unit*B**2
    n=s_unit*A**2
    corrections={2:2*m,4:2*n}
    for i in range(1,9):
        assert all(x>0 for x in (P[i]-corrections.get(i,0)).values())
        h=4*i*(8-i)*P[i] - {2:16*24*m,4:16*112*n}.get(i,0)
        assert all(x>0 for x in h.values())
    assert P[8]==Poly.as_poly(1) and P[6]==1792*A


def certificates(g):
    P,P1,(PA,PB,PC)=radial_forms(g)
    positive_weight(P)
    # Constants after dividing the whole angular functional by nu.
    pA=kappa*PA/nu
    pB=(kappa*PB-4*kappa*r_unit*2*a*b*(c+d))/nu
    pC=kappa*PC/nu
    main=(kappa*P1+sum(((3-kappa)*j*j-24*j)*r for j,r in enumerate(P))
          -12*112*s_unit*a*b*A)/nu
    main+=a*pA+q*pB+e*pC
    J=(b-d)*(a+c)
    mu=A-2*c*d
    R0=sum(t*t*(t*t-mu)**2 for t in (b+c,b+d,c+d))
    assert R0==3*B**2-8*A*C-32*c*d*C+8*A*c**2*d**2
    Z=main-alpha*R0
    Omega=7*A**3+35*B**2+Q(9,2)*A*B
    L=Q(4,45)*Omega-Q(5,4)*a*(a*b)**2*(a+b)
    out={'zero':main,
         'intersection':a*J**2*Z+L*R0,
         'end':(a+b)*Z+L*a*b}
    for label,t,u,v in [('b',b,c,d),('c',c,b,d),('d',d,b,c)]:
        Y=pA+(u+v)*pB+u*v*pC
        out['excess_'+label]=((a+t)*(a*Y-Omega*(a+b+Q(4,9)*b))
                              -a*(a*b)**3*(Q(5,4)*a+5*t))
    return out


def shift(p):
    # Coefficients of p(t+1), in increasing order.
    return [sum(comb(j,i)*v for j,v in enumerate(p) if j>=i)
            for i in range(len(p))]


def sign_tree(p,depth=0):
    while p and not p[0]:p=p[1:]
    while p and not p[-1]:p=p[:-1]
    if not p:return 0,0
    if p[0]<0 or p[-1]<0 or depth>=25:raise ValueError('negative or unresolved')
    if min(p)>=0:return 1,depth
    # t=1+x and t=1/(1+x) cover all t>0. Clear a positive factor.
    m,d=sign_tree(shift(p),depth+1)
    n,e=sign_tree(shift(p[::-1]),depth+1)
    return m+n,max(d,e)


def check(t,height):
    # Put (x,y,z)=a*(X,Y,Z) with X+2Y+3Z=1. Use a common degree
    # in X,Y,Z, retaining the univariate dependence on the scale a.
    cap=max(map(sum,t))
    assert cap<=height
    den=lcm(*(v.denominator for v in t.values()))
    groups={}
    for j in range(cap+1):
        z=Counter({i:int(v*den) for i,v in t.items() if sum(i)==j})
        if not z:continue
        for _ in range(height-j):
            c=Counter()
            for (u,v,w),r in z.items():
                c[u+1,v,w]+=r
                c[u,v+1,w]+=2*r
                c[u,v,w+1]+=3*r
            z=c
        for i,r in z.items():
            if r:groups.setdefault(i,[0]*(cap+1))[j]=r
    checks=[sign_tree(p) for p in groups.values()]
    return dict(degree=cap,homogenized=height,monomials=len(checks),
                leaves=sum(z[0] for z in checks),max_depth=max(z[1] for z in checks))


def isotropic(g):
    # Six equally repeated Bloch directions. The limiting tensor has
    # temporal entry 1 and spatial diagonal (1/3,1/3,1/3).
    a,b,c=Q(2,3),Q(8,27),Q(1,27)
    f=l=h=0
    for (r,i,j,k,t),x0 in g.items():
        m=(-1)**(i+k)*x0*a**i*b**j*c**k
        if not t:
            if r:h+=m
            else:
                f+=m
                h+=m*(i/a+Q(1,3)*j/b+k)
        if not r and t==1:l+=m
    h/=4
    W=(16*h-4*l)/10752
    target=3+(2*l-h)/(224*W)
    assert f>0 and W/f==Q(1,448) and target==kappa
    return dict(F=str(f),common=str(h),angular=str(2*l),weight=str(W/f),variance=str(target))


def main():
    spectral_identities()
    g=radial()
    assert len(g)==26 and single==11520 and nu==Q(19310743388160,3433)
    out={}
    for k,p in certificates(g).items():
        h={'zero':7,'intersection':57,'end':53}.get(k,11)
        out[k]=check(p,h)
    # Three independent planted failures.
    assert 3-Q(448,224)*(Q(173665157120,9)-2*Q(68115496960,27))/Q(1007933194240,81)==kappa
    assert kappa>Q(70958,100000)
    for bad in ([1,-3,1],[-1,0,7],[2,3,-1]):
        try:sign_tree(bad)
        except ValueError:pass
        else:raise AssertionError('a negative polynomial passed')
    fault=dict(g)
    fault[0,1,0,0,6]*=-1
    try:certificates(fault)
    except AssertionError:pass
    else:raise AssertionError('wrong Lorentz sign passed')
    trial=certificates(g)['zero']-3000*(a**4)
    try:check(trial,7)
    except ValueError:pass
    else:raise AssertionError('altered degree-four cost passed')
    out=dict(bound=str(kappa),nu=str(nu),alpha=str(alpha),polynomials=out,
             limiting_six_directions=isotropic(g),
             rejected=['negative univariate intervals','flipped Lorentz sign',
                       'altered phase penalty','smaller upper bound 0.70958'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/53_angular.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':main()
