#!/usr/bin/env python3
"""Finite symmetric powers, uniform determinant units and rational shifts."""
from fractions import Fraction as Q
from math import comb, factorial as fac, prod, isqrt
from functools import lru_cache
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
RANKS=[290000*2**i for i in range(5)]
w=Q(11,116)
C=[-Q(14,116),w]       # coefficients in increasing powers of Z
B=[Q(5,696),-Q(7,696),Q(5,1392)]
eta=[-Q(1,4032),Q(5,32256)]
shift2=Q(3538487,500000)**2*w
norm2=[Q(i,841) for i in (841,49176,1013180,9270184,34449014,9270184,1013180,49176,841)]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def plus(a, b, k=1):
    return [[x + k*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def scale(c, a):
    return [[c*x for x in row] for row in a]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def inner(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))


def mm(a, b):
    col = list(zip(*b))
    return [[dot(u, v) for v in col] for u in a]


def tr(a):
    return [list(v) for v in zip(*a)]


def det(a):
    """Fraction-free elimination with row exchanges."""
    if not a:
        return 1
    m = [list(v) for v in a]
    n = len(a)
    s = d = 1
    for k in range(n-1):
        i = next((i for i in range(k, n) if m[i][k]), None)
        if i is None:
            return 0
        if i != k:
            m[k], m[i] = m[i], m[k]
            s = -s
        h = m[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                q, rem = divmod(m[i][j]*h - m[i][k]*m[k][j], d)
                assert rem == 0
                m[i][j] = q
        d = h
    return s*m[-1][-1]


def word(s):
    m = [[1]]
    for z in s:
        t = {'I': eye(2), 'X': [[0, 1], [1, 0]], 'Z': [[1, 0], [0, -1]],
             'J': [[0, 1], [-1, 0]]}[z]
        m = [[u*v for u in a for v in b] for a in m for b in t]
    return m


REFLECTIONS = [
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12],
    [12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [6, 6, 6, 6, 6, 6, -6, -6, 6, -6, 6, -6, 6, -6, -6, 6],
    [6, 6, 6, -6, 6, 6, -6, 6, 6, -6, 6, 6, -6, 6, 6, 6],
    [6, 6, -6, 6, 6, 6, 6, -6, -6, 6, 6, 6, 6, -6, 6, 6],
    [6, 6, -6, -6, 6, 6, 6, 6, -6, 6, 6, -6, -6, 6, -6, 6],
    [-12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [6, -6, 6, 6, -6, 6, 6, 6, 6, 6, 6, -6, 6, 6, -6, 6],
    [6, -6, 6, -6, -6, 6, 6, -6, 6, 6, 6, 6, -6, -6, 6, 6],
    [6, -6, -6, 6, -6, 6, -6, 6, -6, -6, 6, 6, 6, 6, 6, 6],
    [6, -6, -6, -6, -6, 6, -6, -6, -6, -6, 6, -6, -6, -6, -6, 6],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [-12, 0, 0, 0, 0, 4, -8, -8, 0, -8, 4, -8, 0, -8, -8, 4],
    [-12, 0, 0, 0, 0, 4, 8, 8, 0, 8, 4, -8, 0, 8, -8, 4],
    [4, 0, -8, -8, 0, -12, 0, 0, -8, 0, 4, -8, -8, 0, -8, 4],
    [4, 0, 8, 8, 0, -12, 0, 0, 8, 0, 4, -8, 8, 0, -8, 4],
    [-12, 0, 0, 0, 0, 4, -8, 8, 0, -8, 4, 8, 0, 8, 8, 4],
    [-12, 0, 0, 0, 0, 4, 8, -8, 0, 8, 4, 8, 0, -8, 8, 4],
    [4, 0, -8, 8, 0, -12, 0, 0, -8, 0, 4, 8, 8, 0, 8, 4],
    [4, 0, 8, -8, 0, -12, 0, 0, 8, 0, 4, 8, -8, 0, 8, 4],
    [4, -8, -8, 0, -8, 4, -8, 0, -8, -8, 4, 0, 0, 0, 0, -12],
    [0, 0, 0, 12, 0, 0, -12, 0, 0, -12, 0, 0, 12, 0, 0, 0],
    [4, 8, 8, 0, 8, 4, -8, 0, 8, -8, 4, 0, 0, 0, 0, -12],
    [0, 0, -12, 0, 0, 0, 0, -12, -12, 0, 0, 0, 0, -12, 0, 0],
    [4, -8, 0, -8, -8, 4, 0, -8, 0, 0, -12, 0, -8, -8, 0, 4],
    [4, 8, 0, 8, 8, 4, 0, -8, 0, 0, -12, 0, 8, -8, 0, 4],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [4, -8, 0, 8, -8, 4, 0, 8, 0, 0, -12, 0, 8, 8, 0, 4],
    [0, 0, 12, 0, 0, 0, 0, 12, 12, 0, 0, 0, 0, 12, 0, 0],
    [4, 8, 0, -8, 8, 4, 0, 8, 0, 0, -12, 0, -8, 8, 0, 4],
    [0, 0, 0, -12, 0, 0, 12, 0, 0, 12, 0, 0, -12, 0, 0, 0],
    [4, -8, 8, 0, -8, 4, 8, 0, 8, 8, 4, 0, 0, 0, 0, -12],
    [4, 8, -8, 0, 8, 4, 8, 0, -8, 8, 4, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 0, 12, 0, 0, 12, 0],
    [-12, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0, 0, -12, 0, 0],
    [-12, 0, 0, 0, 0, 0, 0, 12, 0, 0, -12, 0, 0, 12, 0, 0],
    [-12, 0, 0, 0, 0, 0, 12, 0, 0, 12, 0, 0, 0, 0, 0, -12],
    [0, -12, 0, 0, -12, 0, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [0, 0, -12, 0, 0, -12, 0, 0, -12, 0, 0, 0, 0, 0, 0, -12],
    [0, 0, 0, -12, 0, -12, 0, 0, 0, 0, -12, 0, -12, 0, 0, 0],
    [0, 0, 0, 12, 0, -12, 0, 0, 0, 0, -12, 0, 12, 0, 0, 0],
    [0, 0, 12, 0, 0, -12, 0, 0, 12, 0, 0, 0, 0, 0, 0, -12],
    [0, 12, 0, 0, 12, 0, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
]
T = [[r[j:j+4] for j in range(0,16,4)] for r in REFLECTIONS]
def rad(i):
    return prod(9+2*k for k in range(i))


def ff(n,k):
    return fac(n)//fac(n-k) if 0<=k<=n else 0


def product(a,b):
    out=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]+=x*y
    return out


def times(x,a):
    return [x*y for y in a]


def add(a,b,m=1):
    x=a[:]+[Q(0)]*max(len(b)-len(a),0)
    for i,z in enumerate(b):x[i]+=m*z
    return x


def power(a,k):
    y=[Q(1)]
    for _ in range(k):y=product(y,a)
    return y


@lru_cache(None)
def transverse(k,i,j):
    # Coefficient of x^b r^i y^c s^j after the angular average
    # of ((1+xy)^2+rs+r*y^2+s*x^2+2*cosine*sqrt(rs))^8.
    b=k-2*i
    c=k-2*j
    assert min(b,c)>=0
    ans=Q(0)
    for a in range(min(i,j)+1):
        for u in range(min(i,j)-a+1):
            v=i-u-a
            z=j-u-a
            p=8-2*a-u-v-z
            t=b-2*z
            if p<0 or t<0 or t>2*p:continue
            m=fac(8)//(fac(p)*fac(2*a)*fac(u)*fac(v)*fac(z))
            ans+=Q(m*4**a*comb(2*p,t)*prod(range(1,2*a,2)),rad(a))
    return ans*2**(i+j)*fac(i)*fac(j)*rad(i)*rad(j)*fac(b)*fac(c)


@lru_cache(None)
def gram(k,i,j):
    return sum(comb(i,u)*comb(j,v)*transverse(k,u,v)
               for u in range(i+1) for v in range(j+1))


def pairing(k,a,b):
    return sum(x*y*gram(k,i,j) for i,x in enumerate(a) for j,y in enumerate(b) if x*y)


def top(k,a):
    # Multiply a homogeneous class of character degree k by h^(16-k)/(16-k)!.
    return comb(16,k)*fac(k)*sum(x*prod(Q(2*(12-j),15-2*j) for j in range(i))
                                for i,x in enumerate(a))


def profiles(k,a):
    return top(k,a),top(k+2,product(a,eta)) if k<=14 else Q(0)


def inputs():
    assert [gram(2,i,j) for i,j in [(0,0),(0,1),(1,1)]]==[480,768,7680]
    assert pairing(2,eta,[0,1])==1 and pairing(2,eta,[1])==0
    assert pairing(2,C,C)==norm2[1]
    assert profiles(2,C)==(Q(216,29),w)
    assert B[2]==Q(145,363)*w*w and profiles(4,B)==(Q(1036,29),Q(33,58))
    assert pairing(4,B,B)<norm2[2]
    for i in range(9):
        assert gram(16,0,i)==fac(16)*top(16,[0]*i+[1])
        if i<=7:
            m,h=profiles(2*i,[0]*i+[1])
            assert (2*i)*(16-2*i)*m==10752*h
    y=times(1/(w*w),add(times(6,B),power(C,2),-2))
    assert y==[Q(188,121),-Q(196,121),Q(48,121)]
    return y


def parts(j,i=1):
    if j==0:yield ()
    for p in range(i,j+1):
        for r in parts(j-p,p):yield (p,)+r


def bound2(a):
    return (fac(2*sum(a))//prod(fac(2*i) for i in a))**2*prod(norm2[i] for i in a)


def sqrt_up(x):
    assert x>=0
    y=10**30
    return Q(isqrt((x.numerator*y**2)//x.denominator)+1,y)


def floor_scaled(x,places=14):
    return int(x*10**places)


def central(k,a,z=shift2):
    # F, t*F', F'', W at t^2=z.
    q=16-k
    f,g=profiles(k,a)
    f*=z**(q//2)
    return [f,q*f,q*(q-1)*f/z,g*z**(q//2-1)]


def reference(a):
    mass,first,second,W=a
    assert mass>0 and W>0
    m=first/(16*mass)    # t times the mean
    val=-Q(1,5)+(second/240-m*m*mass/shift2)/W
    return m,val


def score(a):
    return 4*(a+17)**2/(5*((a+6)**2+14*(a+6)+113))


def gauss():
    x=[Q(0)]*4
    y=[Q(0)]*4
    alt=[Q(0)]*4
    for k in range(9):
        p=times(Q(1,fac(k)),power(C,k))
        x=add(x,central(2*k,p))
        if k<=6:
            v=product(p,add(times(6,B),power(C,2),-2))
            y=add(y,central(2*k+4,v))
            alt=add(alt,central(2*k+4,product(p,add(B,power(C,2),-Q(1,2)))))
    m0,a0=reference(x)
    def linear(u):
        F,G,H,W=u
        return (H/240+(m0*m0*F-m0*G/8)/shift2-(a0+Q(1,5))*W)/x[3]
    assert linear(x)==0
    assert Q(49275,10000)<linear(y)<Q(49276,10000)
    assert linear(alt)<0
    assert Q(179846513594993,10**14)<a0<Q(179846513594995,10**14)
    return m0,a0,linear(y),linear(alt)


def test(r,mu,ref,n,shift2):
    F=G=H=W=Q(0)
    FE=GE=HE=WE=Q(0)
    exact=tail=0
    for j in range(9):
        for a in parts(j):
            c=coef(a,r,n)
            p=a.count(1)
            z=a[p:]
            b=power(C,p)
            q=16-2*j
            if not z or z==(2,):
                if z:b=product(b,B)
                f,g,h,t=central(2*j,b,shift2)
                F+=f*c
                G+=g*c
                W+=t*c
                H+=(h/240+(mu*mu*f-mu*g/8)/shift2-(ref+Q(1,5))*t)*c
                exact+=1
                continue
            tail+=1
            k=16-2*sum(z)
            v=c*shift2**(q//2)/fac(q)
            def error(b):
                return v*sqrt_up(pairing(k,b,b)*bound2(z))
            f=error(b)
            FE+=f
            GE+=q*f
            # The terminal test is evaluated as a single vector. The subtracted
            # square of the new centered first coefficient is bounded below.
            h0=(mu*mu-q*mu/8+Q(q*(q-1),240))/shift2
            t=times(h0,b)
            if q>=2:
                e=times(q*(q-1)/shift2,product(b,eta))
                WE+=error(e)
                t=add(t,e,-(ref+Q(1,5)))
            HE+=error(t)
    assert (exact,tail)==(16,51)
    assert F>FE and W>WE
    loss=(abs(G-16*mu*F)+GE+16*abs(mu)*FE)**2/(256*shift2*(F-FE))
    assert H>HE+loss
    lower=ref+(H-HE-loss)/(W+WE)
    upper=ref+(H+HE)/(W-WE)
    print(r,'bounds',float(lower),float(upper),float(score(lower)),float((lower-ref)*r))
    assert 3>upper>lower>ref
    return dict(rank=r,retained=exact,bounded=tail,lower=lower,upper=upper,
                gain_times_rank_lower=floor_scaled((lower-ref)*r,6),
                a_lower_1e14=floor_scaled(lower),score_lower_1e14=floor_scaled(score(lower)))


@lru_cache(None)
def eulerian(k):
    """Numerator of sum_{m>=1} m^k x^m at denominator (1-x)^(k+1)."""
    if not k:return [0,1]
    a=eulerian(k-1)
    b=[0]*(k+2)
    for i,z in enumerate(a):
        b[i]+=i*z
        b[i+1]+=(k-i)*z
    assert sum(b)==fac(k)
    return b


@lru_cache(None)
def numerator(a):
    p=[1]
    for i in a:
        u=eulerian(2*i-1)
        y=[0]*(len(p)+len(u)-1)
        for j,t in enumerate(u):
            for k,f in enumerate(p):y[j+k]+=t*f
        p=y
    return p


def coef(a,r,n):
    j=sum(a)
    A=sum(z*prod(range(n-i+1,n+1))*prod(range(n+r,n+r+2*j-i))
          for i,z in enumerate(numerator(a)) if z and i<=n)
    return Q(A*(r+1)**j*r**len(a),
             (n*(n+r))**j*prod(range(r,r+2*j))*prod(fac(a.count(i)) for i in range(1,9)))


def direct(a,r,n):
    k=sum(a)
    m=[comb(r+t-1,t) for t in range(n+1)]
    D=m[-1]
    for i in a:
        m=[sum(h**(2*i-1)*m[t-h] for h in range(1,t+1)) for t in range(n+1)]
    return Q(m[-1]*r**len(a)*(r+1)**k,
             D*(n*(n+r))**k*prod(fac(a.count(i)) for i in range(1,9)))


def corner_units():
    # In the last-bit-first convention Y has two row blocks after
    # multiplying the first four rows by 24(S-H_1) and the last by 12.
    I4=eye(4)
    C4=plus(plus(word('XI'),word('ZI'),-2),word('JJ'))
    K=word('JX')
    b=scale(12,tr(K))
    u=set()
    for t in T:
        x=plus(scale(2,t),C4,-12)
        z=plus(scale(24,I4),mm(t,C4))
        m=mm(x,K)
        for h in T:
            y=[a+c for a,c in zip(z,m)]+[a+c for a,c in zip(b,h)]
            u.add(abs(det(y)))
    assert all(d%1009 for d in u)
    assert not all(d%3 for d in u)
    assert all(1009%k for k in range(2,32))
    return len(u)


def choose(r,n):
    # Round down the desired shift in unnormalized slope units.
    d=1009
    v=Q(r+1,n*(r+n))
    sq=shift2*d**2/v
    x=isqrt(sq.numerator//sq.denominator)
    if x%d==0:x+=1
    assert x%d!=0
    z=v*Q(x,d)**2
    assert abs(z-shift2)<Q(1,100000)
    return Q(x,d),z


def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    y=inputs()
    mu,z,t,alt=gauss()
    units=corner_units()
    for r,n in ((2,1),(2,7),(3,15),(7,40)):
        for j in range(9):
            for a in parts(j):
                assert coef(a,r,n)==direct(a,r,n)
        assert coef((1,),r,n)==1
        if n==1:
            assert coef((1,1),r,n)==0 and coef((2,),r,n)==1
        assert coef((2,),r,n)!=Q(6*(r+1),(r+2)*(r+3))
    out=[]
    for r in RANKS:
        n=r*32
        x,h=choose(r,n)
        a=test(r,mu,z,n,h)
        a.update(power=n,shift=str(x),normalized_squared=str(h))
        out.append(a)
    lo=min(a['lower'] for a in out)
    hi=max(a['upper'] for a in out)
    print('envelope',float(lo),float(hi),float(score(lo)))
    assert lo>Q(179846618,10**8) and hi<Q(179849,100000)
    assert score(lo)>Q(99897970951,10**11)
    for a in out:
        a['a_upper_1e14']=floor_scaled(a['upper'])+1
        del a['lower'],a['upper']
    data=dict(prime=1009,absolute_determinants=units,ranks=out,
              strict_a='1.79846618',strict_projection='0.99897970951',
              faults=['use an input determinant divisor for the prime',
                      'replace finite coefficient by its simplex limit',
                      'substitute a nonzero mixed weight at power one'])
    p=ROOT/'receipts/45_finite.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(data,indent=2)+'\n')
    print('45 finite symmetric powers passed')


if __name__=='__main__':main()
