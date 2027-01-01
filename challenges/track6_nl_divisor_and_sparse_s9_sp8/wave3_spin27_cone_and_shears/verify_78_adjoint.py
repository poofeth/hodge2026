#!/usr/bin/env python3
"""An isolated step after inversion, degree-eight signs and adjoint laws."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod, factorial, comb
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
r8 = range(8)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def add(a, b, k=1):
    return [[x + k*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def times(c, a):
    return [[c*x for x in row] for row in a]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mm(a, b):
    col = list(zip(*b))
    return [[dot(u, v) for v in col] for u in a]


def tr(a):
    return [list(v) for v in zip(*a)]


def word(s):
    m = [[1]]
    for z in s:
        t = {'I': eye(2), 'X': [[0, 1], [1, 0]], 'Z': [[1, 0], [0, -1]],
             'J': [[0, 1], [-1, 0]]}[z]
        m = [[u*v for u in a for v in b] for a in m for b in t]
    return m


I = eye(8)
C = [word(s) for s in ('XII', 'ZII', 'JJI', 'JXJ', 'JZJ')]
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
VERT = range(48)
P,Q5=C[3:5]
I4=eye(4)
O4=times(0,I4)
D=add(add(word('XI'),word('ZI')),word('JJ'))
K=word('JX')
order=[2*i+j for j in range(2) for i in range(4)]


def block(a,b,c,d):
    return [x+y for x,y in zip(a,b)]+[x+y for x,y in zip(c,d)]


def alt(a):
    return [[a[i][j] for j in order] for i in order]


MOD=1009
UPPER=[(i,j) for i in r8 for j in range(i,8)]


def rank_mod(a):
    pivots={}
    for x in a:
        z=x
        for i in range(len(z)):
            if not z[i]%MOD: continue
            if i not in pivots:
                h=pow(z[i],-1,MOD)
                pivots[i]=[(u*h)%MOD for u in z]
                break
            z=[(u-z[i]*v)%MOD for u,v in zip(z,pivots[i])]
        if len(pivots)==len(z):break
    return len(pivots)


U=alt(P)
W=mm(word('IJ'),D)
F=add(word('JJ'),word('XI'),-1)


def inv_mod(m):
    a=[[x%MOD for x in row]+v for row,v in zip(m,I)]
    for k in r8:
        p=next(i for i in range(k,8) if a[i][k])
        a[p],a[k]=a[k],a[p]
        z=pow(a[k][k],-1,MOD)
        v=[x*z%MOD for x in a[k]]
        for i in r8:
            if k!=i and a[i][k]:
                z=a[i][k]
                a[i]=[(x-z*y)%MOD for x,y in zip(a[i],v)]
        a[k]=v
    return [r[8:] for r in a]


def labels():
    out=[]
    for t,y in product(T,repeat=2):
        a=add(times(12,W),mm(F,t),-1)
        b=add(times(12,F),mm(W,t))
        w=block(a,O4,O4,times(12,I4))
        v=block(b,times(12,K),mm(tr(K),a),y)
        p=add(U,mm(w,inv_mod(v)),-2)
        assert not any(z%MOD for r in add(mm(add(U,p,-1),v),w,-2) for z in r)
        out.append([[x%MOD for x in r] for r in p])
    return out


def isolated():
    out=labels()
    flat=[tuple(y[i][j] for i,j in UPPER) for y in out]
    z=set(flat)
    assert len(z)==2304 and rank_mod(flat)==36
    assert any(tuple(-v%MOD for v in f) not in z for f in flat)
    d=[(x-y)%MOD for x,y in zip(flat[22],flat[70])]
    assert [i for i,f in enumerate(flat) if tuple((x-y)%MOD for x,y in zip(f,d)) in z]==[22]
    mm1=add(out[22],out[70],-1)
    u=[0,-2,-5,-3,1,-1,6,0]
    assert all((36*mm1[i][j]+5*u[i]*u[j])%MOD==0 for i,j in product(r8,repeat=2))
    v=[dot(x,u) for x in alt(Q5)]
    a=[tuple(dot(row,v)%MOD for row in y) for y in out]
    c=Counter(a)
    assert c[a[41]]==1
    # Force an actual collision on the leading spectator test.
    assert c[a[22]]>=2
    assert a[22]!=a[70]
    return dict(ordered_step=[22,70],rank_one_direction=u,Q_in_site_order=v,
                unique_spectator=41,spectator_modular_singletons=sum(x==1 for x in c.values()),
                distinct_images=len(c),spectator_collision=[i for i,y in enumerate(a) if y==a[22]],
                slope_span=36,prime=MOD)


def high():
    # Gaussian axis a=5/11, coefficient w=1, shift 7.
    k=Q(7)
    f=g=h=m=Q(0)
    for i in range(9):
        for j in range(9-i):
            c=prod((16-2*l)*(24-2*l) for l in range(i))*Q(-14,11)**j
            c/=factorial(i)*factorial(j)
            d=16-2*i
            n=d-2*j
            y=c*factorial(d)/factorial(n)
            f+=y*k**n
            g+=y*n*k**(n-1)
            h+=y*n*(n-1)*k**(n-2)
            if n>=2:
                m+=c*d*factorial(d-2)/factorial(n-2)*k**(n-2)
    w=(15*m-h)/(10752*f)
    alpha=(h/f-768*w)/240
    mu=g/(16*f)
    a=3-(mu*mu-alpha)/w
    assert f>0 and w>0 and Q(7,5)<a<3
    return dict(variance=a,variance_display=float(a),t=7,mass=f,mean=mu,coefficient=w)


def signs():
    r=290000
    c=Q(r*r,r*r-1)
    l=Q(-128,203)
    x,y=Q(-9984,5887),Q(4992,5887)
    u=c*(2*l+x)
    assert u==-17408*c/5887
    coin,cyclic=[3*(u+4*c**2*b) for b in (x,y)]
    assert coin<0<cyclic
    target=cyclic/(cyclic-coin)
    assert 0<target<1 and target*coin+(1-target)*cyclic==0
    assert target*coin+(1-target)*coin!=0
    # Also check the simultaneous high-rank and small-rank formula directly.
    for n in (3,7,290000):
        counts=Counter((i%5)-2 for i in range(n))
        diff=sum((a-b)**2*ma*mb for a,ma in counts.items() for b,mb in counts.items())
        assert diff==2*n*sum(t*t*m for t,m in counts.items())-2*sum(t*m for t,m in counts.items())**2
    return dict(rank=r,adjoint_rank=r*r-1,second_multiplier=2*c,one=u,
                coincident=coin,cyclic=cyclic,coincident_fraction=cyclic/(cyclic-coin))


def main():
    out=dict(generic_product=isolated(),high=high(),color=signs(),
             rejected=['use a colliding spectator','replace the cyclic triple by identical colors'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/78_adjoint.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
    print(out['generic_product'],out['high']['variance_display'])


if __name__=='__main__':
    main()
