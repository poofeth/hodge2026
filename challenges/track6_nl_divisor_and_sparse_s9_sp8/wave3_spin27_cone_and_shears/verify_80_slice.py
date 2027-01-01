#!/usr/bin/env python3
"""A six-parameter nodal determinant and the reverse-product trace test."""
from fractions import Fraction as Q
from math import factorial, prod
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
w,d=Q(11,116),Q(7,29)


def chern(r,c,a):
    # Coordinates are coefficients of theta^j Z^k.
    u=r*a
    x,y=Q(r*(r-1),2)*a*a,-c
    z,b=Q(r*(r-1)*(r-2),6)*a**3,-(r-2)*c*a
    # Newton identities.
    assert (u*u-2*x)/2==Q(r*a*a,2)
    assert -y==c
    assert u**3-3*u*x+3*z==r*a**3 and -3*u*y+3*b==6*c*a
    l=[x*x-u*z,2*x*y-u*b,y*y]
    assert l==[Q(r*r*(r*r-1)*a**4,12),-r*c*a*a,c*c]
    return l


def slice(r,k,t,a,unit=1):
    n,m=58*k*k,7*r
    assert -n*r*d/2+m*k*k==0
    assert -n*r*d/2+(m-1)*k*k!=0
    R=n*r+2*m
    c=n*r*w*unit**2
    assert c==Q(11,2)*r*k*k*unit**2
    A,B,C=chern(R,c,a)
    norm=Q(factorial(12)*161280,factorial(16))
    theta2Z=Q(-8,5)
    Z2=(norm+64)/25
    assert Z2==Q(176,65)
    N=t**12*factorial(16)*(A+theta2Z*B+Z2*C)
    pair=-Q(c,5)*t**12*factorial(12)*161280
    assert N.denominator==1 and pair.denominator==1 and N>0>pair
    assert N!=t**12*factorial(16)*(A-theta2Z*B+Z2*C)
    return dict(input_rank=r,k=k,cut=t,twist=a,unit=unit,bundle_copies=n,each_line=m,
                rank=R,second_Z=c,nodes=int(N),primitive_pairing=int(pair))


def profile(a,k):
    # At u=1,v=0 only the axial coefficient and its first two
    # derivatives plus the v^2 term of the determinant profile matter.
    t=Q(k*k,6480)
    f=g=h=y=Q(0)
    for i in range(9):
        for j in range(9-i):
            b=prod((16-2*l)*(24-2*l) for l in range(i))
            q=t**(i+j)*((Q(a,10)-3)/2)**j*b/(factorial(i)*factorial(j))
            n=16-2*i-2*j
            v=q*factorial(16-2*i)/factorial(n)
            f+=v
            g+=v*n
            h+=v*n*(n-1)
            if n>=2:
                y+=q*(16-2*i)*factorial(14-2*i)/factorial(n-2)
    z=(15*y-h)/(10752*f)
    mu=g/(16*f)
    alpha=(h/f-768*z)/240
    return mu-Q(1,2),alpha-mu+Q(1,4)


def solve(rows):
    return all(x*v==y*u for x,y in rows for u,v in rows) and all(x or not y for x,y in rows)


def reverse():
    # Rows multiply G lambda and G^2 respectively, with G^2 nonzero.
    u=profile(5,23)
    v=profile(14,5)
    assert u[0]<0<v[0] and min(u[1],v[1])>0
    assert not solve([u,v]) and solve([u,u])
    assert not solve([(0,-d)])
    n=203
    assert n*d==7**2
    assert all(m*d!=k*k for m in range(1,n) for k in range(1,8))
    assert solve([(7,49-n*d),(-7,49-n*d)])
    # A transposition with one cycle of length 2 and n-2 fixed points.
    # On equal copies the twisted trace of o^2 sees 4+n-2.
    row=(7,49-(4+n-2)*d)
    assert row[1]==-2*d and not solve([(7,49-n*d),row])
    return dict(rotation_row=[0,-d],common_rows_0_19=[u,v],
                determinant=u[0]*v[1]-v[0]*u[1],
                first_square_twist=7,copy_count=n,permutation_row=row)


def two_sided():
    # Pure normalized second-character difference of centered systems.
    # One centered low input with defect d and a Gaussian high limit.
    a=Q(11722425455818723291850281227708724945,6519340784279034501622848933831019711)
    h=Q(343761423698087285,1043059861918246918853)
    dh=(3-a)*h
    wt=d/dh
    assert wt>0 and wt*dh==d and wt*h-w>0
    assert (wt+1)*dh!=d
    return dict(high_to_low_rank_at_fixed_units=wt,signed_second_difference=wt*h-w,
                residual=wt*dh-d)


def main():
    out=dict(formula_evaluations_only=[slice(*v) for v in
        ((290000,1,3,48),(290000,7,84,1200),(3,2,12,200,4))],
        horizontal_directions=6,transverse_square=-d,reverse=reverse(),
        two_sided_limit=two_sided(),
        scope='Examples evaluate intersection formulas. Existence uses sufficiently large k, cut and twist in that order.',
        rejected=['delete one line pair','wrong sign of mixed intersection','discard block projector',
                  'discard equal-factor permutation','wrong ratio for signed difference'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/80_slice.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
    print('normalized transverse square',-d,'common rows determinant',float(out['reverse']['determinant']))


if __name__=='__main__':
    main()
