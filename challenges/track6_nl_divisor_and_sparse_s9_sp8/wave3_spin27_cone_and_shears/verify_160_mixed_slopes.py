#!/usr/bin/env python3
"""Mixed-slope line, Chern division, and the cubic Euler obstruction."""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent

def poly_mul(x,y):
    # Ring Q[H,P]/(P^2,H^5,H^4 P), encoded by the two columns of each grade.
    r=[(0,0)]*5
    for i in range(5):
        for j in range(5-i):
            a,b=x[i];c,d=y[j]
            e,f=r[i+j];r[i+j]=e+a*c,f+a*d+b*c
    return r

def plus(x,y):return [(a+c,b+d) for (a,b),(c,d) in zip(x,y)]
def scale(a,x):return [(a*b,a*c) for b,c in x]
def one(c=1):return [(c,0)]+[(0,0)]*4
def exponent(a,b=0):return [(1,0),(a,b)]+[(0,0)]*3
def inverse(L):
    inv=one()
    for _ in range(4):inv=plus(one(),poly_mul(plus(one(),scale(-1,L)),inv))
    assert poly_mul(inv,L)==one()
    return inv

def grade(x,i):return [(0,0)]*i+[x[i]]+[(0,0)]*(4-i)
def deg(x,i):
    a,b=x[i];return a+F(b,16)
def power(c,i):
    p=one()
    for _ in range(i):p=poly_mul(p,c)
    return p
def newton(c):
    v=[one()]
    for i in range(1,5):
        p=scale((-1)**(i-1)*i,grade(c,i))
        for j in range(1,i):p=plus(p,scale((-1)**(j-1),poly_mul(grade(c,j),v[i-j])))
        v.append(p)
    return v

def row(U,lam):
    # The 15 remaining eigenvalues are U/2. Along P the large one is -lam U^2.
    q=k=1;R=U-q;m=R+5*k
    T=lam*U*U+F(U,2)
    # D=O^8-E^vee, at b=0 in the test. d approximates A/m in the transverse direction.
    d0=F(9,2);d1=T/m
    w=F(U,2)-T/16;s=-w
    C=power(inverse(exponent(-1)),5)
    D=poly_mul(poly_mul(C,exponent(U)),poly_mul(exponent(R-F(U,2),T),
                   inverse(exponent(U-F(U,2),T))))
    d=exponent(d0,d1)
    L=exponent(m-d0,-d1)
    Q=poly_mul(D,inverse(L))
    assert D[1]==(m,0) and Q[1]==d[1]
    assert poly_mul(L,Q)==D
    a=deg(Q,1)
    assert abs(a-s/m)<7
    assert F(D[2][0],m)<5 and D[2][0]>=0
    assert F(d0)<2*D[2][0]/m
    assert abs(deg(Q,2))<150*(1+a)
    assert abs(deg(Q,3))<200*m*(1+a)
    assert abs(deg(Q,4)-deg(D,4))<400*m*m*(1+a)
    # Newton's fourth power is -4 c4 plus terms involving only c1,c2,c3.
    p=newton(Q);ch4=deg(p[4],4)/24
    assert ch4==deg(plus(plus(power(grade(Q,1),4),
        scale(-4,poly_mul(power(grade(Q,1),2),grade(Q,2)))),
        plus(scale(2,power(grade(Q,2),2)),plus(
              scale(4,poly_mul(grade(Q,1),grade(Q,3))),scale(-4,grade(Q,4))))),4)/24
    quot=24*ch4/(q*U*U*s)
    assert abs(quot-1)<F(500,U)
    assert ch4>0
    # If the fourth Chern class is dropped this leading positive term disappears.
    bad=Q.copy();bad[4]=(0,0)
    miss=deg(newton(bad)[4],4)/(q*U*U*s)
    assert abs(miss)<F(500,U)
    return dict(U=U,lam=str(lam),a=str(a),scaled=str(quot),
                without_fourth=str(miss),ratio_to_cubic=str(ch4/(1+a)**3))

def hns():
    n=0;forced=0
    for a,b,c,d in product(range(25),repeat=4):
        if not a>=b>=c>=d:continue
        m=a+b+c+d
        if not m:continue
        s=a*a+b*b+c*c+d*d
        assert s<=a*m
        gap=F(m*m-s,m)
        assert m-a<=gap
        if gap<m/2:
            assert a>b;forced+=1
        n+=1
    assert n and forced
    # Allowing a negative terminal slope would be a bad relaxation.
    row=(10,10,0,-4)
    assert sum(x*x for x in row)>max(row)*sum(row)
    return dict(lists=n,large_lines=forced)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    rows=[row(U,lam) for lam in (F(1,8),F(2),F(9)) for U in (1000,10**4,10**5,10**6)]
    for l in range(3):
        run=rows[4*l:4*l+4]
        assert all(F(b['ratio_to_cubic'])>5*F(a['ratio_to_cubic']) for a,b in zip(run,run[1:]))
    out=dict(slopes=hns(),growth=rows,leading_numerator=1,leading_denominator=24)
    f=ROOT/'receipts/160_mixed_slopes.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('160 passed',out['slopes'],float(F(rows[-1]['scaled'])))
