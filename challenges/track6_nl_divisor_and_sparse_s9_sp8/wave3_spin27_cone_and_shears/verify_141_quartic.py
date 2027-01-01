#!/usr/bin/env python3
"""Independent Chern multiplication and the rational rank-two obstruction at 3."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
P=F(48,325)


def discrepancy(u,b,x):
    # A coefficient is (degree, polar component, primitive component).
    # H*primitive=0, primitive^2=(48/325)*H^4.
    m=lambda a:(F(a),F(0))
    def add(v,w):return v[0]+w[0],v[1]+w[1]
    def neg(v):return -v[0],-v[1]
    def mul(a,i,b,j):
        if not i:return b[0]*a[0],b[1]*a[0]
        if not j:return a[0]*b[0],a[1]*b[0]
        return m(a[0]*b[0]+P*a[1]*b[1])
    one=m(1);zero=m(0)
    w=[one,m(-3*u),(4*u*u+F(16*b,25),F(x))]
    c=(F(8*b,5),F(-b))
    v=[one,zero,c,zero,m(mul(c,2,c,2)[0]/2)]
    g=[]
    for n in range(5):
        t=v[n]
        for j in range(1,min(n,2)+1):
            t=add(t,neg(mul(w[j],j,g[n-j],n-j)))
        g.append(t)
    assert g[1]==m(3*u) and g[4][1]==0
    return g[4][0]


def identity():
    table={}
    # Compute the four basis coefficients from the polynomial c(V)/c(W).
    def val(t,b,z):
        return 8125*discrepancy(t,b,F(z-b,2))
    a=val(0,0,1)
    c=-val(1,0,0)
    e=-val(0,1,0)
    d=-val(1,1,0)-c-e
    assert [a,c,d,e]==[300,89375,33800,-5708]
    n=0
    for u,b,z in product(range(-1,5),range(-2,6),range(-3,4)):
        assert val(u,b,z)==a*z*z-c*u**4-d*u*u*b-e*b*b
        n+=1
    return dict(coefficients=[int(v) for v in (a,c,d,e)],tests=n,primitive_square=str(P))


def descent():
    a,c,d,e=300,89375,33800,-5708
    zeros=[]
    for x,y in product(range(3),repeat=2):
        v=c*x*x+d*x*y+e*y*y
        assert (v-(x+y)**2-x*x)%3==0
        if v%3==0:zeros.append([x,y])
    assert zeros==[[0,0]]
    assert a%3==0 and a%9!=0
    # The homogeneous equation has no primitive residue modulo nine.
    good=[]
    for x,y,z in product(range(9),repeat=3):
        if (c*x*x+d*x*y+e*y*y-a*z*z)%9:continue
        assert not any(v%3 for v in (x,y,z))
        good.append([x,y,z])
    assert len(good)==27
    assert (a*1)%3==0  # modulo three alone would miss this third coordinate
    # A wrong mixed term changes the anisotropy certificate.
    wrong=[(x,y) for x,y in product(range(3),repeat=2)
           if (x or y) and not (c*x*x+(d+1)*x*y+e*y*y)%3]
    if not wrong:
        wrong=[(x,y) for x,y in product(range(3),repeat=2)
               if (x or y) and not ((c+1)*x*x+d*x*y+e*y*y)%3]
    assert wrong
    return dict(zeros_mod_three=zeros,solutions_mod_nine=len(good),primitive_mod_nine=0,
                wrong_coefficient_witness=list(wrong[0]))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(formula=identity(),descent=descent())
    path=HERE/'receipts/141_quartic.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('141 passed',out)
