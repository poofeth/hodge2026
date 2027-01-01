#!/usr/bin/env python3
"""Three evaluation kernels on a fourfold, the local degeneracy and both node formulas."""
from fractions import Fraction as Q
from itertools import permutations
from math import prod, factorial, comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def det(a):
    return sum((-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))*
               prod(row[j] for row,j in zip(a,p,strict=True))
               for p in permutations(range(len(a))))


def local():
    # Betti numbers of the ideal of one point plus rank r-1 free.
    data=[]
    for r in [2,72,20880000]:
        b=[r+3,6,4,1]
        path=[b]
        for j in range(3):
            n=sum(x*(-1)**i for i,x in enumerate(b))
            P=n+4
            assert b[0]<=P and b[0]+1<=P
            b=[b[1]+P-b[0]]+b[2:]
            assert sum(x*(-1)**i for i,x in enumerate(b))==4
            path.append(b)
        assert path[1:]==[[7,4,1],[5,1],[4]]
        data.append(path)
    # K -> O^8 has three constant columns and one maximal-ideal column.
    # A rank-four projection. The complementary test uses the first
    # three columns in Gaussian elimination.
    pi=[[1,0,0,1,2,0,-1,0],[0,1,0,2,-1,1,0,2],
        [0,0,1,3,0,-1,1,1],[1,1,1,4,3,0,-1,-1]]
    def jac(a):
        return [det([[*v[:3],v[i]] for v in a]) for i in range(3,7)]
    j=jac(pi)
    assert j==[-2,2,0,-1]
    m=[v.copy() for v in pi]
    m[-1][3:7]=[sum(v[i] for v in pi[:3]) for i in range(3,7)]
    assert not any(jac(m)) and det([[*v[:3],v[-1]] for v in m])!=0
    return dict(betti_numbers=data,local_jacobian=j,bad_projection=jac(m))


def change(z,n,p):
    # ch = r + x H + y H^2 + b Z + t H^3 + u H Z, top degree omitted.
    r,x,y,b,t,u=z
    return p-r,-x-r*n,-y-n*x-r*n**2/2,-b,-t-n*y-x*n**2/2-r*n**3/6,-u-n*b


def dual(z):
    r,x,y,b,t,u=z
    return r,-x,y,b,-t,-u


def chern(z):
    r,x,y,b,t,u=z
    return x, x*x/2-y, -b, 2*t+x**3/6-x*y, 2*u-x*b


def count(z):
    x,m,n,p,q=chern(z)
    return (m*m-x*p,2*m*n-x*q,n*n)


def test_c(z):
    v=dual(change(z,0,8))
    a,b,c,d,e=chern(z)
    assert chern(v)==(a,a*a-b,-c,a**3-2*a*b+d,e-2*a*c)
    assert count(z)==count(v)
    return count(v)


def calc(r,k,t,s):
    R=Q((58*k*k+14)*r)
    c=Q(11*r*k*k,2)
    z=(R,Q(0),Q(0),c,Q(0),Q(0))
    z=change(z,s,R+4)
    z=change(z,10*s,8)
    assert z[0]==4 and z[3]==c
    rows=[]
    for i in range(6):
        ai=change(z,i,8)
        a=change(ai,0,8)
        rows.append(test_c(a)[0])
    for i in range(4):
        rows=[y-x for x,y in zip(rows,rows[1:])]
    assert rows==[20*24]*2
    n=(int(R)+10)*s*100
    v=dual(change(z,n,8))
    assert v[0]==4 and v[3]==-c and v[1]>0
    j=test_c(change(dual(v),0,8))
    val=(j[0]-Q(8,5)*j[1]+Q(176,65)*j[2])*factorial(16)*t**12
    pair=c*factorial(12)*161280*t**12/5
    assert val.denominator==pair.denominator==1 and min(val,pair)>0
    assert count(dual(change(z,n,9)))!=j or dual(change(z,n,9))[0]!=4
    return dict(R=R,c=c,determinant_degree=v[1],twists=[s,10*s,n],
                cut=t,node_integrand=j,nodes=val,primitive_pairing=pair)


def cohomology():
    # Relative cohomology of O(1-j) on the projective factor.
    surv=[(j,comb(4,j)*comb(4-j,3)) for j in range(5) if 1-j>=0]
    assert surv==[(0,4),(1,4)] and all(1-j>=-3 for j in range(5))
    # Degree zero at j=0, top cohomology at j=4 for O(-j).
    assert [j for j in range(5) if -j>=0 or -j<=-4]==[0,4]
    # H^1 of the twisted submaximal-minor resolution.
    vanish=[set(),{2,3,4},{2,3,4},{1,2,3,4}]
    possible=[(j,q) for j in range(4) for q in range(5)
              if q+j-3==1 and q not in vanish[j]]
    assert possible==[(0,4)]
    assert all(5-j in vanish[j] for j in range(1,4))
    # Dropping H^2(S) vanishing adds an unchecked term.
    assert 2+2-3==1 and 2 in vanish[2]
    return dict(O1_complex_ranks=surv,defect_survivors=possible,
                reverse_H2=4*8*comb(16,2),bundle_rank=4)


def main():
    out=dict(local=local(),cohomology=cohomology(),leading_node_coefficient=20,
             arithmetic_examples_only=[calc(2,1,6,30),calc(290000,7,60,120)],
             rejected=['rank-four projection with zero determinant differential',
                       'extra ambient generator changes kernel rank'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/81_kernel_slice.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
    print('rank',out['cohomology']['bundle_rank'],'reverse H2',out['cohomology']['reverse_H2'])


if __name__=='__main__':
    main()
