#!/usr/bin/env python3
"""A local polynomial model for the two commuting actions.

Each coefficient is in Q[x,y]. The two exterior letters are only needed
when the two directional operators are commuted. Includes high derivatives.
"""
from fractions import Fraction as Q
from collections import Counter
from itertools import product
from math import factorial,comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def add(*pairs):
    r=Counter()
    for a,v in pairs:
        for k,b in a.items():
            r[k]+=b*v
    return {k:b for k,b in r.items() if b}


def d(a,index):
    out={}
    for k,t in a.items():
        if k[index]:
            p=list(k)
            p[index]-=1
            out[tuple(p)]=t*k[index]
    return out


def star(a,b,sgn=1,cap=100):
    r=Counter()
    # exp((d_x d_y - d_y d_x)/2) on two arguments.
    for (p,q),u in a.items():
        for (x,y),v in b.items():
            for i in range(min(p,y)+1):
                for j in range(min(q,x)+1):
                    if i+j>cap:
                        continue
                    z=comb(p,i)*comb(y,i)*factorial(i)*comb(q,j)*comb(x,j)*factorial(j)
                    r[p+x-i-j,q+y-i-j]+=u*v*Q(z*(-1)**j*sgn**(i+j),2**(i+j))
    return {k:x for k,x in r.items() if x}


def bracket(a,b):
    return add((star(a,b),1),(star(b,a),-1))


def test():
    one={(0,0):1}
    x={(1,0):1}
    y={(0,1):1}
    assert bracket(x,y)==one and bracket(y,x)=={(0,0):-1}
    p={(4,0):2,(1,2):3,(0,2):-5}
    q={(0,4):-3,(2,2):4,(2,0):1}
    r={(3,1):-2,(0,3):5,(1,0):2}
    functions=[one,x,y,p,q,r]
    pairs=0
    for a,b in product(functions,repeat=2):
        assert star(a,b)==star(b,a,-1)
        for j in range(2):
            assert d(star(a,b),j)==add((star(d(a,j),b),1),(star(a,d(b,j)),1))
        pairs+=1
    for a,b,c in product(functions,repeat=3):
        assert star(a,star(b,c))==star(star(a,b),c)
    assert star(p,q,cap=1)!=star(p,q)
    assert star(star(p,q,cap=1),r,cap=1)!=star(p,star(q,r,cap=1),cap=1)
    # Two one-form components of the left action, affine on the right.
    l=p,q
    k=add((x,3),(y,2),(one,5)),add((x,1),(y,-4))
    def conn(i,f):
        return add((d(f,i),1),(star(l[i],f),1),(star(f,k[i]),1))
    def curv(f,sign):
        return add((d(f[1],0),1),(d(f[0],1),-1),(bracket(*f),sign))
    left=curv(l,1)
    right=curv(k,-1)
    bad=curv(k,1)
    assert right=={(0,0):13} and bad!=right
    for f in functions:
        a=add((conn(0,conn(1,f)),1),(conn(1,conn(0,f)),-1))
        b=add((star(left,f),1),(star(f,right),1))
        assert a==b and a!=add((star(left,f),1),(star(f,bad),1))
    # Frame changes holomorphic in neither variable are not constants for star.
    assert star(x,r)!=star(r,x)
    return dict(associativity=len(functions)**3,derivation_tests=2*pairs,
                left_right_curvatures=len(functions),right_curvature=str(right[0,0]),
                wrong_sign=str(bad[0,0]))


def multiple():
    # Associativity on exponentials: three independent constant pairings.
    # Compare the distributions of a fixed number of derivatives on 12,13,23.
    out=0
    for i,j,k in product(range(10),repeat=3):
        left=Q(comb(j+k,j),factorial(i)*factorial(j+k))
        right=Q(comb(i+j,i),factorial(i+j)*factorial(k))
        assert left==right==Q(1,factorial(i)*factorial(j)*factorial(k))
        out+=1
    return out


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    z=dict(local_product=test(),triple_coefficient_checks=multiple(),
           controls=['left sign used on the right','truncated at the first derivative',
                     'nonconstant holomorphic frame change treated as constant'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/25_product.json').write_text(json.dumps(z,indent=2)+'\n')
    print('25 local actions passed',z['local_product'])


if __name__=='__main__':
    main()
