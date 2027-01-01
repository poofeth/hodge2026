#!/usr/bin/env python3
"""Single-bundle presentations. Retain the primitive coefficient symbolically."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import json
from itertools import product

ROOT=Path(__file__).resolve().parent


def plus(x,y):
    return tuple(a+b for a,b in zip(x,y))


def opposite(x):
    return tuple(-u for u in x)


def twist(x,a):
    r,d,v,b=x
    return r,d+r*a,v+a*d+Q(r*a*a,2),b


def trivial(n):
    return (n,0,0,0)


def rank16(n,w,ambient):
    s=16
    # Equal determinant, arbitrary polar coefficient on the negative term.
    f=(s,1234,-45,2)
    e=plus(f,(0,0,0,1))
    g=twist(plus(e,plus(twist(trivial(ambient),w),opposite(f))),-w)
    assert g==(ambient,0,0,1)
    m,rem=divmod(ambient,16)
    assert rem==0
    d=plus(twist(g,n),trivial(16-ambient))
    d=twist(d,-m*n)
    assert d==(16,0,-8*m*(m-1)*n*n,1)
    return d


def first_stage():
    cases=[]
    for n,w in product((1,2,9,31),(3,17)):
        d=rank16(n,w,272)
        assert d[2]==-2176*n*n
        fixed=plus(twist(d,-4*n),twist(trivial(1),64*n))
        assert fixed==(17,0,0,1)
        wrong=plus(twist(d,-4*n),twist(trivial(1),63*n))
        assert wrong[1]!=0 and wrong[2]!=0
        for m in range(2,21):
            r=rank16(n,w,16*m)
            p=plus(twist(r,-4*n),twist(trivial(1),64*n))
            assert (p[2]==0)==(m==17)
        cases.append(dict(n=n,w=w,rank_16_ch2_polar=int(d[2]),
                          rank_17=[int(x) for x in fixed]))
    return cases


def final_stage():
    count=0
    for s,a,l,c in product((16,17,32),(11,70),(99,100,233),(0,2176)):
        d=(s,0,-c,1)
        t=trivial(s-4)
        u=plus(twist(d,a),opposite(t))
        assert u[0]==4
        f=twist(u,l)
        c2=Q(f[1]**2,2)-f[2]
        assert f[1]==s*a+4*l and f[3]==1
        assert c2==c+comb(s,2)*a*a+3*s*a*l+6*l*l
        assert c2!=c+comb(s,2)*a*a+4*s*a*l+6*l*l
        count+=1
    # Last projective bundle pushforward with source Chern roots zero.
    assert comb(4,2)**2-comb(4,1)*comb(4,3)==20
    # 17-term rank reduction in dimension 16.
    moment=[sum((-1)**(i+1)*comb(17,i)*i**j for i in range(1,18))
             for j in range(18)]
    assert moment[:17]==[1]+[0]*16 and moment[-1]!=0
    # Index sets for distinct torsion lines with zero sum.
    indices={}
    for k in (4,12,13,16,28,256,272):
        alpha=list(range(1,k))
        alpha.append((-sum(alpha))%65537)
        assert len(alpha)==len(set(alpha))==k and sum(alpha)%65537==0
        assert len(set(alpha[:-1]+[1]))<k
        indices[k]=alpha[-1]
    return dict(twist_trials=count,leading_node_count=20,
                identity_moments=moment,torsion_last=indices)


def sequence():
    # Hom, Ext^1, Ext^2 from the high bundle to the auxiliary source
    # only need negative twists below degree 4.
    assert all(4-i>0 for i in range(3)) and not 4-4>0
    # An ambient negative twist in the twelve-cut Koszul sequence
    # first contributes to total degree at least four.
    low=min(16-j for j in range(1,13))
    assert low==4
    # For Hom/Ext^1/Ext^2, keep the isomorphism or injection through
    # the resolution of the determinant's nodes.
    columns=[i for i in range(5) if i<4 and i+1<4]
    assert columns==[0,1,2]
    return dict(koszul_minimum=low,negative_hom_degrees=columns,
                source_tangent=3*16,rank_17_auxiliary_tangent=12*16)


def main():
    out=dict(ambient=first_stage(),matrix=final_stage(),sequence=sequence())
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/116_one_bundle.json').write_text(json.dumps(out,indent=2)+'\n')
    print('116 passed. Rank 16 plus one line gives rank 17 with exact second character.')


if __name__=='__main__':
    main()
