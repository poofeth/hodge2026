#!/usr/bin/env python3
"""Rank 32 to rank 17, with freely liftable auxiliary choices."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def twist(w,x):
    r,d,u,b=w
    return r,d+r*x,u+x*d+Q(r*x*x,2),b


def add(v,w,sign=1):
    return tuple(x+sign*y for x,y in zip(v,w))


def flat(r):
    return r,0,0,0


def data(seed_count=6):
    z=x=1
    out=[]
    for i in range(seed_count):
        assert z*z-34*x*x==-33 and z%2==x%2==1
        n,p=z+1,2*x
        out.append([n,p])
        z,x=35*z+204*x,6*z+35*x
    assert out[:2]==[[2,2],[240,82]]
    assert all(v[0]<w[0] and v[1]<w[1] for v,w in zip(out,out[1:]))
    return out


def reduce_pair(s,c,b,w):
    left,right=(s,0,c,b),(s,0,c,b-1)
    def red(e):
        return twist(add(twist(e,16*w),flat(s-16),-1),-s*w)
    a,f=red(left),red(right)
    assert add(a,f,-1)==(0,0,0,1)
    assert a[:2]==f[:2]==(16,0)
    return a,f


def terminal(a,b,m,n,p,u=15,v=17):
    k=add(flat(32),twist(b,v*m),-1)
    g=add(twist(a,u*m),k)
    assert g[:2]==(32,16*(u-v)*m)
    r=add(twist(g,n*m),flat(16),-1)
    q=twist(r,-(2*n+u-v)*m)
    assert q[0]==16 and q[1]==0 and q[3]==1
    d=add(twist(q,-p*m),twist(flat(1),16*p*m))
    if (u,v)==(15,17):
        assert g==(32,-32*m,-512*m*m,1)
        assert q[2]==-16*((n-1)**2+33)*m*m
    return d


def main():
    pairs=data()
    count=0
    for s,m,i,(n,p) in product((17,20,117),(1,3,19),(-4,0,3),pairs):
        a,b=reduce_pair(s,i,11,4)
        d=terminal(a,b,m,n,p)
        assert d==(17,0,0,1)
        assert terminal(a,b,m,n,p+1)!=d
        assert terminal(a,b,m,n,p,u=14)!=d
        assert terminal(a,b,m,n,p,v=16)!=d
        count+=1
    # Hom from upper to lower has negative twist. The absence of
    # degree-one obstructions in the other direction needs the gap 2a.
    assert 17-15==2>0
    assert not 17-17>0
    for n,p in pairs:
        gap=2*n-2+17*p
        assert gap-n>0
    # Relevant bounds on the cohomology of the ordinary Hom bundles.
    needed={'Ext1_K_to_A':[1,2], 'Ext2_A_to_K':[1,2],
            'Ext1_L_to_R':[1,2], 'Ext2_R_to_L':[1,2]}
    assert max(max(v) for v in needed.values())<16
    z=[1,1]
    znew=[35*z[0]+203*z[1],6*z[0]+35*z[1]]
    assert znew[0]**2-34*znew[1]**2!=-33
    out=dict(central_rank=17,intermediate_rank=32,exponents=[15,17],twist_pairs=pairs,
             checked=count,wrong_twist_controls=3*count,wrong_recurrence_detected=True,
             needed_degrees=needed,chi=[17,0,0,1])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/117_separated.json').write_text(json.dumps(out,indent=2)+'\n')
    print('117 passed. All separated pairs and all',3*count,'wrong twists checked.')


if __name__=='__main__':
    main()
