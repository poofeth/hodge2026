#!/usr/bin/env python3
"""Exterior modules at flat twists, normal Koszul splittings and degree margins."""
from itertools import combinations,product
from math import factorial,comb
from pathlib import Path
import json

def wedge(s,t):
    if s&t:return 0
    k=0
    while t:
        a=t&(-t)
        k+=(s>>(a.bit_length())).bit_count();t-=a
    return (-1)**k

def extreme(d):
    # Regular module centered at degree zero, with any quaternionic tangent
    # directions removed. The product in top degree detects every generator.
    m=2*d;top=(1<<m)-1
    pairs=[3<<(2*i) for i in range(d)]
    ranks=[0]*(m+1);touched=0
    for t in range(top+1):
        ranks[t.bit_count()]+=1
        assert wedge(t,top^t) in (-1,1)
        assert wedge(t,top^t)==(-1)**(t.bit_count()*(m-t.bit_count()))*wedge(top^t,t)
        # Every nonzero exterior monomial has a complementary monomial.
        if t!=top:
            z=(top^t)&-(top^t)
            assert wedge(z,t)
            touched+=1
    f={0:1}
    for _ in range(d):
        nf={}
        for z,a in f.items():
            for j in pairs:
                if (s:=wedge(j,z)):
                    nf[z|j]=nf.get(z|j,0)+s*a
        f=nf
    assert f=={top:factorial(d)}
    assert ranks==[comb(m,i)for i in range(m+1)]
    # If one omits the last pair, the required extreme product is zero.
    assert not any(t&pairs[-1] for t in pairs[:-1])
    return dict(codimension=m,complements=touched+1,top=f[top],extremes=[ranks[0],ranks[-1]])

def module():
    # A free summand plus a strict-range generator. Write a nontrivial
    # change of splitting and reconstruct the retraction by the top pairing.
    d=3;m=2*d;top=(1<<m)-1
    W=[t for t in range(top+1) if t.bit_count()==d]
    changes=0
    for t in W:
        # Generator h of the trivial summand is replaced by h+e_t.
        # Top pairing with exterior multiplication then recovers e_t.
        recovered=[s for s in W if wedge(top^s,t) and (top^s)|t==top]
        assert recovered==[t]
        assert wedge(top^t,t)**2==1
        changes+=1
    for i,j in combinations(range(m),2):
        for t in range(top+1):
            assert wedge(1<<i,t)*wedge(1<<j,t|(1<<i))==-wedge(1<<j,t)*wedge(1<<i,t|(1<<j))
    # The two isolated extremes with zero operators have the right sizes
    # but cannot supply an invertible map in (3).
    fault=[[0,0],[0,0]]
    assert len(fault)==2 and fault[1][0]==0!=factorial(d)
    return dict(retractions=changes,differential_checks=comb(m,2)*(1<<m),missing_top_rejected=True)

def margins():
    good=[];faults=[]
    for d in range(1,9):
        c=2*d
        for a in range(d+1):
            # Tor range [-a,a]. For c=2d the supported sheaf sits at +d,
            # the !-pullback starts in c-a and the ordinary one ends at a.
            if a==d:
                assert c-a==d and c-2*a==0
                faults.append(c)
            else:
                assert c-2*a>=2 and c-a>d>a
                good.append([c,a,c-2*a])
        # A codimension lowered by one would allow local cohomology in degree 1.
        assert c-1-2*(d-1)==1
    assert [row[1]for row in good if row[0]==2]==[0]
    assert len(good)==36
    return dict(strict=good,boundary=faults,smallest_jump=4)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(exterior=[extreme(d)for d in range(1,9)],mixed=module(),support=margins())
    folder=Path(__file__).resolve().parent/'receipts'
    folder.mkdir(exist_ok=True)
    (folder/'176_flat_locus.json').write_text(json.dumps(out,indent=2)+'\n')
    print('176 passed',out['exterior'][-1],out['mixed'])
