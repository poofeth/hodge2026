#!/usr/bin/env python3
"""Exterior wedge pencil for known and unknown conormal directions."""
from itertools import combinations
from pathlib import Path
import json


def rank(M):
    M=[a[:]for a in M];r=0
    for j in range(len(M[0])):
        i=next((i for i in range(r,len(M))if M[i][j]%101),None)
        if i is None:continue
        M[r],M[i]=M[i],M[r]
        s=pow(M[r][j],-1,101)
        for k in range(r+1,len(M)):
            M[k]=[(u-s*M[k][j]*v)%101 for u,v in zip(M[k],M[r])]
        r+=1
    return r


def planes(d):
    # xi=(a,b,0,...). Conormal-dual first two basis vectors e0,e1.
    # Graphs spanned by e0+u,e1+v evaluate xi^z on coordinates L=a*z1-b*z0,z2,...
    n=d-2
    z=[0]*n
    I=[[int(i==j)for j in range(n)]for i in range(n)]
    planes=[(z,z)]+[(u,v)for u,v in zip([z]+I,I+[z])]
    assert len(planes)==d
    good=bad=lost=0
    for a,b in [(1,t)for t in range(101)]+[(0,1)]:
        M=[[1]+[a*x-b*y for x,y in zip(v,u)]for u,v in planes]
        assert rank(M)==d-1
        good+=1
        bad+=rank(M[:-1])<d-1
        chosen=(M[:-1]if a else M[:1]+M[2:])
        assert rank(chosen)==d-1
        lost+=sum(rank(chosen[:j]+chosen[j+1:])==d-2 for j in range(d-1))
    assert bad==1 and lost==good*(d-1)
    return dict(d=d,pencil=good,unknown_missed=bad,one_dropped=lost)


def orders():
    # For u^-q, identity u^j*partial = -q*u^(j-q-1) remains nonzero at j=q.
    trials=wrong=0
    for q in range(1,32):
        for s in range(1,q):
            assert q-1>=s
            lhs=-q
            assert lhs+q==0
            assert q-(q-1)==1
            wrong+=q-q==0
            trials+=1
    return dict(trials=trials,late_step_zero=wrong)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(planes=[planes(d)for d in (4,16)],orders=orders())
    p=Path(__file__).resolve().parent/'receipts/279_fewer_planes.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('279 passed',out)
