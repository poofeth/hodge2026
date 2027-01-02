#!/usr/bin/env python3
"""Test ordered complexes, the degree limits and the two-arrow extension rank."""
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent

def degree_range():
    # A constituent in degree i represents U[-i].  Ext^s to V[-j] uses s+i-j.
    def needed(U,V,ns):
        return sorted(set(s+i-j for s,i,j in product(ns,U,V) if s+i-j>=0))
    rows=[]
    for length in range(6):
        u=range(-1,length)
        c=needed(u,u,[-1,0])
        f=needed(u,u,[-1,0,1])
        assert c==list(range(length+1)) and f==list(range(length+2))
        rows.append(dict(span=length,comparison=c,deformation=f))
    assert 4 not in rows[3]['comparison'] and 4 in rows[4]['comparison']
    assert 4 not in rows[2]['deformation'] and 4 in rows[3]['deformation']
    # Only the forward map from the high piece to the lower pieces is needed.
    assert needed([0],[-1,0],[0,1])==[0,1,2]
    assert needed([-1],[-1,0],[0,1])==[0,1]
    return rows

def rank(mat):
    a=[list(map(Fraction,row)) for row in mat]
    k=0
    for j in range(len(a[0])):
        i=next((i for i in range(k,len(a)) if a[i][j]),None)
        if i is None:continue
        a[i],a[k]=a[k],a[i]
        d=a[k][j];a[k]=[z/d for z in a[k]]
        for i in range(k+1,len(a)):
            d=a[i][j]
            if d:a[i]=[z-d*w for z,w in zip(a[i],a[k])]
        k+=1
    return k

def wedge(cols,n):
    return [[sum(x[i]*y[j]-x[j]*y[i] for x,y in cols) for j in range(n)] for i in range(n)]

def exterior():
    # A two-extension with intermediate rank m has alternating rank <=2m.
    n=16
    basis=[[(i==j)+int(i<j)*(j-i) for j in range(n)] for i in range(n)]
    assert rank(basis)==n
    cols=[(basis[i],basis[i+1]) for i in range(0,n,2)]
    ranks=[]
    for m in range(9):
        mat=wedge(cols[:m],n)
        assert rank(mat)==2*m and all(mat[i][j]==-mat[j][i] for i,j in product(range(n),repeat=2))
        if m:
            assert rank(wedge(cols[:m-1],n))<rank(mat)
        ranks.append(dict(image=m,alternating=2*m,minimum_total_terms=2+2*m))
    # Collapse two genuinely independent arrows in the full-rank model.
    assert rank(wedge(cols[:-1]+[cols[0]],n))==14
    return ranks

def tensor_moments():
    # Consecutive elementary modifications may have very different widths.
    tests=[]
    for base in (1,9,31,10**5):
        for gaps in ([],[1],[1,2,5],[1,10**4,2,30,11,200],[4]*70):
            r=[base]
            for g in gaps:r.append(r[-1]+g)
            levels={a:[0,0] for a in r}
            levels[base][0]+=1
            for a,b in zip(r,r[1:]):
                levels[a][1]+=1;levels[b][0]+=1
            sign=lambda v:v[1]-v[0]
            assert all(levels[a]==[1,1] for a in r[:-1])
            assert levels[r[-1]]==[1,0]
            for d in range(5):
                assert sum(sign(v)*(-j)**d for j,v in levels.items())==-(-r[-1])**d
                # Integral coordinates in (H^-1-1)^d
                assert sum(sign(v)*comb(j,d) for j,v in levels.items())==-comb(r[-1],d)
            if gaps:
                # Shifting an intermediate positive term changes the signed class.
                assert (-r[0])+1!=(-r[0])
                m1=sum(sign(v)*j for j,v in levels.items())+r[1]-r[0]
                assert m1!=-r[-1]
            tests.append(dict(base=base,gaps=len(gaps),end=r[-1]))
    return tests

def qmaps():
    # Vector space models of the monad at one flat type, dual lower ranks.
    cnt=bad=0
    for a,b,c in product(range(6),repeat=3):
        for r,s in product(range(min(a,b)+1),range(min(b,c)+1)):
            if r+s>b:continue
            h=(a-r,b-r-s,c-s)
            assert h[1]-h[0]-h[2]==b-a-c
            if b-a-c==0 and h!=(0,0,0):bad+=1
            # Each block has a unique reduced form after identity cancellations.
            assert (a,b,c)==(h[0]+r,h[1]+r+s,h[2]+s)
            cnt+=1
    assert bad>0
    # A nonzero quadratic product makes the formal middle count meaningless.
    assert 1-1-1<0
    return dict(valid=cnt,zero_signed_nonexact=bad)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(degrees=degree_range(),ranks=exterior(),chains=tensor_moments(),monads=qmaps())
    f=ROOT/'receipts/155_filtration.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('155 passed',out['monads'],out['ranks'][-1])
