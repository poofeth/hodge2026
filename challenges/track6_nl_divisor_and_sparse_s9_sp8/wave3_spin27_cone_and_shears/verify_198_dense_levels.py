#!/usr/bin/env python3
"""Moving cuts and collisions for arbitrarily many rational auxiliary twists."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import json

def components(items):
    out=[]
    for x,d,b in sorted(items,key=lambda t:t[0]-t[1]):
        l,r=x-d,x+d
        if not out or l>out[-1][1]:out.append([l,r,[]])
        else:out[-1][1]=max(out[-1][1],r)
        out[-1][2].append((x,d,b))
    return out

def levels():
    tests=[]
    for n in [17,51,151,501]:
        # Consecutive intervals of length 1/n^2 on a bounded interval,
        # plus a central near-limiting group with densely spaced auxiliaries.
        eps=F(1,n*n);a=[(F(i,n),eps,0) for i in range(-n,n+1)]
        a.append((F(0),eps,13))
        a.extend((eps*F(i,n),F(0),0) for i in range(-n,n+1))
        a.extend((F(2*i+1,2*n),F(0),0) for i in range(-n,n))
        groups=components(a)
        assert max(r-l for l,r,z in groups)==2*eps
        special=[g for g in groups if sum(t[2] for t in g[-1])]
        assert len(special)==1
        left,right,X=special[0]
        assert left<=0<=right and len(X)==2*n+3
        idx=groups.index(special[0])
        x=(groups[idx-1][1]+left)/2
        y=(groups[idx+1][0]+right)/2
        assert x<0<y and -x==y
        assert not any(u-d<=x<=u+d or u-d<=y<=u+d for u,d,b in a)
        M=[sum(c*u**j for u,d,c in X) for j in range(13)]
        assert M==[13]+[0]*12
        tests.append([n,len(a),len(groups),len(set(t[0] for t in X)),str(right-left)])
    return tests

def dense_fault():
    # Errors tend to zero while touching intervals cover [0,1].
    tests=[]
    for n in [11,24,51,203]:
        c=components([(F(2*i+1,2*n),F(1,2*n),1) for i in range(n)])
        assert len(c)==1 and c[0][:2]==[0,1]
        tests.append([n,len(c),str(c[0][1]-c[0][0])])
    return tests

def cone():
    # For a pair of cuts the middle is obtained by taking two cones.
    # Same-side inclusions that induce equal truncations have zero cone.
    same=both=0
    for m,h,l in product(range(8),repeat=3):
        top=set(range(h));middle=set(range(h,h+m));lower=set(range(m+h,m+h+l))
        p=top|middle|lower
        assert (p-top)-lower==middle
        both+=1
        if m:
            assert top!=top|middle
            same+=1
    return dict(two_sides=both,strict_failures=same)
def surface():
    out=[]
    for y,c in product(range(-6,7),range(0,289)):
        sign=min(48*y+c,-8*y+c,8*y+c,c)>=0
        assert sign==(c>=max(8*y,-48*y))
        if c==0:
            assert sign==(y==0)
            out.append(int(sign))
    assert sum(out)==1
    return out

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(levels=levels(),long_component=dense_fault(),cones=cone(),uncorrected=surface())
    f=Path(__file__).resolve().parent/'receipts/198_dense_levels.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('198 passed',out)
