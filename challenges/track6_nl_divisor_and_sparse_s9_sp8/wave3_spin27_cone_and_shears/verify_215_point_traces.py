#!/usr/bin/env python3
"""Check degree cutoffs, Euler p-forms, and residues on a truncated graph."""
from math import prod
from itertools import product
from pathlib import Path
import json

def det(a):
    a=[list(r)for r in a]
    n=len(a)
    prev=1
    for j in range(n-1):
        u=a[j][j]
        assert u!=0
        for i in range(j+1,n):
            for k in range(j+1,n):
                t=u*a[i][k]-a[i][j]*a[j][k]
                assert t%prev==0
                a[i][k]=t//prev
        prev=u
    return a[-1][-1]

def euler():
    out=[]
    for p in (2,3,14):
        for c in (2,3,11):
            vals=[1]+[j*j+1 for j in range(p)]
            dc=[2*(j+1) for j in range(p)]
            a=[[c*vals[i]]+[vals[i]*dc[j]+c*int(i==j+1)for j in range(p)]for i in range(p+1)]
            assert det(a)==c**(p+1)
            a[0][1]=0
            assert det(a)!=c**(p+1)
            out.append([p,c,c**(p+1)])
    return out

def cutoff():
    low=miss=0
    for p,box in [(2,[7,9]),(3,[6,8,4]),(14,[2]*14)]:
        n=prod(box);cnt=0
        for alpha in product(*(range(b)for b in box)):
            powers=[a+1 for a in alpha]
            assert prod(int(x<y) for x,y in zip(alpha,powers))
            N=sum(powers)
            for l in {0,1,max(0,sum(alpha)-1),sum(alpha),sum(alpha)+1}:
                admiss=N-l-(p+1)>=0
                assert admiss==(sum(alpha)>l)
                low+=int(N-l-p>=0 and not admiss)
            miss+=int(any(x==y-1 for x,y in zip(alpha,box)) and sum(alpha)>1)
            cnt+=1
        assert cnt==n
    assert low>0 and miss>0
    return dict(boxes=3,one_degree_too_early=low,missed_final_layer=miss)

def sums():
    # Two graphs z=+/-sqrt(1+x+y^2+t*x) over t^3=0.
    # Compute their moment residues from the square-root recursions.
    box=(6,7,3)
    def add(a,b):
        c=a.copy()
        for u,x in b.items():c[u]=c.get(u,0)+x
        return {u:x for u,x in c.items()if x}
    def mul(a,b):
        c={}
        for (i,j,k),x in a.items():
            for (r,s,t),y in b.items():
                if i+r<6 and j+s<7 and k+t<3:
                    m=(i+r,j+s,k+t);c[m]=c.get(m,0)+x*y
        return {u:x for u,x in c.items()if x}
    one={(0,0,0):1}
    # 1+4u has integral formal square root.
    F=add(one,{(1,0,0):4,(0,2,0):4,(1,0,1):4})
    root=one.copy()
    for m in sorted(product(*map(range,box)),key=sum)[1:]:
        d=F.get(m,0)-mul(root,root).get(m,0)
        assert d%2==0
        if d:root[m]=d//2
    assert mul(root,root)==F
    neg={u:-a for u,a in root.items()}
    def test(z,w):
        u=v=one;bad=[]
        for l in range(11):
            a=add(u,v)
            for (i,j,t),x in a.items():
                if i+j>l:bad.append([l,i,j,t,x])
            u=mul(u,z);v=mul(v,w)
        return sorted(bad)
    assert not test(root,neg)
    bad=test(add(root,{(5,6,2):1}),neg)
    assert bad[0]==[1,5,6,2,1]
    assert all(r[1:4]==[5,6,2] for r in bad)
    return dict(ring_length=prod(box),degrees=11,top_fault=bad[0],faults=len(bad))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(frames=euler(),cutoff=cutoff(),sums=sums())
    f=Path(__file__).resolve().parent/'receipts/215_point_traces.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('215 passed',out)
