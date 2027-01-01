#!/usr/bin/env python3
"""Exact period losses of two-plane classes, with the antiholomorphic marking."""
from collections import Counter
from itertools import combinations
from math import gcd
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def action(word):
    v=[]
    for j in range(16):
        y=j;s=1
        for k,c in enumerate(word[::-1]):
            if c in 'JX':y^=1<<k
            if c=='J' and not (j>>k)&1 or c=='Z' and (j>>k)&1:s=-s
        v.append((y,s))
    return v


G=[action(w+'I') for w in ('JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ')]
J=action('IIIJ')


def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]


def act(g,x,bar=False):
    return {g[i][0]:(g[i][1]*a,g[i][1]*(-b if bar else b)) for i,(a,b) in x.items()}


def wedge(a,b,c):
    z={}
    for i,u in a.items():
        for j,v in b.items():
            if i==j:continue
            for k,w in c.items():
                if k in (i,j):continue
                s=(-1)**((i>j)+(i>k)+(j>k))
                x,y=mul(u,mul(v,w))
                t=tuple(sorted([i,j,k]))
                p,q=z.get(t,(0,0));z[t]=p+s*x,q+s*y
    return {k:v for k,v in z.items() if any(v)}


def rank(rows):
    b={}
    for row in rows:
        v=row[:]
        while any(v):
            i=next(j for j,a in enumerate(v) if a)
            if i not in b:
                d=gcd(*v)
                b[i]=[x//d for x in v];break
            w=b[i];v=[w[i]*x-v[i]*y for x,y in zip(v,w)]
    return len(b)


def loss(x,y,bar=True):
    a=act(J,x,bar);b=act(J,y,bar)
    rows=[]
    for p in x,y:
        mats=[wedge(act(g,p),a,b) for g in G]
        for t in sorted(set().union(*mats)):
            re,im=map(list,zip(*(m.get(t,(0,0)) for m in mats)))
            rows.extend([re+[-j for j in im],im+re])
    n=rank(rows)
    assert n%2==0
    return n//2


def clifford():
    for i,g in enumerate(G):
        for a in range(16):
            x={a:(1,0)}
            assert act(g,act(g,x))=={a:(-1,0)}
            assert act(g,act(J,x))==act(J,act(g,x))
            for h in G[:i]:
                assert act(g,act(h,x))==act(h,act(g,{a:(-1,0)}))
    return len(G)


def main():
    n=clifford()
    real=Counter(loss({i:(1,0)},{j:(1,0)}) for i,j in combinations(range(16),2))
    assert min(real)>=5 and sum(real.values())==120
    hit=Counter();wrong=Counter()
    for i,j in combinations(range(8),2):
        for z in (-1,1):
            x={2*i:(1,0),2*j:(0,z)}
            y={2*i+1:(1,0),2*j+1:(0,z)}
            hit[loss(x,y)]+=1
            wrong[loss(x,y,False)]+=1
    assert hit=={4:56} and wrong=={3:56}
    generic=[({0:(1,0),1:(1,1),7:(0,-1)},{3:(1,0),9:(2,1),5:(1,3)}),
             ({0:(1,0),2:(0,1)},{4:(1,0),6:(0,1)}),
             ({0:(1,0),2:(0,1)},{7:(1,0),5:(0,1)}),
             ({0:(1,0),2:(0,1)},{5:(1,0),7:(0,1)})]
    samples=[loss(x,y) for x,y in generic]
    assert min(samples)>=4
    # The rank-two plane leaves rank three in the annihilator.
    # A smooth surface has normal rank two there.
    extra=(5-2)-2
    assert extra==1 and min(hit)>extra
    return dict(periods=n,coordinate_losses={str(k):v for k,v in sorted(real.items())},
                sharp_losses={'4':hit[4]},wrong_without_conjugation={'3':wrong[3]},
                other_samples=samples,excess_rank=extra,minimum_loss=min(hit))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=main()
    p=HERE/'receipts/136_excess.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('136 passed',out)
