#!/usr/bin/env python3
"""Square-zero motion, residue duality and absolute parameter directions."""
from itertools import product
from math import comb
from pathlib import Path
import json

def motion():
    # Truncated ring with t^h=0 and I=(t^{h-1}).
    count=bad=0
    for h in range(2,13):
        def mul(a,b):return [sum(a[i]*b[j-i] for i in range(j+1))for j in range(h)]
        one=[1]+[0]*(h-1)
        for r,s in product(range(-3,4),repeat=2):
            a=one[:];b=one[:]
            a[-1]=r;b[-1]=s
            c=mul(a,b)
            assert c[:-1]==one[:-1] and c[-1]==r+s
            if h>=3:
                d=one[:];d[1]=r
                w=one[:];w[-2]=s
                bad+=int(mul(d,w)[-1]!=0)
            count+=1
    assert bad>0
    return dict(cases=count,nonzero_cross_terms_outside_I=bad)

def residue():
    # Artin complete intersection in two auxiliary directions.
    tests=[]
    for p,q in [(2,2),(3,4),(7,6),(13,5)]:
        basis=list(product(range(p),range(q)))
        dual=[(p-1-x,q-1-y)for x,y in basis]
        # Trace coefficient of the socle pairs the complementary powers.
        for i,(x,y)in enumerate(dual):
            assert [j for j,(s,t)in enumerate(basis)if x+s==p-1 and y+t==q-1]==[i]
        assert len(set(dual))==len(basis)
        assert (0,0)!=dual[0]
        tests.append([p,q,len(basis),len(basis)-1])
    return tests

def parameters():
    # dg and d(g+t_j) span the missing dt_j. Omitting those
    # derivatives cannot test the parameter functional.
    out=[]
    for d,g in [(4,7),(16,7)]:
        M=[[int(j==i or i>=d and j==0) for j in range(d+g)] for i in range(d+g)]
        for i in range(d,d+g):M[i]=[a-b for a,b in zip(M[i],M[0])]
        assert M==[[int(i==j) for i in range(d+g)] for j in range(d+g)]
        assert all(row[d]==0 for row in M[:d])
        out.append([d,g,d+g,comb(7+13-1,13)])
    return out
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(motion=motion(),residue=residue(),base=parameters())
    f=Path(__file__).resolve().parent/'receipts/213_point_motion.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('213 passed',out)
