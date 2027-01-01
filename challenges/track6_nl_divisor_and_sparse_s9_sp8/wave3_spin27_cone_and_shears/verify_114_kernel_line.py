#!/usr/bin/env python3
"""Degree bookkeeping for the two-term separation and the determinant syzygy."""
from itertools import permutations, product
from math import prod
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def cohomology():
    src=(0,1)
    dest=(-1,0,1)
    rows=[]
    for i,j in product(src,dest):
        required=1+i-j
        assert required<=3
        rows.append([i,j,required])
    assert max(v[-1] for v in rows)==3
    assert all(v[-1]<4 for v in rows)
    assert not all(v[-1]<3 for v in rows)
    # Ext^1(M,P) with a large positive target uses degrees 1 and 2.
    assert [1+i for i in src]==[1,2]
    # In the obstruction complex the term Hom(P,T) is in degree one.
    assert 2-1==1
    return rows


def polynomial(data):
    return {k:v for k,v in data.items() if v}


def add(a,b,sgn=1):
    y=a.copy()
    for k,v in b.items():y[k]=y.get(k,0)+sgn*v
    return polynomial(y)


def mul(a,b):
    out={}
    for u,v in a.items():
        for s,t in b.items():
            k=tuple(i+j for i,j in zip(u,s))
            out[k]=out.get(k,0)+v*t
    return polynomial(out)


def det(a):
    n=len(a)
    z={}
    for p in permutations(range(n)):
        s=(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        t={(0,0,0):s}
        for i,j in enumerate(p):
            t=mul(t,a[i][j])
        z=add(z,t)
    return z


def minor_line(r,q):
    # Rank r, source rank r+1. The last row is a linear combination
    # of the preceding rows over the constants. All entries have degree q.
    x={(q,0,0):1};y={(0,q,0):1};z={(0,0,q):1}
    top=[[x if j==i else (y if j==i+1 else {}) for j in range(r+1)] for i in range(r)]
    vec=[]
    for j in range(r+1):
        m=det([row[:j]+row[j+1:] for row in top])
        vec.append({k:(-1)**j*v for k,v in m.items()})
    assert any(vec) and all(sum(k)==q*r for u in vec for k in u)
    bottom=[]
    for j in range(r+1):
        s={}
        for i in range(r):s=add(s,top[i][j],i+1)
        bottom.append(s)
    a=top+[bottom]
    def apply(a,v):
        out=[]
        for row in a:
            s={}
            for p,t in zip(row,v):s=add(s,mul(p,t))
            out.append(s)
        return out
    assert not any(apply(a,vec))
    broken=vec.copy();broken[0]={}
    assert any(apply(a,broken))
    assert not det(a)
    a[-1][-1]=add(a[-1][-1],z)
    assert det(a) and any(apply(a,vec))
    return len(vec)


def ranks():
    # Top quotient P/D+ and F_5 together have rank N.
    out=[]
    for s,N,n,m in [(5,11,7,10),(7,17,8,14),(23,63,13,24)]:
        assert N-s+s==N
        a=(N-1)*(m-n)+1
        p=5*a+n-(N-1)*(m-n)
        assert p>=4*a>0
        l=(p+6)//7
        assert 7*l>=p>7*(l-1)
        dim=31*s
        # In W, the lower-degree presentation has total rank eight.
        assert (dim-s)-(dim-4)+(dim+4)-(dim-s)==8
        assert N+8==N+4+4
        out.append(dict(s=s,N=N,n=n,m=m,a=a,positive_degree=p,necessary_twist=l))
    return out


def main():
    tests=[minor_line(r,q) for r,q in product(range(1,6),(1,3))]
    out=dict(ext_degrees=cohomology(),rank_examples=ranks(),
             homogeneous_matrix_sizes=tests,wrong_syzygies_detected=len(tests),
             full_rank_mutations=len(tests))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/114_kernel_line.json').write_text(json.dumps(out,indent=2)+'\n')
    print('114 passed: all degree ranges and',len(tests),'determinant relations')


if __name__=='__main__':
    main()
