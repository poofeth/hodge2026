#!/usr/bin/env python3
"""A positive Gaussian surface list for the primitive class on a fourfold."""
from collections import Counter,defaultdict
from itertools import combinations,product
from math import prod,comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
N=16
PAIRS=list(combinations(range(N),2))
UNITS=(1,-1,1j,-1j)
UNITY=tuple((j,1) for j in range(N))


def signed(word):
    def image(j):
        row,c=j,1
        for k,l in enumerate(reversed(word)):
            bit=(j>>k)&1
            if l in 'JX':
                row^=1<<k
            if (l=='J' and not bit) or (l=='Z' and bit):
                c*=-1
        return row,c
    return tuple(map(image,range(N)))


def compose(x,y):
    return tuple((x[i][0],x[i][1]*c) for i,c in y)


def opp(x):
    return tuple((i,-c) for i,c in x)


def axes():
    gs=[signed(w+'I') for w in ['JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ']]
    eps=signed('IIIJ')
    assert all(compose(a,b)==opp(compose(b,a)) for a,b in combinations(gs,2))
    assert all(compose(g,g)==opp(UNITY) and compose(g,eps)==compose(eps,g) for g in gs)
    return gs,eps


def matrix_z(gs,eps):
    # Recover T(Z) from its four signed bivector eigenspaces.
    t=Counter()
    for k,e in enumerate((48,-8,8,0)):
        for axes0 in combinations(gs,k):
            for col in ('I' if k in (0,3) else 'XJZ'):
                m=compose(signed('III'+col),eps)
                for g in axes0: m=compose(m,g)
                assert compose(m,m)==opp(UNITY)
                b={(i,j):c for j,(i,c) in enumerate(m) if i<j}
                assert len(b)==8
                for i,j in product(b,repeat=2):
                    t[i,j]+=e//8*b[i]*b[j]
    assert sum(z*z for z in t.values())==7680
    return t


def frame(m):
    c=1 if compose(m,m)==UNITY else 1j
    assert (compose(m,m)==UNITY or compose(m,m)==opp(UNITY))
    out=[]
    for j,(i,s) in enumerate(m):
        if i==j: out.append((s,((i,1),)))
        elif i>j:
            for t in (-1,1):
                out.append((t,((j,1),(i,s*t*c))))
    assert len(out)==N and sum(t for t,x in out)==0
    for t,x in out:
        assert {m[i][0]:c*z*m[i][1] for i,z in x}=={i:t*z for i,z in x}
    return out


def rays():
    return [((i,1),) for i in range(N)]+[((i,1),(j,a)) for i,j in PAIRS for a in UNITS]


def wedge(x,y):
    w=Counter()
    for (i,a),(j,b) in product(x,y):
        if i!=j:
            w[min(i,j),max(i,j)]+=a*b*(1 if i<j else -1)
    w=sorted((ij,c) for ij,c in w.items() if c)
    u=w[0][1]
    z=int((u*u.conjugate()).real)
    if len(w)==1:
        return ((w[0][0],1),),z
    assert z==1 and all(c in UNITS for ij,c in w)
    return tuple((ij,c*u.conjugate()) for ij,c in w),1


def add(t,w,k):
    for (i,a),(j,b) in product(w,repeat=2):
        t[i,j]+=k*a*b.conjugate()


def period(t,g):
    # A maps one of the two antiholomorphic tangent slots to a holomorphic one.
    out=Counter()
    for (ij,(a,b)),c in t.items():
        for v,w,sgn in [(a,b,1),(b,a,-1)]:
            r,z=g[v]
            if r in ij: continue
            sign=(-1)**sum(l>r for l in ij)
            out[tuple(sorted((*ij,r))),w]+=c*sgn*z*sign
    return {k:c for k,c in out.items() if c}


def main():
    gs,eps=axes()
    Z=matrix_z(gs,eps)
    P={(x,y):5*Z[x,y]-16*int(x==y) for x,y in product(PAIRS,repeat=2)}
    assert sum(P[x,x] for x in PAIRS)==0 and sum(t*t for t in P.values())==161280
    # In these loops all real and imaginary arithmetic on complex values
    # is Gaussian integral. Even absolute partial sums are below 2^32.
    R=rays()
    assert len(set(R))==496
    counts=Counter()
    o=Counter()
    for x,y in combinations(R,2):
        w,d=wedge(x,y)
        counts[w]+=2*d
        add(o,w,d)
    assert all(o[i,j]==61**2*(i==j) for i,j in P)
    L=2*61**2
    axes0=[(2,signed('III'+x)) for x in 'XJZ']+[(3,g) for g in gs]
    axes0.extend((1,compose(a,b)) for a,b in combinations(gs,2))
    for m,u in axes0:
        E=frame(u)
        for (a,x),(b,y) in combinations(E,2):
            if a!=b: continue
            w,d=wedge(x,y)
            assert w in counts and (10*m*L)%(len(x)*len(y))==0
            counts[w]+=10*m*L*d//(len(x)*len(y))
    assert min(counts.values())>0 and max(counts.values())<2**25
    profile=Counter()
    matrix=Counter()
    for w,d in counts.items():
        add(matrix,w,d)
        profile[len(w)]+=1
    k=225
    assert sum(counts.values())<2**32
    assert all(matrix[i,j]==L*(k*(i==j)-P[i,j]) for i,j in P)
    pair=-sum((P[j,i]*z).real for (i,j),z in matrix.items())
    assert pair==L*161280
    n=sum(matrix[x,x].real for x in PAIRS)
    assert n==L*k*120
    normals=[compose(g,eps) for g in gs]
    assert all(not period(matrix,g) for g in normals)
    bad=matrix.copy()
    # Delete one coordinate surface. A nonzero pairing by itself
    # still does not force this perturbed list to stay Hodge.
    bad[(0,1),(0,1)]-=1
    variation=[len(period(bad,g)) for g in normals]
    assert all(z>0 for z in variation)
    polar={(i,i):1 for i in PAIRS}
    assert all(not period(polar,g) for g in normals) and sum(P[i,j] for i,j in polar)==0
    # A line of sections through every plane pair at once would have
    # to contain the full tangent space at their common origin.
    assert len(R)==N+4*comb(N,2) and len(counts)==120+28*comb(N,3)+48*comb(N,4)
    out=dict(rays=len(R),pairs=comb(len(R),2),directions=len(counts),
             primitive_coordinate_count_histogram=dict(sorted(profile.items())),
             coefficients=dict(scale=L,polar=k),surface_count=sum(counts.values()),
             minimum_weight=min(counts.values()),maximum_weight=max(counts.values()),
             degree_theta2_over_2=int(n),primitive_pairing=int(pair),
             lowering_counts=[len(period(matrix,g)) for g in normals],
             faults=dict(removed_coordinate=variation,pure_polar_pairing=0,common_tangent=N))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/87_surfaces.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':
    main()
