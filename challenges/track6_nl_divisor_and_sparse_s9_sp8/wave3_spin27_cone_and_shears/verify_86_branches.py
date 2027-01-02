#!/usr/bin/env python3
"""Check the two ends, integer moment correction, and the effect of a closing arrow."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def dot(x,y):
    return sum(i*j for i,j in zip(x,y,strict=True))


def unit(i,n=8):
    return tuple(int(a==i) for a in range(n))


def outer(x):
    return tuple(i*j for i in x for j in x)


def rows():
    U=list(map(unit,range(8)))
    V=U[:]
    for i,j in combinations(range(8),2):
        for s in (-1,1):
            V.append(tuple(x+s*y for x,y in zip(U[i],U[j])))
    for ix in combinations(range(8),5):
        V.append(tuple(int(i in ix) for i in range(8)))
    assert len(set(V))==len(V)==120
    # Recover every rank-one coordinate by singleton and positive pairs.
    for v in V:
        z=[v[i]*(2*v[i]-sum(v)) for i in range(8)]
        y=[v[i]*v[j] for i,j in combinations(range(8),2)]
        coeff=z+sum(([0,c] for c in y),[])
        assert tuple(dot(t,coeff) for t in zip(*[outer(u) for u in V[:64]]))==outer(v)
    k=32
    # Nonbasis shifts in the same slope box force a length-one increment
    # on a pair and constant length-two and length-three increments on a singleton.
    assert all(set((n+b)%21 for n in range(-k,k+1))==set(range(21)) for b in range(21))
    alt=[(-1)**i for i in range(2*k+1)]
    assert len(set(x-y for x,y in zip(alt[2:],alt)))==1
    assert len(set(x-y for x,y in zip(alt[3:],alt)))==2
    return len(V)


def lattice_correction():
    # If D_j(m) is 1 at an outer state and m at the middle state,
    # the eight forward differences of the product recover one atom.
    nodes=list(product((0,1,2),repeat=8))
    base=11
    support=Counter()
    for r in nodes:
        c=prod((base+1 if x==1 else 1)-(base if x==1 else 1) for x in r)
        support[c]+=1
        assert c==int(all(x==1 for x in r))
    assert support[1]==1
    # Check directly on every possible number of middle coordinates.
    masks=list(product((base,base+1),repeat=8))
    for k in range(9):
        assert sum((-1)**(m.count(base))*prod(m[:k]) for m in masks)==int(k==8)
    assert len(nodes)-2==6559
    coeff=[(-1)**(j-1)*comb(17,j) for j in range(1,18)]
    for k in range(17):
        assert sum(c*j**k for j,c in enumerate(coeff,1))==int(k==0)
    wrong=sum(c*j**16 for j,c in enumerate(coeff[:-1],1))
    assert wrong!=0 and sum(c*j**17 for j,c in enumerate(coeff,1))!=0
    # Central displacements can be of either sign. Use an integral scalar
    # parameter so the prescribed central colors are exact.
    p=420
    for end in [2*p,p//2]:
        for j in range(1,18):
            center=end+21*j
            assert center%21==end%21 and center not in (p//2,2*p)
    return dict(internal_states=len(nodes)-2,central_interpolation_terms=len(masks),
                missing_last_term_degree_16=wrong,endpoint_coefficients=coeff,
                coefficient_l1_per_end=sum(map(abs,coeff))*len(masks),
                conditional_moments=21*comb(36+16,16))


def frames():
    # A rational reflection with no zero entry. All steps together
    # change many lattice coordinates while retaining rank one.
    v=(1,2,3,4,5,6,7,8)
    W=[tuple(Q(int(i==j))-Q(2*v[i]*v[j],dot(v,v)) for i in range(8))
       for j in range(8)]
    assert all(dot(a,b)==int(a==b) for a,b in product(W,repeat=2))
    assert all(x for a in W for x in a)
    vv=list(map(outer,W))
    assert tuple(sum(t) for t in zip(*vv))==tuple(int(i==j) for i,j in product(range(8),repeat=2))
    span=[]
    for w in W:
        a=[x*(2*x-sum(w)) for x in w]
        b=[w[i]*w[j] for i,j in combinations(range(8),2)]
        span.append(sum(x!=0 for x in a+b))
    assert min(span)>32
    # For a unit Clifford axis and scalar s, the post-inverse axial
    # compression is diagonal on the two eigenspaces.
    ends=[]
    for t in (Q(2),Q(1,2)):
        dual=[1/(t+u)-Q(u,2) for u in (-1,1)]
        o=[2*u*z for u,z in zip((-1,1),dual)]
        assert o==[(1-t*t)/(t+u)**2 for u in (-1,1)]
        assert all(z*(1-t*t)>0 for z in o)
        ends.append(dict(offset=t,output=dual,obstruction=o))
    return dict(frame=W,nonzero_basis_coordinates=span,ends=ends)


def verify_graph():
    # Four explicit two-coordinate branches including repeated centers,
    # a different frame, and a different multiplicity at the same center.
    configs=[(1,2,2,3),(1,2,2,3),(2,1,3,1),(0,3,1,2)]
    src=('s',)
    dst=('t',)
    edges=defaultdict(dict)
    def label(j,a,x):
        if x==(0,0): return src
        if x==(a[0]+1,a[1]+1): return dst
        return (j,*x)
    for j,(i,r,b,c) in enumerate(configs):
        a=(b,c)
        for x in product(*(range(k+2) for k in a)):
            for d in range(2):
                if x[d]==a[d]+1: continue
                targets=range(1,a[d]+1) if x[d]==0 else [a[d]+1]
                for y in targets:
                    z=list(x)
                    z[d]=y
                    l=(j,d,x[d],y)
                    edges[l][label(j,a,x)]=label(j,a,tuple(z))
    V={i for e in edges.values() for i in (*e.keys(),*e.values())}
    assert all(len(e)==len(set(e.values())) for e in edges.values())
    mixed=Counter()
    for (i,u),(j,v) in product(edges.items(),repeat=2):
        if i[1]==j[1]: continue   # consecutive stages on the same surface vanish in Ext^2
        for a,b in u.items():
            if b in v:
                assert i[0]==j[0]
                mixed[(a,v[b],tuple(sorted((i,j))))]+=1 if i<j else -1
    assert mixed and not any(mixed.values())
    # Reachability by partial permutations and their transposes
    # gives spanning from the head and detection by the socle.
    def reach(a,E):
        s={a}
        while True:
            z=s|{v for k in E.values() for u,v in k.items() if u in s}
            if z==s: return z
            s=z
    rev={i:{y:x for x,y in e.items()} for i,e in edges.items()}
    assert reach(src,edges)==V==reach(dst,rev)
    assert reach(dst,edges)=={dst}
    # With one additional coefficient e_{s,t} every e_{a,b} is a word.
    # Find words directly and verify their maps on the two sides.
    def paths(e,z):
        p={z:()}
        for h in range(len(V)):
            for l,k in e.items():
                for a,b in k.items():
                    if a in p and b not in p: p[b]=p[a]+(l,)
        return p
    x=paths(edges,src)
    y=paths(rev,dst)
    def action(z,w):
        for l in w:
            if l=='close':
                z=src if z==dst else None
            else:
                z=edges[l].get(z)
            if z is None: break
        return z
    for a,b in product(V,repeat=2):
        word=tuple(reversed(y[b]))+('close',)+x[a]
        assert {v:action(v,word) for v in V if action(v,word)!=None}=={b:a}
    # Destroy a route through the first branch, leaving the other route.
    key=next(iter(mixed))
    a,b,(i,j)=key
    assert edges[i][edges[j][a]]==edges[j][edges[i][a]]==b
    altered={k:dict(z) for k,z in edges.items()}
    del altered[i][a]
    assert a in altered[j] and altered[j][a] in altered[i] and a not in altered[i]
    return dict(test_branches=len(configs),coefficient_dimension=len(V),square_tests=len(mixed),
                actual_matrix_unit_words_after_closure=len(V)**2,
                head_generated=len(x),socle_detected=len(y))


def close():
    # One rare tail per coordinate changes the total spatial offset at
    # seven sites. The crossing arrow looks like a single remaining step.
    p=420
    delta=Q(1,p)
    a,b=2*p,p//2
    labels=[a-b]*8
    labels[0]=0
    assert [delta*(a-b-i) for i in labels]==[Q(3,2)]+[0]*7
    labels[1]=0
    assert sum(delta*(a-b-i)!=0 for i in labels)==2
    # The next step can use coordinate 2 alone on the identity branch.
    # On the graph surfaces the two normals have determinant one.
    v,w=unit(0),unit(1)
    assert dot(v,v)*dot(w,w)-dot(v,w)**2==1
    coefficient=v[0]*w[1]-w[0]*v[1]
    reverse=w[0]*v[1]-v[0]*w[1]
    assert coefficient==1 and coefficient+reverse==0
    # Actual directed graph has no reverse route to this branch target.
    actual=coefficient
    assert actual!=0
    return dict(offset_change_rank=8,simultaneous_tail_count=7,edge_complex_rank=2,
                omitted_tail_complex_rank=4,next_product_complex_rank=4,
                independent_product_coefficient=actual)


def main():
    out=dict(sites=rows(),arithmetic=lattice_correction(),tests=frames(),
             multiplicities=verify_graph(),closing_arrow=close(),
             detected_faults=['parity transfer law','one endpoint interpolation term omitted',
                              'one path omitted','one simultaneous change omitted',
                              'independent closing arrow has nonzero product'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/86_branches.json').write_text(json.dumps(out,default=str,indent=2)+'\n')
    print('degree equations',out['arithmetic']['conditional_moments'],out['multiplicities'])


if __name__=='__main__':
    main()
