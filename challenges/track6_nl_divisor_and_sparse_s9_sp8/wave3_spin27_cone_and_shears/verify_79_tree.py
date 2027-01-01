#!/usr/bin/env python3
"""Adjoint toggles in Ext, including a repeated root and one shared spectator."""
from collections import defaultdict
from itertools import product
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
RANK=2
SLOTS=5
P=1009


def basis():
    # One root space of dimension two. The other factors are adjoints of
    # two opposite surface lines. The fifth site is attached to the first.
    return [((),(i,)) for i in range(RANK)]+[
        (sites,h) for sites in [(0,),(1,),(2,),(3,),(0,4)]
        for h in product((-1,0,1),repeat=len(sites))]


def system(rows,wrong_axis=False,wrong_sign=False):
    states=basis()
    ix={x:i for i,x in enumerate(states)}
    maps=defaultdict(dict)
    slopes=[]
    for j,(sites,h) in enumerate(states):
        s=[0]*SLOTS
        for l,a in enumerate(sites):
            s[a]=2*h[l]
            # ad(E) sends (F,H,E) to (H,-2E,0), and ad(F) is opposite.
            for step,coef in [(1,{-1:1,0:-2,1:0}),(-1,{-1:0,0:2,1:-1})]:
                if not coef[h[l]]:continue
                q=h[:l]+(h[l]+step,)+h[l+1:]
                i=ix[sites,q]
                sign=-1 if wrong_sign and sites==(0,4) and a==0 and step==1 else 1
                maps[a,step][i,j]=sign*coef[h[l]]
        slopes.append(s)
    for i,v in enumerate(rows):
        for j,x in enumerate(v):
            if x:
                maps[(4 if wrong_axis and i==0 else i),0][ix[(i,),(0,)],j]=x
    for k in (-1,0,1):
        maps[4,0][ix[(0,),(k,)],ix[(0,4),(k,0)]]=1
    return slopes,dict(maps)


def ordinary(a,b):
    c=defaultdict(int)
    for (i,k),x in a.items():
        for (l,j),y in b.items():
            if k==l:c[i,j]+=x*y
    return {k:z for k,z in c.items() if z}


def commutator(a,b):
    u,v=ordinary(a,b),ordinary(b,a)
    return {ij:u.get(ij,0)-v.get(ij,0) for ij in u.keys()|v.keys() if u.get(ij,0)!=v.get(ij,0)}


def square(s,m):
    # x y=F, y x=-F on one surface. Mixed loop products on the same
    # surface vanish in H^2. On separate surfaces use the tensor sign.
    badreturns=badcross=surviving_paths=0
    for i in range(SLOTS):
        ret=commutator(m[i,1],m[i,-1])
        target={(j,j):v[i] for j,v in enumerate(s) if v[i]}
        badreturns+=int(ret!=target)
    for a in m:
        for b in m:
            if a[0]>=b[0]:continue
            badcross+=len(commutator(m[a],m[b]))
            if (a[1]==0) != (b[1]==0):
                surviving_paths+=len(ordinary(m[a],m[b]))+len(ordinary(m[b],m[a]))
    return badreturns,badcross,surviving_paths


def rank(rows):
    h={}
    for row in rows:
        v={i:c%P for i,c in row.items() if c%P}
        while v:
            k=min(v)
            q=v[k]
            if k not in h:
                h[k]={i:c*pow(q,-1,P)%P for i,c in v.items()}
                break
            for i,c in h[k].items():
                x=(v.get(i,0)-q*c)%P
                if x:v[i]=x
                elif i in v:del v[i]
    return len(h)


def dim(s,m):
    # Unknown entries of an endomorphism preserving all slopes.
    pairs={(i,j):k for k,(i,j) in enumerate((i,j) for i,x in enumerate(s)
              for j,y in enumerate(s) if x==y)}
    rows=[]
    for a in m.values():
        eq=defaultdict(lambda:defaultdict(int))
        for (i,j),x in a.items():
            for k in range(len(s)):
                if (k,i) in pairs:eq[k,j][pairs[k,i]]+=x
                if (j,k) in pairs:eq[i,k][pairs[j,k]]-=x
        rows+=list(eq.values())
    return len(pairs),len(pairs)-rank(rows)


def root(r):
    # A twisted intertwiner must turn every row into a multiple of itself.
    v=[[int(i==j) for j in range(r)] for i in range(r)]+[[1]*r]
    p=[]
    for k,row in enumerate(v):
        for j in range(r):
            a={i*r+j:x for i,x in enumerate(row) if x}
            a[r*r+k]=-row[j]
            p.append(a)
    return r*r+len(v)-rank(p),r*r+r-rank(p[:-r])


def main():
    good=[(1,0),(0,1),(1,1),(1,-1)]
    v=system(good)
    n,d=dim(*v)
    check=square(*v)
    assert d==1 and check[:2]==(0,0) and check[2]>0
    u=system([(1,0),(0,1)]*2)
    # The two independent components give matching algebraic lower bounds.
    assert dim(*u)[1]==2
    wrong=square(*system(good,wrong_axis=True))
    assert wrong[1]>0
    neg=square(*system(good,wrong_sign=True))
    assert neg[0]>0 and neg[1]>0
    roots={str(r):root(r) for r in (2,3,4,8,16)}
    assert all(y==(1,int(k)) for k,y in roots.items())
    sink=[i for i,(a,h) in enumerate(basis()) if len(a)==1]
    assert 0<len(sink)<len(basis())
    assert all(i in sink for a in v[1].values() for i,j in a if j in sink)
    assert any(i in sink and j not in sink for a in v[1].values() for i,j in a)
    out=dict(basis_size=len(basis()),sink_dimension=len(sink),
             endomorphism_variables=n,commutant_dim=d,rank_prime=P,
             return_failures=check[0],mixed_failures=check[1],
             mixed_products_with_one_loop=check[2],root_with_and_without_last_row=roots,
             rejected=dict(disconnected_commutant_dim=dim(*u)[1],
                wrong_loop_axis_mixed_entries=wrong[1],
                wrong_adjoint_sign_return_blocks=neg[0],
                wrong_adjoint_sign_mixed_entries=neg[1]))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/79_tree.json').write_text(json.dumps(out,indent=2)+'\n')
    print('commutant',d,'invariant rank',len(sink),'of',len(basis()),'mixed paths',check[2])


if __name__=='__main__':
    main()
