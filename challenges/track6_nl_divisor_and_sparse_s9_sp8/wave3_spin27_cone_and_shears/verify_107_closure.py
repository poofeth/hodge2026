#!/usr/bin/env python3
"""First-order closing blocks and the degree-zero basis changes."""
from collections import Counter
from itertools import combinations, product
from fractions import Fraction as Q
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def partition():
    directions=[]
    for n in [1,2,5]:
        for ix in combinations(range(8),n):
            v=tuple(int(j in ix) for j in range(8))
            directions.append(v)
            if n==2:directions.append(tuple(-x if j==ix[0] else x for j,x in enumerate(v)))
    assert len(directions)==120
    def key(v):
        t=v[2:]
        return max(t,tuple(-x for x in t))
    fan=[x for x in directions if not any(key(x))]
    assert len(fan)==4
    counts=Counter(key(x) for x in directions if any(key(x)))
    # Distinct projected lines yield planes disjoint from the fan.
    for u,v in combinations(counts,2):
        assert any(u[i]*v[j]!=v[i]*u[j] for i,j in combinations(range(6),2))
    return dict(proper_plane_directions=len(fan),quotient_lines=len(counts),
                class_size_histogram=dict(sorted(Counter(counts.values()).items())))


def rank(rows):
    piv={}
    for r in rows:
        a=[Q(t) for t in r]
        for i in range(len(a)):
            if not a[i]:continue
            if i not in piv:
                piv[i]=[x/a[i] for x in a]
                break
            a=[x-a[i]*y for x,y in zip(a,piv[i])]
    return len(piv)


def comm(a,b):
    d=Counter()
    for (u,v),x in a.items():
        for (w,t),y in b.items():
            if v==w:d[u,t]+=x*y
            if t==u:d[w,v]-=x*y
    return {k:v for k,v in d.items() if v}


def equations(n):
    # F has one binary pair per coordinate. The source offset minus
    # terminal offset is I. Each possible closing direction is a singleton.
    pts=list(product([0,1],repeat=n))
    b={(i,j):{(t,s):1 for s in pts for t in pts if all(
                  t[k]-s[k]==j*int(k==i) for k in range(n))}
        for i in range(n) for j in (-1,1)}
    c=[];h={}
    for s in pts:
        for t in pts:
            diff=[1+x-y for x,y in zip(t,s)]
            ix=[k for k,z in enumerate(diff) if z]
            if len(ix)==1:c.append(((ix[0],diff[ix[0]]),{(t,s):1}))
            if not ix:h[t,s]=1
    assert len(h)==1 and len(c)==3*n
    M={}
    for k,(ratio,E) in enumerate(c):
        for lab,T in b.items():
            if lab[0]==ratio[0]:continue
            low,high=sorted((lab,ratio))
            for pair,x in comm(T,E).items():
                r=M.setdefault((low,high,pair),[0]*len(c))
                r[k]+=x if lab==low else -x
    dim=len(c)-rank(M.values())
    g=[comm(b.get(lab,{}),h).get(next(iter(E)),0) for lab,E in c]
    assert any(g)
    assert all(sum(x*y for x,y in zip(row,g))==0 for row in M.values())
    assert dim==1
    # Forget one whole coordinate's interactions. Fake new solutions appear.
    stale=[r for (a,d,pair),r in M.items() if a[0]!=0]
    wrong=len(c)-rank(stale)
    assert wrong>1
    # A closing loop must intertwine every other-coordinate matrix.
    assert all(any(comm(T,h) for (k,s),T in b.items() if k!=i) for i in range(n))
    # A single correction at a genuine rank-one difference fails.
    k=next(i for i,z in enumerate(g) if z)
    fault=sum(bool(r[k]) for r in M.values())
    assert fault>0
    return dict(bits=n,states=len(pts),coefficients=len(c),nonzero_rows=len(M),
                nullity=dim,degree_zero_gauge=g,missing_coordinate_nullity=wrong,
                one_entry_failed_rows=fault)


def main():
    out=dict(factors=partition(),tests=[equations(k) for k in range(3,7)])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/107_closure.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out['factors'],[(r['bits'],r['nullity'],r['missing_coordinate_nullity']) for r in out['tests']])


if __name__=='__main__':main()
