#!/usr/bin/env python3
"""One-form transport and its exact rank obstruction on sums of site contributions."""
from collections import Counter
from itertools import combinations_with_replacement, product
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
N=range(8)
PAIRS=list(combinations_with_replacement(N,2))
A=list(product(PAIRS,N))
POS={h:i for i,h in enumerate(A)}
P=1009


def word(s):
    b=[[1]]
    for a in s:
        t=dict(I=[[1,0],[0,1]],X=[[0,1],[1,0]],J=[[0,1],[-1,0]],Z=[[1,0],[0,-1]])[a]
        b=[[x*y for x in u for y in v] for u in b for v in t]
    return b


C=[word(s)for s in ("XII","ZII","JJI","JXJ","JZJ")]
Q=C[-1]
W=[word("".join(s)) for s in product("IXJZ",repeat=3) if s.count("J")%2==0]
I=word("III")

def rank(a,p=P):
    piv={}
    for r in a:
        b={i:x%p for i,x in r.items() if x%p}
        while b:
            j=min(b)
            if j not in piv:
                z=pow(b[j],-1,p)
                piv[j]={k:v*z%p for k,v in b.items()}
                break
            z=b[j]
            for k,v in piv[j].items():
                y=(b.get(k,0)-z*v)%p
                if y:b[k]=y
                elif k in b:del b[k]
    return len(piv)


def row(c,i,j,k):
    # (C T+T C)_{ij,k}-(C T+T C)_{ik,j}
    a=Counter()
    for u,v,z in [(j,k,1),(k,j,-1)]:
        for t in N:
            if c[i][t]:a[POS[tuple(sorted((u,t))),v]]+=z*c[i][t]
            if c[t][u]:a[POS[tuple(sorted((t,i))),v]]+=z*c[t][u]
    return {k:x for k,x in a.items() if x}


def rows(c):
    return [r for i in N for j,k in PAIRS if j<k and (r:=row(c,i,j,k))]


def null(r,a):
    return all(not sum(x[j]*v for j,v in d.items())for d in r for x in a)


def sparse(a):
    return [{j:v for j,v in enumerate(x) if v} for x in a]


def solutions(special=3):
    mul=[special if w in [I]+C else 1 for w in W]
    return [[sum(t*w[i][j]*w[k][h]for t,w in zip(mul,W)) for (i,j),k in A] for h in N]


def main():
    assert len(W)==len(PAIRS)==36
    assert all(sum(x*y for v,w in zip(a,b)for x,y in zip(v,w))==8*(a==b) for a in W for b in W)
    eq=[rows(c) for c in C]
    r4=sum(eq[:4],[])
    r5=r4+eq[-1]
    trans=solutions()
    extra=[[Q[i][j]*int(k==u) for (i,j),k in A]for u in N]
    assert null(r4,trans+extra) and null(r5,trans)
    assert not null(r5,extra) and not null(r5,solutions(2))
    assert rank(sparse(trans+extra))==16 and rank(sparse(trans))==8
    ranks=[rank(sum(eq[:k],[]))for k in range(1,6)]
    assert ranks==[120,200,248,272,280]
    # Fixing a coordinate hyperplane in the vector slot.
    # The proof handles every real or complex hyperplane by the rank-two argument.
    ker=[]
    for h in N:
        vanish=[{i:1}for i,(p,k)in enumerate(A)if k==h]
        ker.append([288-rank(r+vanish)for r in (r4,r5)])
    assert ker==[[7,0]]*8
    # Wrong analysis with a free Q term after the fifth axis.
    assert all(not null(r5,[x])for x in extra)
    assert all(sum(Q[i][k]*Q[k][j] for k in N)==int(i==j)for i in N for j in N)
    # Rank-one total change on the same line can have a split across sites.
    # An off-line cancellation in a difference need not respect the compatibility test.
    good=[[[2,0],[0,0]],[[-1,0],[0,0]]]
    bad=[[[1,0],[0,1]],[[0,0],[0,-1]]]
    def valid(parts):
        total=[[sum(t[i][j]for t in parts)for j in range(2)]for i in range(2)]
        assert total==[[1,0],[0,0]]
        return all(not any(t[1]) for t in parts)
    assert valid(good) and not valid(bad)
    out=dict(unknowns=len(A),prime=P,nonzero_rows=[len(r)for r in eq],
        ranks=ranks,nullities=[288-r for r in ranks],
        coordinate_hyperplane_nullities_4_5=ker,
        translation_directions=8,extra_matrix="JZJ",overlapping_step=True,
        rejected=dict(wrong_covariance=True,free_term_after_five=True,off_axis_step=True))
    (ROOT/"receipts").mkdir(exist_ok=True)
    (ROOT/"receipts/73_linear.json").write_text(json.dumps(out,indent=2)+"\n")
    print(out)


if __name__=="__main__":
    main()
