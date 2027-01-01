#!/usr/bin/env python3
"""Odd-weight multiplicities and the two tensor tests on compatible one-forms."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from functools import cache
from math import comb, prod
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
N=range(8)
P=1009


def weight_counts():
    def encode(u):
        return sum(a*49**k for k,a in enumerate(u))
    signs=[s for s in product((-1,1),repeat=5)if prod(s)==1]
    rho=(8,6,4,2,0)
    # Each of the two spatial Hodge halves has weight +/-1 in the first slot.
    assert len(signs)==16 and {s[0] for s in signs}=={-1,1}
    weyl=[]
    for r in permutations(rho):
        sign=(-1)**sum(i>j for i,j in combinations(r,2))
        for eps in signs:
            weyl.append((encode(rho)-encode([a*b for a,b in zip(r,eps)]),sign))
    assert len(set(z for z,_ in weyl))==1920
    weights=[Counter()for _ in range(8)]
    weights[0][0]=1
    for s in signs*2:
        v=encode(s)
        for j in range(6,-1,-1):
            for u,n in weights[j].items():
                weights[j+1][u+v]+=n
    multiplicities=[]
    for k in range(1,8,2):
        w=weights[k]
        assert sum(w.values())==comb(32,k)
        row=[]
        for e in [1,-1]:
            top=encode([1]*4+[e])
            row.append([sum(n*w.get(top+z,0)for z,n in weyl),w.get(top,0)])
        assert [v[0]for v in row]==([2,0]if k%4==1 else [0,2])
        multiplicities.append([k,*row])
    assert multiplicities[-1][2][1]>2
    return multiplicities


def word(s):
    m=[[1]]
    for z in s:
        t={'I':[[1,0],[0,1]],'X':[[0,1],[1,0]],'J':[[0,1],[-1,0]],'Z':[[1,0],[0,-1]]}[z]
        m=[[a*b for a in x for b in y]for x in m for y in t]
    return m


def rank(rows):
    d={}
    for x in rows:
        b={i:z%P for i,z in enumerate(x)if z%P}
        while b:
            k=min(b)
            if k not in d:
                inv=pow(b[k],-1,P)
                d[k]={i:inv*z%P for i,z in b.items()}
                break
            t=b[k]
            for i,z in d[k].items():
                v=(b.get(i,0)-t*z)%P
                if v:b[i]=v
                else:b.pop(i,None)
    return len(d)


axes=[''.join(u)for u in product("IXJZ",repeat=3)if u.count("J")%2==0]
high=['III','XII','ZII','JJI','JXJ','JZJ']
law=[(word(w),3 if w in high else 1) for w in axes]
sym=list(combinations_with_replacement(N,2))
alt=list(combinations(N,2))


@cache
def cov(i,j,k,l):
    return sum(w*a[i][j]*a[k][l]for a,w in law)


def wick(i,j,k,l,a,b,c,d):
    return (cov(i,j,k,l)*cov(a,b,c,d)+cov(i,j,a,b)*cov(k,l,c,d)
           +cov(i,j,c,d)*cov(k,l,a,b))


def test1():
    # Contract the free Gaussian in (A P^t-U B^t)G with one other entry.
    columns=list(product(N,repeat=2))
    def equations():
        for i,j in sym:
            for a,b in alt:
                x=[(a==k)*cov(i,j,l,b)-(b==k)*cov(i,j,l,a) for k,l in columns]
                assert not sum(x[9*k] for k in N)
                yield x
    n=rank(equations())
    assert n==63
    return n


def test2():
    # Every equation uses one second minor in the other elliptic group.
    # Keep the actual integer Wick signs. The full column rank needs only a subset.
    def equations(diagonal):
        for i,j in alt:
            for k,l in ([(i,j)] if diagonal else alt):
                v=cov(i,k,j,l)-cov(i,l,j,k)
                for a,b in alt:
                    part=[v*int((a,b)==q) for q in alt]
                    for m,n in alt:
                        part.append(wick(i,k,j,l,a,m,b,n)-wick(i,l,j,k,a,m,b,n)
                                    -wick(i,k,j,l,a,n,b,m)+wick(i,l,j,k,a,n,b,m))
                    yield part
    n=rank(equations(True))
    if n<56:n=rank(equations(False))
    assert n==56
    return n


def wedge(a,b):
    return [a[i]*b[j]-a[j]*b[i] for i,j in alt]


def control():
    # The first test alone admits a four-column identity. The second rejects it.
    e=word("III")
    a,b=e[:4],e[4:]
    p,u=a,[[-z for z in row] for row in b]
    M=[[sum(x[i]*y[j]-z[i]*t[j]for x,y,z,t in zip(a,p,u,b))for j in N]for i in N]
    assert M==e
    skew=[sum(v)for v in zip(*(wedge(x,y) for x,y in zip(a,u)))]
    assert sum(x*x for x in skew)==4
    # Two opposite four-column blocks sum to the genuine eight-coordinate relation.
    opposite=[sum(v)for v in zip(*(wedge(x,y)for x,y in zip(b,[[-z for z in r]for r in a])))]
    assert all(x+y == 0 for x,y in zip(skew,opposite))
    # Full dimension eight allows the canonical identity with u=0, p=a=I, b=0.
    assert all(sum(e[h][i]*e[h][j]for h in N)==int(i==j)for i,j in product(N,repeat=2))
    return sum(x*x for x in skew)


def main():
    n=rank([[cov(i,j,k,l)for k,l in sym] for i,j in sym])
    assert n==36
    means=[cov(0,0,j,j)-cov(0,j,0,j)for j in (1,4)]
    assert means==[0,-6]
    out=dict(second_minor_means_01_04=means,weyl_plus_minus_and_weight_counts=weight_counts(),common_kernel_sizes=[16]*4,
             prime=P,covariance_rank=n,one_extra_rank=test1(),two_extra_rank=test2(),
             smallest_possible_columns=8,
             rejected=dict(weight_count_in_place_of_multiplicity=True,
                         four_column_identity_skew_norm_squared=control()))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/75_odd.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':
    main()
