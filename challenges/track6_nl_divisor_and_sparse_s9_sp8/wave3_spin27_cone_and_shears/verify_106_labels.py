#!/usr/bin/env python3
"""Theta commutators and spectral subspaces for competing rank-two decompositions."""
from itertools import product, combinations
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def dot(u,v):return sum(a*b for a,b in zip(u,v))


def frame(p,rows,tags):
    # D=I. For each direction v the other is the line perpendicular to it.
    coords=[tuple(x*pow(dot(u,u),-1,p)%p for x in u) for u in rows]
    vol=[[((t-s)*dot(a,b))%p for b,t in zip(coords,tags)] for a,s in zip(coords,tags)]
    return coords,vol


def planes():
    rows=[]
    for i in range(4):rows.extend([(1,i),(-i,1)])
    p=101
    coords,v=frame(p,rows,range(8))
    for i,j in combinations(range(8),2):
        assert (v[i][j]==0)==(i//2==j//2)
        assert (v[i][j]+v[j][i])%p==0
        assert dot(coords[i],rows[i])%p==1
        assert dot(coords[i],rows[i^1])%p==0
    _,bad=frame(p,rows,[0,1,0,3,4,5,6,7])
    assert bad[0][2]==0 and v[0][2]!=0
    assert p>4*(len(rows)//2-1)**2
    return dict(prime=p,commutator_exponents=v,distinct_cross_pairs=24,
                repeated_tag_fault=bad[0][2])


# Small Schrödinger module in characteristic 11, with primitive fifth root 3.
p=5
q=11
z=3
basis=list(product(range(p),repeat=2))
n=len(basis)


def op(a,t):
    # U e_x = z^(t<a,x>) e_(x+a).
    g=[[0]*n for _ in basis]
    for j,x in enumerate(basis):
        y=tuple((i+k)%p for i,k in zip(a,x))
        g[basis.index(y)][j]=pow(z,(t*dot(a,x))%p,q)
    return g


def mm(a,b):
    c=list(zip(*b))
    return [[dot(r,s)%q for s in c] for r in a]
def mul(k,a):return [[k*v%q for v in r] for r in a]
def add(a,b):return [[(i+j)%q for i,j in zip(r,s)] for r,s in zip(a,b)]


def rank(rows):
    d={}
    for r in rows:
        a=list(r)
        for i in range(len(a)):
            if a[i]==0:continue
            if i not in d:
                k=pow(a[i],-1,q)
                d[i]=[x*k%q for x in a]
                break
            a=[(x-a[i]*y)%q for x,y in zip(a,d[i])]
    return len(d)


def operator_test(labels):
    eye=[[int(x==y) for y in basis] for x in basis]
    coords,vol=frame(p,[(1,0),(0,1),(1,1),(-1,1)],labels)
    assert pow(z,p,q)==1 and z!=1
    U=[op(a,t) for a,t in zip(coords,labels)]
    E=[]
    for u in U:
        pr=mul(0,eye)
        f=eye
        for _ in range(p):
            pr=add(pr,f)
            f=mm(f,u)
        assert f==eye
        e=mul(pow(p,-1,q),pr)
        assert mm(e,e)==e and rank(e)==p
        E.append(e)
    checks=0
    for i,j in combinations(range(4),2):
        assert mm(U[j],U[i])==mul(pow(z,vol[i][j],q),mm(U[i],U[j]))
        if vol[i][j]:
            assert mm(mm(E[i],E[j]),E[i])==mul(pow(p,-1,q),E[i])
            checks+=1
    dims=[rank([c for e in E[k:k+2] for c in zip(*e)]) for k in (0,2)]
    # Stack the columns of the projectors as rows for joint image ranks.
    return dict(operators=4,dimension=n,projector_rank=p,
                commuting_pair_dimensions=dims,polarized_sandwiches=checks,
                total_span=rank([c for e in E for c in zip(*e)]))


def main():
    a=operator_test([0,1,2,3])
    b=operator_test([0]*4)
    assert a['polarized_sandwiches']==4 and a['commuting_pair_dimensions']==[9,9]
    assert a['total_span']==18 and b['total_span']<18
    out=dict(exponents=planes(),independent=a,repeated_translation_directions=b)
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/106_labels.json').write_text(json.dumps(out,indent=2)+'\n')
    print(a,b)


if __name__=='__main__':main()
