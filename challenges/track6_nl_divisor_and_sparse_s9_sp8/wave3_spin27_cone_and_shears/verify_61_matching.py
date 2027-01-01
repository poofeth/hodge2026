#!/usr/bin/env python3
"""Eliminate every possible hidden correction supported on a matching."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
r8 = range(8)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def add(a, b, k=1):
    return [[x + k*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def times(c, a):
    return [[c*x for x in row] for row in a]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def inner(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))


def mm(a, b):
    col = list(zip(*b))
    return [[dot(u, v) for v in col] for u in a]


def tr(a):
    return [list(v) for v in zip(*a)]


REFLECTIONS = [
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12],
    [12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [6, 6, 6, 6, 6, 6, -6, -6, 6, -6, 6, -6, 6, -6, -6, 6],
    [6, 6, 6, -6, 6, 6, -6, 6, 6, -6, 6, 6, -6, 6, 6, 6],
    [6, 6, -6, 6, 6, 6, 6, -6, -6, 6, 6, 6, 6, -6, 6, 6],
    [6, 6, -6, -6, 6, 6, 6, 6, -6, 6, 6, -6, -6, 6, -6, 6],
    [-12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [6, -6, 6, 6, -6, 6, 6, 6, 6, 6, 6, -6, 6, 6, -6, 6],
    [6, -6, 6, -6, -6, 6, 6, -6, 6, 6, 6, 6, -6, -6, 6, 6],
    [6, -6, -6, 6, -6, 6, -6, 6, -6, -6, 6, 6, 6, 6, 6, 6],
    [6, -6, -6, -6, -6, 6, -6, -6, -6, -6, 6, -6, -6, -6, -6, 6],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [-12, 0, 0, 0, 0, 4, -8, -8, 0, -8, 4, -8, 0, -8, -8, 4],
    [-12, 0, 0, 0, 0, 4, 8, 8, 0, 8, 4, -8, 0, 8, -8, 4],
    [4, 0, -8, -8, 0, -12, 0, 0, -8, 0, 4, -8, -8, 0, -8, 4],
    [4, 0, 8, 8, 0, -12, 0, 0, 8, 0, 4, -8, 8, 0, -8, 4],
    [-12, 0, 0, 0, 0, 4, -8, 8, 0, -8, 4, 8, 0, 8, 8, 4],
    [-12, 0, 0, 0, 0, 4, 8, -8, 0, 8, 4, 8, 0, -8, 8, 4],
    [4, 0, -8, 8, 0, -12, 0, 0, -8, 0, 4, 8, 8, 0, 8, 4],
    [4, 0, 8, -8, 0, -12, 0, 0, 8, 0, 4, 8, -8, 0, 8, 4],
    [4, -8, -8, 0, -8, 4, -8, 0, -8, -8, 4, 0, 0, 0, 0, -12],
    [0, 0, 0, 12, 0, 0, -12, 0, 0, -12, 0, 0, 12, 0, 0, 0],
    [4, 8, 8, 0, 8, 4, -8, 0, 8, -8, 4, 0, 0, 0, 0, -12],
    [0, 0, -12, 0, 0, 0, 0, -12, -12, 0, 0, 0, 0, -12, 0, 0],
    [4, -8, 0, -8, -8, 4, 0, -8, 0, 0, -12, 0, -8, -8, 0, 4],
    [4, 8, 0, 8, 8, 4, 0, -8, 0, 0, -12, 0, 8, -8, 0, 4],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [4, -8, 0, 8, -8, 4, 0, 8, 0, 0, -12, 0, 8, 8, 0, 4],
    [0, 0, 12, 0, 0, 0, 0, 12, 12, 0, 0, 0, 0, 12, 0, 0],
    [4, 8, 0, -8, 8, 4, 0, 8, 0, 0, -12, 0, -8, 8, 0, 4],
    [0, 0, 0, -12, 0, 0, 12, 0, 0, 12, 0, 0, -12, 0, 0, 0],
    [4, -8, 8, 0, -8, 4, 8, 0, 8, 8, 4, 0, 0, 0, 0, -12],
    [4, 8, -8, 0, 8, 4, 8, 0, -8, 8, 4, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 0, 12, 0, 0, 12, 0],
    [-12, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0, 0, -12, 0, 0],
    [-12, 0, 0, 0, 0, 0, 0, 12, 0, 0, -12, 0, 0, 12, 0, 0],
    [-12, 0, 0, 0, 0, 0, 12, 0, 0, 12, 0, 0, 0, 0, 0, -12],
    [0, -12, 0, 0, -12, 0, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [0, 0, -12, 0, 0, -12, 0, 0, -12, 0, 0, 0, 0, 0, 0, -12],
    [0, 0, 0, -12, 0, -12, 0, 0, 0, 0, -12, 0, -12, 0, 0, 0],
    [0, 0, 0, 12, 0, -12, 0, 0, 0, 0, -12, 0, 12, 0, 0, 0],
    [0, 0, 12, 0, 0, -12, 0, 0, 12, 0, 0, 0, 0, 0, 0, -12],
    [0, 12, 0, 0, 12, 0, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
]
T = [[r[j:j+4] for j in range(0,16,4)] for r in REFLECTIONS]
VERT = range(48)
LEVEL = [2+sum(a[i][i] for i in range(4))//24 for a in T]
IU = [add(times(12,eye(4)),a) for a in T]
IC = [add(times(12,eye(4)),a,-1) for a in T]
GRAM = [1 if v==0 else 2 if v==1 else 4 if v>=3 else
        3 if any(abs(x)==8 for x in REFLECTIONS[i]) else 4 for i,v in enumerate(LEVEL)]
BASIS = [[0,1]]+[[k+1] for k in range(1,47)]+[[48,49]]
WHO = {v:i for i,L in enumerate(BASIS) for v in L}
EDGES = {(i,j) for i,j in product(VERT,repeat=2)
         if LEVEL[i]+1==LEVEL[j] and mm(IU[i],IU[j])==times(24,IU[i])}


N={i:{v for v in VERT if (i,v) in EDGES or (v,i) in EDGES}for i in VERT}
end={0,47}
middle=set(VERT)-end


def eliminate(adj):
    und={tuple(sorted((i,j)))for i in adj for j in adj[i]}
    active=und.copy()
    mismatch={(i,j)for i,j in active if i not in end and j not in end and
              len(adj[i])!=len(adj[j])}
    active-=mismatch
    witness=[]
    rounds=[]
    while True:
        rem={}
        for a,b in sorted(active):
            for u,v in ((a,b),(b,a)):
                if v in end:continue
                for w in sorted(adj[v]-{u}):
                    if not any(tuple(sorted((z,w))) in active for z in adj[u]-{v}):
                        rem[a,b]=(u,v,w)
                        break
        if not rem:break
        rounds.append(len(rem))
        witness.append(list(rem.values()))
        active-=rem.keys()
    return sorted(mismatch),rounds,witness,sorted(active)


def paths():
    # Products through different endpoints have two independent quotients.
    num=0
    for i in VERT:
        for j,k in combinations(sorted(N[i]),2):
            a=add(T[i],T[j],-1)
            b=add(T[i],T[k],-1)
            p=next(s for s in a if any(s))
            q=next(s for s in b if any(s))
            assert dot(p,p)*dot(q,q)>dot(p,q)**2
            num+=1
    return num


def main():
    a,z,w,left=eliminate(N)
    counts=Counter((LEVEL[i],len(N[i]))for i in VERT)
    assert len(a)==24 and z==[120] and not left
    assert Counter(len(N[i]) for i in VERT)=={12:2,6:40,4:6}
    for i in VERT:
        if LEVEL[i]in (1,3):
            assert sum(len(N[j])==4 for j in N[i])==1
    # The argument correctly leaves an ordinary Cartesian square undecided.
    square={i:{2+((i-2)^1),2+((i-2)^2)}for i in range(2,6)}
    assert len(eliminate(square)[3])==4
    # Copy a neighbor direction. The independent-step check must fail.
    i,j=sorted(N[1])[:2]
    saved=T[j]
    T[j]=T[i]
    try:
        paths()
    except (AssertionError,StopIteration):
        detected=True
    else:
        detected=False
    T[j]=saved
    assert detected
    out=dict(edges=len(EDGES),classes=[[k,d,v]for (k,d),v in sorted(counts.items())],
             two_step_pairs=paths(),first_pass=a,second_pass_examples=w[0][:8],
             eliminated=[len(a)]+z,remaining=left,
             controls={'Cartesian square survives':4,'duplicate step rejected':detected})
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/61_matching.json').write_text(json.dumps(out,indent=2)+'\n')
    print(counts,len(a),z,len(left),out['two_step_pairs'])


if __name__=='__main__':
    main()
