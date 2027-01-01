#!/usr/bin/env python3
"""Recover quadrics from the sixteen A2 labels after dropping two coordinates."""
from collections import Counter
from itertools import combinations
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


def word(s):
    m = [[1]]
    for z in s:
        t = {'I': eye(2), 'X': [[0, 1], [1, 0]], 'Z': [[1, 0], [0, -1]],
             'J': [[0, 1], [-1, 0]]}[z]
        m = [[u*v for u in a for v in b] for a in m for b in t]
    return m


I = eye(8)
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
I4=eye(4)
J=word('JII')
R=word('ZII')
H=word('IIJ')
T0=mm(J,H)
axes=[word(s) for s in ('JXI','JZI','JJJ')]
V=[i for i in VERT if any(abs(x)==8 for x in REFLECTIONS[i])]
G=[times(12,I4)+t for t in T]
p=1009


def rref(rows):
    d={}
    for row in rows:
        v=[x%p for x in row]
        for i,u in sorted(d.items()):
            k=v[i]
            if k:v=[(a-k*b)%p for a,b in zip(v,u)]
        i=next((j for j,x in enumerate(v) if x),None)
        if i is None:continue
        k=pow(v[i],-1,p)
        v=[(x*k)%p for x in v]
        for j,u in list(d.items()):
            k=u[i]
            if k:d[j]=[(a-k*b)%p for a,b in zip(u,v)]
        d[i]=v
    return d


def ker(rows):
    d=rref(rows)
    return [[-d[i][k]%p if i in d else int(i==k) for i in range(len(rows[0]))]
            for k in range(len(rows[0])) if k not in d]


def outer(x,y):
    return [(x[i]*y[j]+x[j]*y[i])%p for i in r8 for j in range(i,8)]


def sections(h,labels):
    e=mm(h,J)
    n=8-len(h)
    spans=[]
    tested=[]
    bad=0
    for i in labels:
        columns=mm(ker(mm(e,G[i])),tr(G[i]))
        k=len(columns)
        assert k==n-4
        tested+=columns
        for a,x in enumerate(columns):
            for y in columns[a:]:
                assert not mm(mm([x],R),tr([y]))[0][0]%p
                bad+=bool(dot(x,y)%p)
                spans.append(outer(x,y))
    return [len(rref(tested)),len(rref(spans)),bad]


def main():
    assert p>2 and all(p%d for d in range(2,32))
    assert len(V)==16 and all(mm(t,t)==times(144,I4) for t in T)
    assert mm(T0,T0)==I and tr(T0)==T0
    assert mm(T0,R)==times(-1,mm(R,T0))
    for i,g in enumerate(G):
        assert mm(mm(tr(g),J),g)==times(0,I4)
        assert mm(mm(tr(g),R),g)==times(0,I4)
        m=mm(mm(tr(g),T0),g)
        if i in V:
            assert inner(m,I4)==0 and times(3,mm(m,m))==times(2*288**2,I4)
        elif inner(T[i],I4)%48==0:
            assert m==times(0,I4)
    # Find independent consecutive steps and verify the two-step connection graph.
    adj=[set()for _ in VERT]
    for i,j in combinations(VERT,2):
        if len(rref(add(T[i],T[j],-1)))==1:
            adj[i].add(j)
            adj[j].add(i)
            assert any(inner(T[k],I4)%48==0 for k in (i,j))
    assert sum(map(len,adj))==288
    count=0
    for i in VERT:
        for j,k in combinations(adj[i],2):
            assert len(rref(add(T[j],T[k],-1)))==2
            count+=1
    graph={i:[j for j in V if j!=i and adj[i]&adj[j]]for i in V}
    seen={V[0]}
    levels=[len(seen)]
    while True:
        more={j for i in seen for j in graph[i]}-seen
        if not more:break
        seen|=more
        levels.append(len(more))
    assert len(seen)==16
    # Complex limiting planes. The prime splits i and avoids the factors 2,3,7.
    root=next(x for x in range(p)if (x*x+1)%p==0)
    l=add(add(times(2,axes[0]),axes[1],3),axes[2],6)
    assert mm(l,l)==times(-49,I)
    tests={}
    for sign in (-1,1):
        h=ker(add(T0,I,-sign)+add(l,I,-7*root))
        assert len(h)==2 and not any(x%p for row in mm(mm(h,J),tr(h)) for x in row)
        tests['complex ' +str(sign)]=h
    # Independent real lines, one in each sign.
    tests['split']=[add(I,T0,1)[0],add(I,T0,-1)[0]]
    answer={}
    for name,h in tests.items():
        assert len(rref(h))==2
        ans=sections(h,V)
        assert ans[:2]==[6,20] and ans[2]>0
        bad=sections(h,V[:6])
        assert bad[1]<20
        answer[name]=dict(section_span=ans[0],symmetric_square_span=ans[1],
                          rejected_identity_form_pairs=ans[2],six_label_rank=bad[1])
    rank=len(rref([outer(x,y)for i in V for x in tr(G[i]) for y in tr(G[i])]))
    assert rank==35
    out=dict(A2_labels=V,two_edge_counts=sorted(Counter(map(len,graph.values())).items()),
        reached_by_layers=levels,two_steps=count,ambient_rank=rank,modulus=p,
        root_minus_one=root,tests=answer)
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/66_sections.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':
    main()
