#!/usr/bin/env python3
"""Real regularity via two independent SU(2) actions and a compressed determinant."""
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


def det(a):
    """Fraction-free elimination with row exchanges."""
    if not a:
        return 1
    m = [list(v) for v in a]
    n = len(a)
    s = d = 1
    for k in range(n-1):
        i = next((i for i in range(k, n) if m[i][k]), None)
        if i is None:
            return 0
        if i != k:
            m[k], m[i] = m[i], m[k]
            s = -s
        h = m[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                q, rem = divmod(m[i][j]*h - m[i][k]*m[k][j], d)
                assert rem == 0
                m[i][j] = q
        d = h
    return s*m[-1][-1]


def word(s):
    m = [[1]]
    for z in s:
        t = {'I': eye(2), 'X': [[0, 1], [1, 0]], 'Z': [[1, 0], [0, -1]],
             'J': [[0, 1], [-1, 0]]}[z]
        m = [[u*v for u in a for v in b] for a in m for b in t]
    return m


I = eye(8)
C = [word(s) for s in ('XII', 'ZII', 'JJI', 'JXJ', 'JZJ')]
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
P,Q5=C[3:5]
RANKS=[8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 16, 9, 9, 9, 9, 9, 9, 9, 9, 9, 16, 9, 16, 9, 9, 16, 9, 16, 9, 16, 9, 9, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8]

I4=eye(4)
O4=times(0,I4)
D=add(add(times(3,word('XI')),word('ZI'),4),word('JJ'),5)
A=add(add(times(3,word('XI')),word('ZI'),4),word('JJ'),-5)
K=word('JX')
order=[2*i+j for j in range(2) for i in range(4)]


def block(a,b,c,d):
    return [x+y for x,y in zip(a,b)]+[x+y for x,y in zip(c,d)]


def minors(s):
    return [det([s[i] for i in J]) for J in combinations(range(8),4)]


B=add(times(4,word('XI')),word('ZI'),-3)
H=word('IJ')
H0=mm(D,H)
L1=block(O4,A,times(-1,A),O4)
L2=block(O4,B,times(-1,B),O4)
L3=block(H0,O4,O4,H0)
J=word('JII')
forms=[word(w) for w in ['ZII','XXI','XZI','XJJ']]


def action(l):
    p=list(combinations(range(8),4))
    where={s:i for i,s in enumerate(p)}
    a=times(0,eye(70))
    for i,s in enumerate(p):
        for m,x in enumerate(s):
            for k in r8:
                if not l[k][x] or k in s:continue
                t=sorted([y for y in s if y!=x]+[k])
                a[where[tuple(t)]][i]+=(-1)**(m+t.index(k))*l[k][x]
    return a


def gram(w):
    v=list(zip(*[minors(times(12,I4)+t) for t in T]))
    return [[sum(r*i*j for r,i,j in zip(w,a,b)) for a in v]for b in v]


def neg(a):
    return times(-1,a)


def involutions(ids):
    if not ids:
        yield {}
        return
    a,*rest=ids
    for b in ids:
        for p in involutions([x for x in rest if x!=b]):
            yield {**p,a:b,b:a}


def compressed(r,vectors):
    rows=[]
    for i,(x,y) in enumerate(vectors):
        for z in (x,y):
            rows.append([z*int(i==j) for j in range(len(vectors))])
    return det(mm(tr(rows),mm(r,rows)))


def main():
    axes=[word(z)for z in ('XI','ZI','JJ')]
    l=[block(O4,c,neg(c),O4) for c in axes]
    chir=word('JIJ')
    mk=gram(RANKS)
    gens=l+[mm(l[i],l[j]) for i,j in combinations(range(3),2)]
    assert all(inner(x,y)==8*int(x==y) for x in gens for y in gens)
    for a in gens:
        assert tr(a)==neg(a) and mm(J,a)==mm(a,J)
        assert mm(chir,a)==mm(a,chir)
        x=mm(action(a),mk)
        assert tr(x)==neg(x)
    # Three independent imaginary quaternion generators on each chirality.
    # The central product records that the two restrictions act independently.
    assert mm(mm(l[0],l[1]),l[2]) in (chir,neg(chir))
    assert mm(chir,chir)==I and sum(chir[i][i] for i in r8)==0
    for s in (-1,1):
        e=add(I,chir,s)
        for i in range(3):
            assert mm(l[i],l[i])==neg(I)
            assert mm(mm(l[i],e),mm(l[i],add(I,chir,-s)))==times(0,I)
            g=mm(l[i],e)
            assert times(8,g)==sum_in_basis(g,gens)
            for j in range(i):
                assert mm(l[i],l[j])==neg(mm(l[j],l[i]))
    top=[det(add(mm(t,A),mm(A,t)))for t in T]
    assert min(abs(x) for x in top)>0
    assert mm(A,A)==times(50,I4) and mm(A,H)==mm(H,A)
    assert inner(A,I4)==inner(A,H)==0
    # Test all 764 symmetric permutation matrices in dimension eight.
    probes=[[(1,2),(1,3),(1,5),(1,7)],[(1,11),(1,13),(1,17),(1,19)]]
    tested=Counter()
    for p in involutions(list(r8)):
        r=[I[p[i]] for i in r8]
        assert tr(r)==r and abs(det(r))==1
        t=next((i for i,v in enumerate(probes) if compressed(r,v)),None)
        assert t is not None
        tested[t]+=1
    assert sum(tested.values())==764
    skew=word('IJ')
    skew=[r+[0]*2 for r in skew]+[[0]*4+r for r in word('J')]
    bad=eye(8)
    for k in (0,1):
        bad[k][k]=0
    values=list(product([(1,0),(0,1),(1,1)],repeat=4))
    assert all(not compressed(skew,v[:3]) and not compressed(bad,v) for v in values)
    # The compressions involve no conjugation. Transposing a complex line
    # to a Hermitian row would give a different polynomial.
    changed=mm(action(block(O4,I4,neg(I4),O4)),mk)
    assert tr(changed)!=neg(changed)
    res=dict(generators=6,infinitesimal_entries=6*70**2,
             chiral_dimensions=[4,4],min_transversality=min(map(abs,top)),
             symmetric_permutations=sum(tested.values()),by_first_probe=sorted(tested.items()),
             rejected=dict(invalid_axis=True,missing_mode_zero_probes=len(values),
                           alternating_odd_mode_zero_probes=len(values)//3))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/65_regular.json').write_text(json.dumps(res,indent=2)+'\n')
    print(res)


def sum_in_basis(g,gens):
    a=times(0,I)
    for v in gens:
        a=add(a,v,inner(g,v))
    return a


if __name__=='__main__':
    main()
