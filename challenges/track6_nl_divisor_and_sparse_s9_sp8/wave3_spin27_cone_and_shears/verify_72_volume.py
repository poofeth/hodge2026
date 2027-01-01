#!/usr/bin/env python3
"""Hamiltonian volume, real irreducibility and three-site adjacency."""
from collections import Counter
from itertools import combinations, permutations, product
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
def block(a,b,c,d):
    return [u+v for u,v in zip(a,b)]+[u+v for u,v in zip(c,d)]


def zero(a):
    return all(not any(v) for v in a)


def neg(a):
    return times(-1,a)


def ham(a):
    h=mm(word('JII'),a)
    return tr(h)==h


def mult(*args):
    a=args[0]
    for b in args[1:]:
        a=mm(a,b)
    return a


def alternate(a):
    b=times(0,I)
    for p in permutations(range(5)):
        inv=sum(x>y for i,x in enumerate(p) for y in p[i+1:])
        b=add(b,mult(*(a[i] for i in p)),(-1)**inv)
    return b


def volume():
    a,b,c,d,e=C
    for i,x in enumerate(C):
        assert x==tr(x) and mm(x,x)==I
        for y in C[:i]:
            assert mm(x,y)==neg(mm(y,x))
    q=mm(b,c)
    r=mm(b,d)
    for t in [q,r,mm(q,r)]:
        assert tr(t)==neg(t) and mm(t,t)==neg(I) and mm(t,a)==mm(a,t)
    assert mm(q,r)==neg(mm(r,q))
    assert sum(a[i][i] for i in r8)==0
    top=mult(*C)
    assert top in (I,neg(I)) and alternate(C)==times(120,top)
    h=[mm(word('JII'),add(w,tr(w))) for w in (
        [[(3*i+7*j+5*t+i*j*(1+t)+t*t*j*j)%23-11 for j in r8] for i in r8]
        for t in range(5))]
    assert all(map(ham,h))
    v=alternate(h)
    assert not zero(v) and ham(v) and not ham(mult(*h))
    assert all(det(add(times(x,I),v))==det(add(times(x,I),v,-1)) for x in range(6))
    # A scalar shift on the Hamiltonian removes the spectral pairing.
    assert not ham(add(v,I)) and det(add(v,times(2,I)))!=det(v)
    wrong=C[:4]+[I]
    assert alternate(wrong)!=times(120,mult(*wrong))
    return dict(real_simple_dimension=8,volume_sign=top[0][0],minimum_symplectic_site=16,
                permutation_terms=120,adjoint_even_determinants=6)


def rankone(a):
    # Symmetric, nonzero.
    x=next((i for i,t in enumerate(a) if t[i]),None)
    return x is not None and all(a[i][j]*a[x][x]==a[i][x]*a[j][x]
                                for i in range(len(a)) for j in range(i+1))


def check_steps():
    id4=eye(4)
    I4=times(12,id4)
    O=times(0,id4)
    assert len(set(map(tuple,REFLECTIONS)))==48
    assert all(tr(s)==s and mm(s,s)==times(144,id4) for s in T)
    dirs=Counter()
    byrank=Counter()
    for s,t in permutations(T,2):
        a=add(s,t,-1)
        if not rankone(a):continue
        z=sum(a[i][i]for i in range(4))
        assert abs(z)==24 and mm(a,a)==times(z,a)
        dirs[tuple(tuple(u)for u in times(z//24,a))]+=1
        byrank[z]+=1
    assert byrank=={-24:144,24:144}
    axes=[id4+O,O+id4,id4+id4]
    assert all(abs(det(tr(u)+tr(v)))==1 for u,v in combinations(axes,2))
    bad=[axes[0],axes[0],axes[2]]
    assert not all(det(tr(u)+tr(v)) for u,v in combinations(bad,2))
    cases=0
    for a,b,d in product([-1,0,1],repeat=3):
        if (a,b,d)==(0,0,0):continue
        z=add(I4,T[1],-1)
        s=block(times(a+d,z),times(d,z),times(d,z),times(b+d,z))
        assert rankone(s)==(a*b+a*d+b*d==0)==(sum(map(bool,(a,b,d)))==1)
        cases+=1
    assert rankone(block(neg(z),z,z,neg(z))) and (-2)*(-2)+(-2)+(-2)==0
    return dict(directed_steps=sum(byrank.values()),unsigned_directions=len(dirs),
                scalar_cases=cases,triples=len(T)**3,
                unordered_adjacent_pairs=3*sum(byrank.values())*len(T)**2//2)


def grid():
    def embed(u,s):
        return block(s,times(u,s),times(u,s),times(u*u,s))
    def injective(m,changes):
        powers=(1200*m**5)**2
        out=times(0,I)
        for i,ds in enumerate(changes,1):
            out=add(times(powers,out),embed(i,ds))
        return not zero(out) and rankone(out)==(sum(not zero(v)for v in changes)==1
            and rankone(next(v for v in changes if not zero(v))))
    o=times(0,T[0])
    ds=[add(T[0],u,-1)for u in T[1:]]
    tested=0
    for m in [3,4,5,7,11]:
        assert 1152*m**5 < 1200*m**5-1 and 24*m**3 < 1200*m**5-1
        for a in ds:
            assert injective(m,[o]*(m-1)+[a])
            for b in ds[:3]:
                assert injective(m,[a]+[o]*(m-2)+[b])
                assert injective(m,[a,b]+[o]*(m-3)+[neg(b)])
                tested+=2
            tested+=1
    # A formula using unseparated grid directions really can cancel.
    z=ds[0]
    assert zero(add(embed(1,z),embed(1,neg(z))))
    return tested


def main():
    out=dict(clifford=volume(),three_sites=check_steps(),test_differences=grid(),
        rejected=dict(non_Hamiltonian=True,dropped_alternation=True,incorrect_axis=True,
                      repeated_projection=True,unequal_step_sizes=True))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/72_volume.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':
    main()
