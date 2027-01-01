#!/usr/bin/env python3
"""Two rank-448 systems in complementary four-spaces, with the limiting
inverse calculated by complementary minors. Uses only Python integers.
The two numeric tables below are the vertices from Wave 2 receipt 25 and
the arrows of receipt 26, specialized at (1,3,4,5), still multiplied by 60.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd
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
ARROWS = [
    (1, 2, 60), (1, 3, 60), (0, 4, -240), (1, 4, -180), (0, 5, 60),
    (1, 5, 60), (0, 6, 60), (0, 7, 120), (1, 7, 180), (0, 8, -120),
    (1, 8, 180), (0, 9, -240), (1, 9, -180), (0, 10, 60), (0, 11, -120),
    (1, 11, 180), (0, 12, 60), (1, 12, 60), (0, 13, 120), (1, 13, 180),
    (2, 0, 180), (2, 1, -240), (2, 23, 60), (2, 25, 60), (2, 29, 60),
    (2, 34, 60), (2, 35, 60), (3, 0, 180), (3, 1, -240), (3, 27, 60),
    (3, 28, 60), (3, 29, -60), (3, 30, 60), (3, 32, 60), (4, 0, -60),
    (4, 14, 60), (4, 17, 60), (4, 18, 60), (4, 21, 60), (4, 22, 60),
    (5, 0, -180), (5, 1, -120), (5, 15, 60), (5, 18, 180), (5, 24, 60),
    (5, 25, -60), (5, 28, 120), (6, 0, -180), (6, 1, 120), (6, 19, 60),
    (6, 22, 360), (6, 25, 60), (6, 31, 60), (6, 32, -40), (7, 1, 60),
    (7, 20, 60), (7, 21, -60), (7, 26, 60), (7, 28, -60), (7, 35, -10),
    (8, 0, -60), (8, 1, 60), (8, 16, 60), (8, 17, -30), (8, 32, -20),
    (8, 33, 60), (8, 35, -10), (9, 0, -60), (9, 14, -60), (9, 15, 10),
    (9, 16, 60), (9, 19, 60), (9, 20, 40), (10, 0, -180), (10, 1, 120),
    (10, 16, 360), (10, 18, 60), (10, 30, 60), (10, 31, -60), (10, 34, -40),
    (11, 0, -60), (11, 1, 60), (11, 20, -20), (11, 22, 60), (11, 27, -10),
    (11, 33, -60), (11, 34, -20), (12, 0, -180), (12, 1, -120), (12, 19, 180),
    (12, 21, 360), (12, 23, 120), (12, 24, -60), (12, 30, -60), (13, 1, 60),
    (13, 15, -10), (13, 17, 90), (13, 23, -60), (13, 26, -60), (13, 27, -10),
    (14, 4, 240), (14, 9, -240), (14, 36, -240), (14, 37, 240), (15, 5, 360),
    (15, 9, -1080), (15, 13, 720), (15, 36, -1080), (15, 38, -360), (15, 39, 720),
    (16, 8, -120), (16, 9, -60), (16, 10, 60), (16, 36, -60), (16, 40, -60),
    (16, 41, -120), (17, 4, 120), (17, 8, -120), (17, 13, 120), (17, 36, -120),
    (17, 43, -120), (17, 44, 120), (18, 4, -360), (18, 5, 60), (18, 10, 60),
    (18, 36, 360), (18, 45, 60), (18, 46, 60), (19, 6, 60), (19, 9, -360),
    (19, 12, 60), (19, 37, 360), (19, 38, 60), (19, 40, 60), (20, 7, 180),
    (20, 9, 180), (20, 11, -180), (20, 37, -180), (20, 39, -180), (20, 41, 180),
    (21, 4, -180), (21, 7, 120), (21, 12, 60), (21, 37, -180), (21, 43, 120),
    (21, 45, -60), (22, 4, -60), (22, 6, 60), (22, 11, -120), (22, 37, -60),
    (22, 44, -120), (22, 46, -60), (23, 2, 60), (23, 12, 60), (23, 13, 360),
    (23, 38, 60), (23, 42, 60), (23, 43, -360), (24, 5, -300), (24, 12, 300),
    (24, 38, 300), (24, 45, -300), (25, 2, -120), (25, 5, 60), (25, 6, -180),
    (25, 38, -60), (25, 46, 180), (25, 47, 120), (26, 7, 180), (26, 13, -180),
    (26, 39, -180), (26, 43, 180), (27, 3, 360), (27, 11, 1080), (27, 13, 360),
    (27, 39, 360), (27, 42, -360), (27, 44, 1080), (28, 3, 60), (28, 5, 60),
    (28, 7, 360), (28, 39, -360), (28, 45, 60), (28, 47, 60), (29, 2, -240),
    (29, 3, 240), (29, 42, -240), (29, 47, 240), (30, 3, -120), (30, 10, -180),
    (30, 12, 60), (30, 40, 180), (30, 42, 120), (30, 45, -60), (31, 6, -180),
    (31, 10, 180), (31, 40, -180), (31, 46, 180), (32, 3, 180), (32, 6, -180),
    (32, 8, 1080), (32, 40, -180), (32, 44, -1080), (32, 47, 180), (33, 8, 300),
    (33, 11, -300), (33, 41, 300), (33, 44, -300), (34, 2, 180), (34, 10, -180),
    (34, 11, 1080), (34, 41, -1080), (34, 42, 180), (34, 46, -180), (35, 2, 360),
    (35, 7, 360), (35, 8, 1080), (35, 41, 1080), (35, 43, 360), (35, 47, -360),
    (36, 14, 60), (36, 15, -10), (36, 16, -60), (36, 17, 60), (36, 18, 60),
    (36, 48, -60), (37, 14, -60), (37, 19, 60), (37, 20, 40), (37, 21, -60),
    (37, 22, -60), (37, 48, -60), (38, 15, 60), (38, 19, -180), (38, 23, -120),
    (38, 24, 60), (38, 25, -60), (38, 48, 180), (38, 49, 120), (39, 15, 10),
    (39, 20, 60), (39, 26, 60), (39, 27, 10), (39, 28, -60), (39, 49, 60),
    (40, 16, 360), (40, 19, -60), (40, 30, 60), (40, 31, -60), (40, 32, 40),
    (40, 48, 180), (40, 49, -120), (41, 16, -60), (41, 20, -20), (41, 33, -60),
    (41, 34, -20), (41, 35, 10), (41, 48, -60), (41, 49, 60), (42, 23, -60),
    (42, 27, 60), (42, 29, -60), (42, 30, 60), (42, 34, -60), (42, 48, -180),
    (42, 49, 240), (43, 17, 90), (43, 21, 60), (43, 23, -60), (43, 26, -60),
    (43, 35, 10), (43, 49, 60), (44, 17, -30), (44, 22, -60), (44, 27, 10),
    (44, 32, -20), (44, 33, 60), (44, 48, -60), (44, 49, 60), (45, 18, -180),
    (45, 21, 360), (45, 24, -60), (45, 28, -120), (45, 30, -60), (45, 48, 180),
    (45, 49, 120), (46, 18, -60), (46, 22, 360), (46, 25, 60), (46, 31, 60),
    (46, 34, 40), (46, 48, 180), (46, 49, -120), (47, 25, 60), (47, 28, -60),
    (47, 29, 60), (47, 32, -60), (47, 35, 60), (47, 48, -180), (47, 49, 240),
    (48, 36, 240), (49, 36, 180), (48, 37, 240), (49, 37, 180), (48, 38, 60),
    (49, 38, 60), (48, 39, -120), (49, 39, -180), (48, 40, 60), (48, 41, 120),
    (49, 41, -180), (49, 42, 60), (48, 43, -120), (49, 43, -180), (48, 44, 120),
    (49, 44, -180), (48, 45, 60), (49, 45, 60), (48, 46, 60), (49, 47, 60),
]
T = [[r[j:j+4] for j in range(0,16,4)] for r in REFLECTIONS]
P = C[3]
Q5 = C[4]
VERT = range(48)
LEVEL = [2+sum(a[i][i] for i in range(4))//24 for a in T]
IU = [add(times(12,eye(4)),a) for a in T]      # 24 P_U
IC = [add(times(12,eye(4)),a,-1) for a in T]
MULT = [2 if k in (0,4) else 1 for k in LEVEL]
BASIS = [[0,1]]+[[k+1] for k in range(1,47)]+[[48,49]]
ROOTS = [list(t) for t in product((-1,0,1), repeat=4) if dot(t,t)==2]


def exterior_rank(m):
    # Characteristic polynomial coefficients. At order 7, B=-adj(M).
    n=len(m)
    b=eye(n)
    rho=0
    for j in range(1,n+1):
        if j==n: adj=times((-1)**(n-1),b)
        c=mm(m,b)
        scale,u=divmod(-sum(c[i][i] for i in range(n)),j)
        assert not u
        if scale:rho=j
        b=c
        for i in range(n):b[i][i]+=scale
    assert not any(map(any,b))
    # Since M is real symmetric the last nonzero coefficient gives its rank.
    return scale*(-1)**n,adj,rho


def span2(v):
    return any(x1*y2!=x2*y1 for (x1,y1),(x2,y2) in combinations(v,2))


def signature(U,h,n):
    # Adaptive symmetric elimination on U h U. U=24 times a projector.
    a=mm(U,mm(h,U))
    score=0
    for k in range(n):
        d=next((i for i,row in enumerate(a) if row[i]),None)
        if d is None:
            i,j=next((i,j) for i,j in combinations(range(len(a)),2) if a[i][j])
            for r in range(len(a)):a[i][r]+=a[j][r]
            for r in range(len(a)):a[r][i]+=a[r][j]
            d=i
        p=a[d][d]
        sign=1 if p>0 else -1
        score+=sign
        a=[[sign*(p*x-a[i][d]*a[d][j]) for j,x in enumerate(row) if j!=d]
           for i,row in enumerate(a) if i!=d]
    assert not any(map(any,a))
    return score


def grading(b,h,gram,ranks,edges,who):
    # Grade by the signature of the compressed pencil, rather than the
    # grading of the original three-parameter family.
    grade=[signature(U,h,k) for U,k in zip(IU,LEVEL)]
    assert min(grade)==-2 and max(grade)==2
    assert all(abs(grade[i]-grade[j])==1 for i,j in edges)
    f=[[u*int(grade[who[i]]>grade[who[j]]) for j,u in enumerate(r)] for i,r in enumerate(b)]
    assert not any(map(any,mm(f,f)))
    # Each edge has one active orientation. The positive flow has incoming
    # minus outgoing equal to the required scalar moment at every vertex.
    target=[Q(3600*r*inner(t,h),24) for r,t in zip(ranks,T)]
    acc=Counter()
    flow={}
    for i,j in edges:
        u=sum(b[x][y]*b[y][x] for x in BASIS[i] for y in BASIS[j])
        a=Q(u*ranks[j]*gram[i],MULT[j]*gram[j])
        acc[j]+=a
        acc[i]-=a
        x,y=(i,j) if grade[i]<grade[j] else (j,i)
        flow[x,y]=a*(grade[j]-grade[i])
        assert flow[x,y]>0 and any(f[l][k] for k in BASIS[x] for l in BASIS[y])
    assert all(acc[i]==target[i] for i in VERT)
    # At a two-dimensional endpoint with zero weight, charge a subspace for
    # each incoming edge that can be retained. The forced outgoing cost
    # strictly exceeds that charge on every nontrivial proper subspace.
    margins=[]
    for i in (0,47):
        assert target[i]==0
        ins=[(tuple(f[x][BASIS[j][0]] for x in BASIS[i]),z) for (j,k),z in flow.items() if k==i]
        outs=[(tuple(f[BASIS[j][0]][x] for x in BASIS[i]),z) for (k,j),z in flow.items() if k==i]
        assert len(ins)==len(outs)==6
        for a,z in ins:
            diff=sum(t for r,t in outs if dot(a,r))-sum(t for r,t in ins if not span2([a,r]))
            assert diff>0
            margins.append(str(diff))
        assert span2([r for r,z in outs])
    # Reversing all levels violates the positive-flow test.
    assert sum(x*t for x,t in zip(grade,target))==sum(flow.values())>0
    assert sum(-x*t for x,t in zip(grade,target))<0
    assert all(len(set(grade[i] for i in VERT if LEVEL[i]==k))>1 for k in (1,2,3))
    return dict(signature=grade,width=max(grade)-min(grade),positive_edges=len(flow),
                endpoint_line_margins=margins,total_flow=str(sum(flow.values())))


def seed():
    assert len(T)==len(set(map(tuple,REFLECTIONS)))==48
    assert Counter(LEVEL)=={0:1,1:12,2:22,3:12,4:1}
    assert all(tr(t)==t and mm(t,t)==times(144,eye(4)) for t in T)
    assert all(mm(i,i)==times(24,i) for i in IU)
    gram=[]
    for i in VERT:
        # The 24 roots span D4. For the chosen subspaces they also contain
        # a basis of the saturated intersection (verified in D4 coordinates).
        rays=[x for x in ROOTS if not any(dot(x,t) for t in IC[i])]
        def coords(x):
            a,b,c,d=x
            return [a,b+a,(a+b+c-d)//2,(a+b+c+d)//2]
        def sat(mask):
            a=list(map(coords,mask))
            return gcd(*(det([[x[k] for k in ix] for x in a]) for ix in combinations(range(4),len(a))))==1
        basis=next(z for z in combinations(rays,LEVEL[i]) if sat(z))
        g=det(mm(basis,tr(basis)))
        gram.append(g)
    assert Counter(gram)=={4:19,3:16,2:12,1:1}
    ranks=[m*d*d*2**(4-l)//4 for m,d,l in zip(MULT,gram,LEVEL)]
    assert sum(ranks)==448 and sum(MULT)==50
    assert all(sum(a[i][j]*r for a,r in zip(T,ranks))==0 for i,j in product(range(4),repeat=2))
    edges={(i,j) for i,j in product(VERT,repeat=2) if LEVEL[i]+1==LEVEL[j] and mm(IU[i],IU[j])==times(24,IU[i])}
    assert len(edges)==144
    # Pairs of distinct vertices with two intermediate vertices
    # form a saturated flag square in D4. Test gcd of extended flag minors.
    def prim(rows):
        return gcd(*(det([[u[i] for i in J] for u in rows])
                       for J in combinations(range(4),len(rows))))==1
    bases=[[coords(x) for x in ROOTS if not any(dot(x,t) for t in IC[i])] for i in VERT]
    diamonds=0
    for i,j in combinations(VERT,2):
        if LEVEL[i]!=LEVEL[j]:continue
        common_lower=any((u,i) in edges and (u,j) in edges for u in VERT)
        common_upper=any((i,u) in edges and (j,u) in edges for u in VERT)
        if common_lower and common_upper:
            assert any(prim(rows) for rows in combinations(bases[i]+bases[j],LEVEL[i]+1))
            diamonds+=1
    assert diamonds==228
    b=[[0]*50 for _ in range(50)]
    for i,j,x in ARROWS:
        assert b[i][j]==0
        b[i][j]=x
    who={j:i for i,L in enumerate(BASIS) for j in L}
    assert {(who[i],who[j]) for i,j,x in ARROWS if x}==edges|{(j,i) for i,j in edges}
    assert not any(map(any,mm(b,b)))
    # One sign on both arrows of an edge changes mixed-index products.
    fault=[r[:] for r in b]
    for i in BASIS[0]:
        fault[i][2]*=-1
        fault[2][i]*=-1
    assert any(map(any,mm(fault,fault)))
    # The interior is a connected bidirected graph, with spans at both ends.
    visited={1}
    for _ in range(46):
        visited|={v for v in range(1,47) for u in visited if (u,v) in edges or (v,u) in edges}
    assert len(visited)==46
    for i in (0,47):
        for a in (b,tr(b)):
            rays=[(a[BASIS[i][0]][j],a[BASIS[i][1]][j]) for j in range(2,48)]
            assert span2(rays) and not span2([(x,0) for x,y in rays])
    # Returning products in the original saturated arrow normalization.
    h=add(add(times(3,word('XI')),word('ZI'),4),word('JJ'),5)
    seen=0
    for i in VERT:
        for y in (0,1):
            target=IU[i] if y==0 else IC[i]
            right=times(3600,mm(mm(target,h),target))
            for r,s in product(BASIS[i],repeat=2):
                mat=times(0,eye(4))
                for k in VERT:
                    if ((k,i) if y==0 else (i,k)) not in edges:continue
                    ratio,rem=divmod(12*gram[k],gram[i])
                    assert not rem
                    val=sum(b[r][t]*b[t][s] for t in BASIS[k])
                    mat=add(mat,add(T[i],T[k],-1),val*ratio*(4 if y==0 else -2))
                assert mat==times(int(r==s),right)
                seen+=16
    assert mm(h,h)==times(50,eye(4))
    return ranks,dict(vertices=len(T),rank=sum(ranks),levels=LEVEL,ranks=ranks,
                      graded_example=grading(b,h,gram,ranks,edges,who),
                      multiplicity_sum=50,directed_edges=2*len(edges),saturated_diamonds=diamonds,
                      endpoint_spans=[2]*4,interior=len(visited),return_entries=seen,parameter=[1,3,4,5])


def paired(ranks):
    names=[''.join(s) for s in product('IXJZ',repeat=3) if s.count('J')%2==0]
    axes=[word(n) for n in names]
    sparse=[[(i,j,a[i][j]) for i,j in product(r8,repeat=2) if a[i][j]] for a in axes]
    high=['III','XII','ZII','JJI','JXJ']
    assert len(axes)==36
    desired=[Q(3) if n in high else Q(5,11) if n=='JZJ' else Q(1) for n in names]
    assert all(mm(C[i],p)==times(-1,mm(p,C[i])) for i in range(3) for p in [P,Q5])
    bad=add(P,C[2])
    assert any(any(row) for row in add(mm(C[2],bad),mm(bad,C[2])))
    h=Counter()
    mass=0
    first=[0]*36
    cov=Counter()
    missing=Counter()
    # d=det(12 Phi) and M=12 adj(12 Phi), so M/d=Phi^{-1}.
    for n,m in product(VERT,repeat=2):
        S=[[T[n if i%2==0 else m][i//2][j//2] if i%2==j%2 else 0 for j in r8] for i in r8]
        Z=add(S,P,12)
        d,adj,r=exterior_rank(Z)
        assert d==det(Z)
        assert (r==8)==(d!=0)
        h[r]+=1
        R=times(12,adj)
        assert (r>=7)==any(map(any,adj))
        wt=ranks[n]*ranks[m]
        mass+=wt*d*d
        # 16 times centered Pauli coefficients of d*(R/d-P/2).
        W=add(times(2,R),P,-d)
        v=[sum(q*W[i][j] for i,j,q in a) for a in sparse]
        for i,x in enumerate(v):
            first[i]+=wt*d*x
        pairs=[(i,x) for i,x in enumerate(v) if x]
        for i,x in pairs:
            for j,y in pairs:
                cov[i,j]+=wt*x*y
                if not d:missing[i,j]+=wt*x*y
    assert mass>0 and not any(first)
    a=Q(cov[0,0],3)
    assert all(cov[i,j]==(a*desired[i] if i==j else 0) for i,j in product(range(36),repeat=2))
    assert h=={4:48,5:288,6:736,7:864,8:368}
    assert missing[0,0]==cov[0,0]>0 and missing[names.index('JZJ'),names.index('JZJ')]==0
    c=a/(16**2*mass)
    assert c==Q(11,464) and Q(mass,12**16*448**2)==Q(464,49)
    return dict(corner_count=48**2,rank_histogram=h,normalized_mass=str(Q(mass,12**16*448**2)),
                mean='JXJ/2',unit_variance=str(c),axes=names,normalized_variances=list(map(str,desired)),
                all_covariance_entries=36**2,identity_variance_lost_by_dropping_singular_terms='1')


def period():
    # Squared matrix, anticommutation and the rational spin similitude.
    a=add(add(times(3,C[0]),C[1],4),C[2],5)
    Y=[r+[0]*8 for r in a]+[[0]*8+[-z for z in r] for r in a]
    assert mm(Y,Y)==times(50,eye(16)) and mm(Y,word('JIII'))==times(-1,mm(word('JIII'),Y))
    # In p,bar p coordinates lowering is i times epsilon Y up to sign.
    K=mm(word('JIII'),Y)
    assert K==tr(K) and mm(K,K)==times(50,eye(16))
    # With G=[[I,i t K],[-i t K,I]], G^t J G=(1-50 t^2)J.
    e=eye(16)
    z=times(0,e)
    J=[u+v for u,v in zip(z,e)]+[u+v for u,v in zip(times(-1,e),z)]
    N=[u+v for u,v in zip(z,K)]+[u+v for u,v in zip(times(-1,K),z)]
    assert mm(tr(N),J)==times(-1,mm(J,N))
    assert mm(mm(tr(N),J),N)==times(50,J)
    assert mm(N,N)==times(-50,eye(32))
    return dict(squared_direction=50,example_t='1/100',polarization_scale_before_clearing='199/200',
                graph_rational=True)


def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    ranks,z=seed()
    out=dict(seed=z,paired=paired(ranks),period=period(),
             controls=['both orientations negated on one edge','lost endpoint direction',
                       'shift not anticommuting','rank-seven adjugates discarded','reversed signature grading'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/16_pair.json').write_text(json.dumps(out,indent=2)+'\n')
    print('16 paired systems passed',out['paired']['rank_histogram'])


if __name__=='__main__':main()
