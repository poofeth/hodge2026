#!/usr/bin/env python3
"""An integral Gaussian kernel of exact critical rank 290000, with pencil test."""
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
T = [[r[j:j+4] for j in range(0,16,4)] for r in REFLECTIONS]
VERT = range(48)
P,Q5=C[3:5]
RANKS=[8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 16, 9, 9, 9, 9, 9, 9, 9, 9, 9, 16, 9, 16, 9, 9, 16, 9, 16, 9, 16, 9, 9, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8]

def adjugate(m):
    # Characteristic polynomial coefficients. At order 7, B=-adj(M).
    n=len(m)
    b=eye(n)
    for j in range(1,n+1):
        if j==n: adj=times((-1)**(n-1),b)
        c=mm(m,b)
        scale,u=divmod(-sum(c[i][i] for i in range(n)),j)
        assert not u
        b=c
        for i in range(n):b[i][i]+=scale
    assert not any(map(any,b))
    # The caller only uses the determinant and adjugate.
    return scale*(-1)**n,adj



I4=eye(4)
O4=times(0,I4)
D=add(add(word('XI'),word('ZI')),word('JJ'))
K=word('JX')
order=[2*i+j for j in range(2) for i in range(4)]


def block(a,b,c,d):
    return [x+y for x,y in zip(a,b)]+[x+y for x,y in zip(c,d)]


def alt(a):
    return [[a[i][j] for j in order] for i in order]


from math import lcm
from collections import defaultdict
MOD=1009
UPPER=[(i,j) for i in r8 for j in range(i,8)]


def rank_one(y):
    if not any(map(any,y)):
        return False
    i,j=next((i,j) for i,r in enumerate(y) for j,q in enumerate(r) if q)
    return all(a*y[i][j]==row[j]*y[i][b] for row in y for b,a in enumerate(row))


def rank_mod(a):
    pivots={}
    for x in a:
        z=x
        for i in range(len(z)):
            if not z[i]%MOD: continue
            if i not in pivots:
                h=pow(z[i],-1,MOD)
                pivots[i]=[(u*h)%MOD for u in z]
                break
            z=[(u-z[i]*v)%MOD for u,v in zip(z,pivots[i])]
        if len(pivots)==len(z):break
    return len(pivots)


from math import prod
Z8=times(0,I)
U=alt(P)
W=mm(word('IJ'),D)
F=add(word('JJ'),word('XI'),-1)
D8=block(D,O4,O4,D)
D4LAT=[[1,0,0,0],[-1,1,0,0],[0,-1,1,1],[0,0,-1,1]]
H=block(D4LAT,O4,O4,D4LAT)


def re(a,b=Z8):
    return block(a,times(-1,b),b,a)


def conjugate(a):
    return re([row[:8] for row in a[:8]],[row[8:] for row in a[:8]])


def inv(a):
    n=len(a)
    x=[u+v for u,v in zip(a,eye(n))]
    for k in range(n):
        i=next(i for i in range(k,n) if x[i][k])
        x[k],x[i]=x[i],x[k]
        h=Q(1,x[k][k])
        x[k]=[u*h for u in x[k]]
        for i in range(n):
            if i!=k and x[i][k]:
                h=x[i][k]
                x[i]=[u-h*v for u,v in zip(x[i],x[k])]
    return [r[n:] for r in x]


def integral(a):
    assert all(Q(t).denominator==1 for row in a for t in row)
    return [[int(x) for x in row] for row in a]


def mul(*args):
    a=args[0]
    for y in args[1:]:
        a=mm(a,y)
    return a


WEIGHTS = [0, -1, -1, 1, -1, -1, 1, 1, 1, -1, 1, -1, 1, 0, 0, 0, 2, 0, 0, 2, 0, 0, 0, 0, -2, 0, 0, 0, 0, -2, 0, 0, 0, 0, 0, 1, 1, -1, 1, -1, 1, -1, 1, 1, -1, -1, -1, 0]
COEFF = [
    (1, 2, (60, 0, 0, 0)), (1, 3, (60, 0, 0, 0)), (0, 4, (0, 0, -60, 0)),
    (1, 4, (0, 30, -30, -30)), (0, 5, (60, 0, 0, 0)), (1, 5, (60, 0, 0, 0)),
    (0, 6, (60, 0, 0, 0)), (0, 7, (0, 30, -30, 30)), (1, 7, (0, 60, 0, 0)),
    (0, 8, (0, -30, 30, -30)), (1, 8, (0, -30, 30, 30)), (0, 9, (0, 0, -60, 0)),
    (1, 9, (0, 30, -30, -30)), (0, 10, (60, 0, 0, 0)), (0, 11, (0, -30, 30, -30)),
    (1, 11, (0, -30, 30, 30)), (0, 12, (60, 0, 0, 0)), (1, 12, (60, 0, 0, 0)),
    (0, 13, (0, 30, -30, 30)), (1, 13, (0, 60, 0, 0)), (2, 0, (0, -30, 30, 30)),
    (2, 1, (0, 0, -60, 0)), (2, 23, (0, 30, 30, -30)), (2, 25, (60, 0, 0, 0)),
    (2, 29, (0, 0, 15, 0)), (2, 34, (0, -10, 10, 10)), (2, 35, (0, 5, 5, 5)),
    (3, 0, (0, -30, 30, 30)), (3, 1, (0, 0, -60, 0)), (3, 27, (0, 5, 5, 5)),
    (3, 28, (0, 30, 30, -30)), (3, 29, (0, 0, -15, 0)), (3, 30, (60, 0, 0, 0)),
    (3, 32, (0, -10, 10, 10)), (4, 0, (-60, 0, 0, 0)), (4, 14, (60, 0, 0, 0)),
    (4, 17, (0, 15, -15, 15)), (4, 18, (60, 0, 0, 0)), (4, 21, (60, 0, 0, 0)),
    (4, 22, (60, 0, 0, 0)), (5, 0, (0, 30, -30, -30)), (5, 1, (0, -30, 30, -30)),
    (5, 15, (0, 5, 5, 5)), (5, 18, (0, -30, 30, 30)), (5, 24, (0, 0, 0, 12)),
    (5, 25, (-60, 0, 0, 0)), (5, 28, (0, 30, -30, 30)), (6, 0, (0, -60, 0, 0)),
    (6, 1, (0, 30, -30, 30)), (6, 19, (0, 30, 30, -30)), (6, 22, (0, 30, 30, 30)),
    (6, 25, (60, 0, 0, 0)), (6, 31, (0, 20, 0, 0)), (6, 32, (0, -10, 10, -10)),
    (7, 1, (60, 0, 0, 0)), (7, 20, (0, -10, 10, 10)), (7, 21, (-60, 0, 0, 0)),
    (7, 26, (60, 0, 0, 0)), (7, 28, (-60, 0, 0, 0)), (7, 35, (-10, 0, 0, 0)),
    (8, 0, (-60, 0, 0, 0)), (8, 1, (60, 0, 0, 0)), (8, 16, (60, 0, 0, 0)),
    (8, 17, (0, -15, -15, 15)), (8, 32, (-20, 0, 0, 0)), (8, 33, (60, 0, 0, 0)),
    (8, 35, (-10, 0, 0, 0)), (9, 0, (-60, 0, 0, 0)), (9, 14, (-60, 0, 0, 0)),
    (9, 15, (10, 0, 0, 0)), (9, 16, (60, 0, 0, 0)), (9, 19, (60, 0, 0, 0)),
    (9, 20, (0, 10, -10, 10)), (10, 0, (0, -60, 0, 0)), (10, 1, (0, 30, -30, 30)),
    (10, 16, (0, 30, 30, 30)), (10, 18, (0, 30, 30, -30)), (10, 30, (60, 0, 0, 0)),
    (10, 31, (0, -20, 0, 0)), (10, 34, (0, -10, 10, -10)), (11, 0, (-60, 0, 0, 0)),
    (11, 1, (60, 0, 0, 0)), (11, 20, (0, -10, -10, 10)), (11, 22, (60, 0, 0, 0)),
    (11, 27, (-10, 0, 0, 0)), (11, 33, (-60, 0, 0, 0)), (11, 34, (-20, 0, 0, 0)),
    (12, 0, (0, 30, -30, -30)), (12, 1, (0, -30, 30, -30)), (12, 19, (0, -30, 30, 30)),
    (12, 21, (0, 30, 30, 30)), (12, 23, (0, 30, -30, 30)), (12, 24, (0, 0, 0, -12)),
    (12, 30, (-60, 0, 0, 0)), (13, 1, (60, 0, 0, 0)), (13, 15, (-10, 0, 0, 0)),
    (13, 17, (0, -15, 15, 15)), (13, 23, (-60, 0, 0, 0)), (13, 26, (-60, 0, 0, 0)),
    (13, 27, (-10, 0, 0, 0)), (14, 4, (0, 0, 60, 0)), (14, 9, (0, 0, -60, 0)),
    (14, 36, (0, 0, -60, 0)), (14, 37, (0, 0, 60, 0)), (15, 5, (360, 0, 0, 0)),
    (15, 9, (0, 180, -180, -180)), (15, 13, (0, 180, -180, 180)), (15, 36, (0, 180, -180, -180)),
    (15, 38, (-360, 0, 0, 0)), (15, 39, (0, 180, -180, 180)), (16, 8, (0, -30, 30, -30)),
    (16, 9, (0, -30, -30, 30)), (16, 10, (60, 0, 0, 0)), (16, 36, (0, -30, -30, 30)),
    (16, 40, (-60, 0, 0, 0)), (16, 41, (0, -30, 30, -30)), (17, 4, (120, 0, 0, 0)),
    (17, 8, (-120, 0, 0, 0)), (17, 13, (120, 0, 0, 0)), (17, 36, (-120, 0, 0, 0)),
    (17, 43, (-120, 0, 0, 0)), (17, 44, (120, 0, 0, 0)), (18, 4, (0, -30, -30, -30)),
    (18, 5, (60, 0, 0, 0)), (18, 10, (60, 0, 0, 0)), (18, 36, (0, 30, 30, 30)),
    (18, 45, (60, 0, 0, 0)), (18, 46, (60, 0, 0, 0)), (19, 6, (60, 0, 0, 0)),
    (19, 9, (0, -30, -30, -30)), (19, 12, (60, 0, 0, 0)), (19, 37, (0, 30, 30, 30)),
    (19, 38, (60, 0, 0, 0)), (19, 40, (60, 0, 0, 0)), (20, 7, (180, 0, 0, 0)),
    (20, 9, (180, 0, 0, 0)), (20, 11, (-180, 0, 0, 0)), (20, 37, (-180, 0, 0, 0)),
    (20, 39, (-180, 0, 0, 0)), (20, 41, (180, 0, 0, 0)), (21, 4, (0, 30, -30, -30)),
    (21, 7, (0, 30, -30, 30)), (21, 12, (60, 0, 0, 0)), (21, 37, (0, 30, -30, -30)),
    (21, 43, (0, 30, -30, 30)), (21, 45, (-60, 0, 0, 0)), (22, 4, (0, -30, -30, 30)),
    (22, 6, (60, 0, 0, 0)), (22, 11, (0, -30, 30, -30)), (22, 37, (0, -30, -30, 30)),
    (22, 44, (0, -30, 30, -30)), (22, 46, (-60, 0, 0, 0)), (23, 2, (60, 0, 0, 0)),
    (23, 12, (60, 0, 0, 0)), (23, 13, (0, 30, 30, 30)), (23, 38, (60, 0, 0, 0)),
    (23, 42, (60, 0, 0, 0)), (23, 43, (0, -30, -30, -30)), (24, 5, (-300, 0, 0, 0)),
    (24, 12, (300, 0, 0, 0)), (24, 38, (300, 0, 0, 0)), (24, 45, (-300, 0, 0, 0)),
    (25, 2, (0, -30, 30, -30)), (25, 5, (0, 30, 30, -30)), (25, 6, (0, 30, -30, -30)),
    (25, 38, (0, -30, -30, 30)), (25, 46, (0, -30, 30, 30)), (25, 47, (0, 30, -30, 30)),
    (26, 7, (0, 60, 0, 0)), (26, 13, (0, -60, 0, 0)), (26, 39, (0, -60, 0, 0)),
    (26, 43, (0, 60, 0, 0)), (27, 3, (360, 0, 0, 0)), (27, 11, (0, -180, 180, 180)),
    (27, 13, (0, 180, 180, -180)), (27, 39, (0, 180, 180, -180)), (27, 42, (-360, 0, 0, 0)),
    (27, 44, (0, -180, 180, 180)), (28, 3, (60, 0, 0, 0)), (28, 5, (60, 0, 0, 0)),
    (28, 7, (0, 30, 30, 30)), (28, 39, (0, -30, -30, -30)), (28, 45, (60, 0, 0, 0)),
    (28, 47, (60, 0, 0, 0)), (29, 2, (-240, 0, 0, 0)), (29, 3, (240, 0, 0, 0)),
    (29, 42, (-240, 0, 0, 0)), (29, 47, (240, 0, 0, 0)), (30, 3, (0, -30, 30, -30)),
    (30, 10, (0, 30, -30, -30)), (30, 12, (0, 30, 30, -30)), (30, 40, (0, -30, 30, 30)),
    (30, 42, (0, 30, -30, 30)), (30, 45, (0, -30, -30, 30)), (31, 6, (-180, 0, 0, 0)),
    (31, 10, (180, 0, 0, 0)), (31, 40, (-180, 0, 0, 0)), (31, 46, (180, 0, 0, 0)),
    (32, 3, (180, 0, 0, 0)), (32, 6, (-180, 0, 0, 0)), (32, 8, (0, 90, 90, 90)),
    (32, 40, (-180, 0, 0, 0)), (32, 44, (0, -90, -90, -90)), (32, 47, (180, 0, 0, 0)),
    (33, 8, (0, 0, 0, 60)), (33, 11, (0, 0, 0, -60)), (33, 41, (0, 0, 0, 60)),
    (33, 44, (0, 0, 0, -60)), (34, 2, (180, 0, 0, 0)), (34, 10, (-180, 0, 0, 0)),
    (34, 11, (0, 90, 90, 90)), (34, 41, (0, -90, -90, -90)), (34, 42, (180, 0, 0, 0)),
    (34, 46, (-180, 0, 0, 0)), (35, 2, (360, 0, 0, 0)), (35, 7, (0, 180, 180, -180)),
    (35, 8, (0, -180, 180, 180)), (35, 41, (0, -180, 180, 180)), (35, 43, (0, 180, 180, -180)),
    (35, 47, (-360, 0, 0, 0)), (36, 14, (60, 0, 0, 0)), (36, 15, (-10, 0, 0, 0)),
    (36, 16, (-60, 0, 0, 0)), (36, 17, (0, 15, -15, 15)), (36, 18, (60, 0, 0, 0)),
    (36, 48, (-60, 0, 0, 0)), (37, 14, (-60, 0, 0, 0)), (37, 19, (60, 0, 0, 0)),
    (37, 20, (0, 10, -10, 10)), (37, 21, (-60, 0, 0, 0)), (37, 22, (-60, 0, 0, 0)),
    (37, 48, (-60, 0, 0, 0)), (38, 15, (0, 5, 5, 5)), (38, 19, (0, 30, -30, -30)),
    (38, 23, (0, -30, 30, -30)), (38, 24, (0, 0, 0, 12)), (38, 25, (-60, 0, 0, 0)),
    (38, 48, (0, -30, 30, 30)), (38, 49, (0, 30, -30, 30)), (39, 15, (10, 0, 0, 0)),
    (39, 20, (0, -10, 10, 10)), (39, 26, (60, 0, 0, 0)), (39, 27, (10, 0, 0, 0)),
    (39, 28, (-60, 0, 0, 0)), (39, 49, (60, 0, 0, 0)), (40, 16, (0, 30, 30, 30)),
    (40, 19, (0, -30, -30, 30)), (40, 30, (60, 0, 0, 0)), (40, 31, (0, -20, 0, 0)),
    (40, 32, (0, 10, -10, 10)), (40, 48, (0, 60, 0, 0)), (40, 49, (0, -30, 30, -30)),
    (41, 16, (-60, 0, 0, 0)), (41, 20, (0, -10, -10, 10)), (41, 33, (-60, 0, 0, 0)),
    (41, 34, (-20, 0, 0, 0)), (41, 35, (10, 0, 0, 0)), (41, 48, (-60, 0, 0, 0)),
    (41, 49, (60, 0, 0, 0)), (42, 23, (0, -30, -30, 30)), (42, 27, (0, 5, 5, 5)),
    (42, 29, (0, 0, -15, 0)), (42, 30, (60, 0, 0, 0)), (42, 34, (0, 10, -10, -10)),
    (42, 48, (0, 30, -30, -30)), (42, 49, (0, 0, 60, 0)), (43, 17, (0, -15, 15, 15)),
    (43, 21, (60, 0, 0, 0)), (43, 23, (-60, 0, 0, 0)), (43, 26, (-60, 0, 0, 0)),
    (43, 35, (10, 0, 0, 0)), (43, 49, (60, 0, 0, 0)), (44, 17, (0, -15, -15, 15)),
    (44, 22, (-60, 0, 0, 0)), (44, 27, (10, 0, 0, 0)), (44, 32, (-20, 0, 0, 0)),
    (44, 33, (60, 0, 0, 0)), (44, 48, (-60, 0, 0, 0)), (44, 49, (60, 0, 0, 0)),
    (45, 18, (0, 30, -30, -30)), (45, 21, (0, 30, 30, 30)), (45, 24, (0, 0, 0, -12)),
    (45, 28, (0, -30, 30, -30)), (45, 30, (-60, 0, 0, 0)), (45, 48, (0, -30, 30, 30)),
    (45, 49, (0, 30, -30, 30)), (46, 18, (0, -30, -30, 30)), (46, 22, (0, 30, 30, 30)),
    (46, 25, (60, 0, 0, 0)), (46, 31, (0, 20, 0, 0)), (46, 34, (0, 10, -10, 10)),
    (46, 48, (0, 60, 0, 0)), (46, 49, (0, -30, 30, -30)), (47, 25, (60, 0, 0, 0)),
    (47, 28, (0, -30, -30, 30)), (47, 29, (0, 0, 15, 0)), (47, 32, (0, 10, -10, -10)),
    (47, 35, (0, 5, 5, 5)), (47, 48, (0, 30, -30, -30)), (47, 49, (0, 0, 60, 0)),
    (48, 36, (0, 0, 60, 0)), (49, 36, (0, -30, 30, 30)), (48, 37, (0, 0, 60, 0)),
    (49, 37, (0, -30, 30, 30)), (48, 38, (60, 0, 0, 0)), (49, 38, (60, 0, 0, 0)),
    (48, 39, (0, -30, 30, -30)), (49, 39, (0, -60, 0, 0)), (48, 40, (60, 0, 0, 0)),
    (48, 41, (0, 30, -30, 30)), (49, 41, (0, 30, -30, -30)), (49, 42, (60, 0, 0, 0)),
    (48, 43, (0, -30, 30, -30)), (49, 43, (0, -60, 0, 0)), (48, 44, (0, 30, -30, 30)),
    (49, 44, (0, 30, -30, -30)), (48, 45, (60, 0, 0, 0)), (49, 45, (60, 0, 0, 0)),
    (48, 46, (60, 0, 0, 0)), (49, 47, (60, 0, 0, 0)),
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


def pencil():
    a = [times(0,eye(50)) for _ in range(4)]
    seen = set()
    for x,y,t in COEFF:
        assert (x,y) not in seen and any(t) and len(t)==4
        seen.add((x,y))
        for h,c in enumerate(t):
            if c:
                assert WEIGHTS[WHO[x]]-WEIGHTS[WHO[y]] == (1 if h==0 else -1)
                a[h][x][y] = c
    assert {(WHO[x],WHO[y]) for x,y in seen}==EDGES|{(j,i) for i,j in EDGES}
    assert len(EDGES)==144 and Counter(GRAM)=={1:1,2:12,3:16,4:19}
    assert sum(GRAM[i]**2*2**(4-LEVEL[i])*len(BASIS[i])//4 for i in VERT)==448
    return a


def ordinary(a):
    counts = []
    for i in range(4):
        for j in range(i,4):
            v = mm(a[i],a[j])
            if i!=j:
                v=add(v,mm(a[j],a[i]))
            counts.append(sum(bool(x) for row in v for x in row))
    return counts


def returns(a):
    seen = 0
    for b,h in zip(a[1:],map(word,('XI','ZI','JJ'))):
        for i in VERT:
            for side,target in enumerate((IU[i],IC[i])):
                q = times(3600,mm(mm(target,h),target))
                for r,s in product(BASIS[i],repeat=2):
                    mat = times(0,eye(4))
                    for k in VERT:
                        if ((k,i) if not side else (i,k)) not in EDGES:
                            continue
                        ratio,rem=divmod(12*GRAM[k],GRAM[i])
                        assert not rem
                        val=sum(a[0][r][t]*b[t][s]+b[r][t]*a[0][t][s] for t in BASIS[k])
                        mat=add(mat,add(T[i],T[k],-1),val*ratio*(4 if not side else -2))
                    assert mat==times(int(r==s),q)
                    seen+=16
    return seen



def seed():
    a=pencil()
    assert not any(ordinary(a))
    b=add(add(a[0],a[1]),add(a[2],a[3]))
    assert not any(map(any,mm(b,b)))
    assert all(b[i][j]!=0 for i,j,_ in COEFF)
    # The interior graph is strongly connected. At the two end vertices
    # the incoming images span and outgoing kernels meet trivially.
    for h in (b,tr(b)):
        path={2}
        while True:
            t={i for i in range(2,48) if any(h[i][j] for j in path)}
            if t<=path:break
            path.update(t)
        assert path==set(range(2,48))
        for i in (0,47):
            z=[[h[k][j] for k in BASIS[i]] for j in path]
            assert any(det(t) for t in combinations(z,2))
    # One change of an axial coefficient is detected on a returning block.
    count=returns(a)
    a[1]=times(2,a[1])
    try:returns(a)
    except AssertionError:pass
    else:raise AssertionError('scaled return not detected')
    return dict(pencil=[1,1,1,1],arrows=len(COEFF),verified_returns=count)


def kernel():
    # 10 A, 10 B in the original notation. W and F are real.
    z=times(0,I4)
    X=re(block(W,z,z,times(5,I4)),block(times(-2,W),z,z,z))
    Y=re(block(F,z,z,z),block(times(-2,F),z,z,z))
    a=add(X,Y,-1)
    b=add(X,Y)
    L=add(mm(re(U),a),b)
    M=add(a,mm(re(U),b),-1)
    h=eye(16)
    d=re(D8)
    assert mm(W,D)==mm(D,W)
    assert mm(F,D)==times(-1,mm(D,F))
    assert mm(tr(X),Y)==mm(tr(Y),X)
    assert add(mm(tr(X),X),mm(tr(Y),Y))==times(25,h)
    assert add(mm(tr(L),L),mm(tr(M),M))==times(100,h)
    assert mm(tr(L),M)==mm(tr(M),L)
    assert mm(d,L)==mm(M,d) and mm(d,M)==mm(L,d)
    G=integral(times(20,inv(M)))  # 2G
    R=integral(times(Q(1,10),mm(G,L)))   # 2R
    T0=integral(times(Q(1,10),mm(L,G)))
    assert mm(G,M)==times(20,h)
    assert T0==conjugate(T0) and T0==tr(T0)
    assert R==tr(R)
    assert mul(R,d,R)==times(4,d)
    assert mul(R,d,G)==times(2,mm(G,d))
    assert mul(tr(G),d,G)==times(2,add(mm(d,T0),mm(T0,d)))
    assert det(R)==2**16
    assert det(M)==det(L)==10**12
    sign=inertia(R)
    assert sign==(8,8)
    u=re(H)
    x=integral(times(Q(1,2),mul(tr(u),R,u)))
    y=integral(times(2,inv(conjugate(x))))
    assert abs(det(x))==256 and abs(det(y))==256
    # The factor two is needed in the inverse polarization on the dual.
    assert any(z%2 for row in y for z in row)
    return L,M,dict(real_signature=sign,det_norm='1/10000',
                    lattice_determinants=[det(x),det(y)],cover_index=1)


def inertia(a):
    # The exact diagonalization allows 2 by 2 blocks with zero diagonal.
    c=0
    d=0
    while a:
        i=next((j for j in range(len(a)) if a[j][j]),None)
        if i is None:
            v=next(j for j in range(len(a)) if a[0][j])
            u=eye(len(a))
            u[0][v]=1
            a=mul(u,a,tr(u))
            i=0
        p=a[i][i]
        c+=int(p>0)
        d+=int(p<0)
        a=[[z-Q(row[i]*a[i][k],p) for k,z in enumerate(row) if k!=i]
           for j,row in enumerate(a) if j!=i]
    return c,d


def pair(t):
    return add(times(12,W),mm(F,t),-1),add(times(12,F),mm(W,t))


def character():
    def minors(a):
        return [det([a[j] for j in idx]) for idx in combinations(r8,4)]
    def gram(u):
        return [[sum(x*y*w for x,y,w in zip(a,b,RANKS)) for a in zip(*u)] for b in zip(*u)]
    h=gram([minors(times(12,I4)+t) for t in T])
    z=gram([minors(x+y) for x,y in map(pair,T)])
    assert z==times(5**4,h)
    return len(h)**2


def corners(L,M):
    x=[r[:8] for r in L]
    y=[r[:8] for r in M]
    m=[]
    out=[]
    for i,j in product(VERT,repeat=2):
        a,b=pair(T[i])
        v=block(b,times(12,K),mm(tr(K),a),T[j])
        w=block(a,O4,O4,times(12,I4))
        d,z=adjugate(v)
        assert d==det(v)!=0
        p=add(times(d,U),mm(w,z),-2)
        assert p==tr(p)
        # 24 times Pi and its complement.
        u=block(T[i],O4,O4,T[j])
        r=add(times(12,I),u)
        k=add(times(12,I),u,-1)
        c=add(mm(x,r),mm(y,k))
        f=add(mm(x,k),mm(y,r),-1)
        W=mm(p,c[:8])+mm(p,c[8:])
        assert W==times(d,f)
        g=Q(d**2,24**16*5**4)
        a=10000*RANKS[i]*RANKS[j]*g
        assert a.denominator==1
        m.append(int(a))
        out.append(tuple(Q(p[g][h],d) for g,h in UPPER))
    assert sum(m)==290000 and gcd(*m)==1
    den=lcm(*(v.denominator for t in out for v in t))
    u=[tuple(int(v*den) for v in t) for t in out]
    assert len(set(u))==2304 and all(dot(m,v)==0 for v in zip(*u))
    assert rank_mod(u)==36 and den%1009
    assert min(row[0] for row in out)==-Q(27,2)
    assert max(row[0] for row in out)==Q(85,4)
    edges=[(i,j) for i,j in product(VERT,repeat=2) if rank_one(add(T[i],T[j],-1))]
    pairs=[(48*i+t,48*j+t) for i,j in edges for t in VERT]
    pairs+=[(48*t+i,48*t+j) for i,j in edges for t in VERT]
    def diff(i,j):
        return tuple(a-b for a,b in zip(u[i],u[j]))
    e=Counter(diff(*p) for p in pairs)
    assert sum(f==1 for f in e.values())==6144
    a,b=next(p for p in pairs if e[diff(*p)]==1)
    assert (a,b)==(22,70)
    q=diff(a,b)
    X=set(u)
    assert [i for i,row in enumerate(u) if tuple(x-y for x,y in zip(row,q)) in X]==[a]
    return dict(corners=len(X),total_rank=sum(m),gcd=gcd(*m),
                prime=1009,units=True,denominator=den,
                distinct_differences=len(e),unique=6144,step=[a,b],
                rank_mod_1009=36,min00='-27/2',max00='85/4')



def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    t=seed()
    L,M,k=kernel()
    z=corners(L,M)
    rec=dict(kernel=k,rotation=['IJ (XI+ZI+JJ)','JJ-XI','1+2i'],seed=t,
             products=character(),data=z,
             controls=['wrong normalization of one pencil coefficient',
                       'drop the factor two on the dual','negative symmetry test'])
    p=ROOT/'receipts/46_integral.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(rec,indent=2)+'\n')
    print('46 integral kernel passed',z['total_rank'],z['step'])


if __name__=='__main__':main()
