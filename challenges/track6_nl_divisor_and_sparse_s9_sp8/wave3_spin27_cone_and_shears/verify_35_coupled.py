#!/usr/bin/env python3
"""Check all rational four-site corners. Use a temporary C++ accelerator if available.
Run with --python for the equivalent direct Python loop.
"""
import shutil
import subprocess
import sys
import tempfile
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

I4=eye(4)
O4=times(0,I4)
D=add(add(times(3,word('XI')),word('ZI'),4),word('JJ'),5)
A=add(add(times(3,word('XI')),word('ZI'),4),word('JJ'),-5)
K=word('JX')
order=[2*i+j for j in range(2) for i in range(4)]


def block(a,b,c,d):
    return [x+y for x,y in zip(a,b)]+[x+y for x,y in zip(c,d)]


def alt(a):
    return [[a[i][j] for j in order] for i in order]


MOD = 1000000007
N = len(T)**2
U = alt(Q5)
P0 = alt(P)
D8 = block(D,O4,O4,D)
A8 = alt(add(add(times(7,C[0]),C[1]),C[2],-5))
G = add(times(5,I),mm(P0,A8),4)  # 35 times the rotation
O8 = times(0,I)


def flat(x):
    return tuple(v for row in x for v in row)


def corank(x):
    y = [list(row) for row in x]
    k = 0
    for j in range(len(y[0])):
        i = next((i for i in range(k,len(y)) if y[i][j]),None)
        if i is None:
            continue
        y[k],y[i] = y[i],y[k]
        for i in range(k+1,len(y)):
            u,v = y[k][j],y[i][j]
            if v:
                f = [u*b-v*a for a,b in zip(y[k],y[i])]
                g = gcd(*f) or 1
                y[i] = [q//g for q in f]
        k += 1
    return len(y[0])-k


def stacks(x,rot):
    # x = 12 S, rot = 35 G. Columns are (12 X,12 Y).
    X = add(x,P0,12)
    Y = add(mm(P0,x),I,-12)
    assert mm(tr(X),Y) == mm(tr(Y),X)
    assert add(mm(tr(X),X),mm(tr(Y),Y)) == times(576,I)
    B = mm(rot,X)
    a = tr(X+Y)
    b = add(times(20,mm(rot,Y)),mm(U,B),72)+times(45,B)
    return a,b,corank(X)


def prepare():
    assert len(T) == 48 and sum(RANKS) == 448
    assert mm(G,tr(G)) == times(35**2,I) and mm(G,U) == mm(U,G)
    assert mm(D8,G) == mm(G,D8)
    for h in (P0,U,A8):
        assert mm(h,D8) == times(-1,mm(D8,h))
    # With the third sign changed the off-diagonal twists anticommute.
    assert mm(D8,G) != times(-1,mm(G,D8))
    assert mm(A8,A8) == times(75,I)
    assert all(mm(t,t) == times(144,I4) for t in T)
    perm = [T.index(mm(K,mm(t,tr(K)))) for t in T]
    assert sorted(perm) == list(VERT) and [RANKS[j] for j in perm] == RANKS
    src = [block(x,O4,O4,y) for x in T for y in T]
    a,b,d = map(list,zip(*(stacks(x,G) for x in src)))
    assert max(abs(g) for t in a for g in flat(t)) <= 24
    assert max(abs(g) for t in b for g in flat(t)) <= 10**6
    assert Counter(d) == dict(enumerate([368,864,736,288,48]))
    edges = []
    for i,j in product(VERT,repeat=2):
        assert d[48*i+j] == corank(add(T[i],T[perm[j]],-1))
        if d[48*i+j] == 3:
            edges.append((48*i+j,48*perm[j]+j,48*i+perm.index(i)))
    assert len(edges)==288 and all(d[i]==d[j]==4 and i!=j for _,i,j in edges)
    assert all(d[48*i+j]==4 if i==perm[j] else d[48*i+j]<4
               for i,j in product(VERT,repeat=2))
    assert len({(i,j) for _,i,j in edges}) == 288
    # Two matched kernels intersect in the unrotated product.
    i = d.index(4)
    assert det(mm(a[i],stacks(src[i],times(35,I))[1])) == 0
    assert det(mm(a[i],b[i])) != 0
    return a,b,d,edges,src


def check_schur(a,b,d,src):
    # Integer version of the full 24 by 24 matrix.
    # The right diagonal also involves 35^2, so use a common multiple.
    c = 2*9*5*35**2*12
    B = times(c*2//(3*35),G)
    W = add(add(times(c//2,P0),mm(G,mm(P0,tr(G))),2*c//(9*35**2)),U,4*c//5)
    F = times(c,I)
    Z = O8
    H = times(-1,D8)
    E = [u+v+w for x,y,z in ((D8,Z,Z),(Z,D8,Z),(Z,Z,H))
         for u,v,w in zip(x,y,z)]
    def M(x,y):
        return [u+v+w for p,q,r in ((x,Z,F),(Z,y,tr(B)),(F,B,W))
                for u,v,w in zip(p,q,r)]
    assert add(mm(M(Z,Z),E),mm(E,M(Z,Z))) == times(0,E)
    for i,j in product(map(d.index,range(5)),repeat=2):
        x,y = (times(c//12,add(src[ii],P0,12)) for ii in (i,j))
        g = M(x,y)
        m = det(g)
        k = det(mm(a[i],b[j]))
        assert m and m*(2*12*12*35*45)**8 == k*c**24
        # Complementary principal rank including the singular cases.
        assert corank([row[:16] for row in g[:16]]) == d[i]+d[j]
    return 25


def python_check(a,b):
    # Exact singularity implies singularity modulo MOD.
    count = 0
    v = [tr(y) for y in b]
    for x in a:
        for z in v:
            m = [[dot(p,q)%MOD for q in z] for p in x]
            for k in r8:
                r = next((i for i in range(k,8) if m[i][k]),None)
                if r is None:
                    count += 1
                    break
                m[r],m[k] = m[k],m[r]
                for i in range(k+1,8):
                    for j in range(k+1,8):
                        m[i][j]=(m[k][k]*m[i][j]-m[i][k]*m[k][j])%MOD
    return count


FAST = r"""
#include <cstdint>
#include <cstdio>
#include <utility>
#include <vector>
using i64 = long long;
constexpr int p=1000000007;
inline int mod(i64 a) {return ((a%p)+p)%p;}
int main() {
 int n;
 if (scanf("%d",&n)!=1 || n<1 || n>2304) return 2;
 std::vector<int> buf(2*n*128);
 for (auto& v:buf) if (scanf("%d",&v)!=1 || v>1000000 || v< -1000000) return 3;
 int count=0;
 for (int i=0;i<n;i++) for (int j=0;j<n;j++){
    const int *x=buf.data()+i*128, *y=buf.data()+(n+j)*128;
    int a[8][8];
    for (int u=0;u<8;u++) for (int v=0;v<8;v++){
       i64 t=0;
       for (int k=0;k<16;k++) t+=i64(x[16*u+k])*y[8*k+v];
       a[u][v]=mod(t);
    }
    for (int k=0;k<8;k++) {
       int r=k;
       while (r<8 && !a[r][k]) r++;
       if (r==8) {count++; break;}
       if (r!=k) for (int j=k;j<8;j++) std::swap(a[k][j],a[r][j]);
       for (int i=k+1;i<8;i++) for (int j=k+1;j<8;j++)
          a[i][j]=mod(i64(a[k][k])*a[i][j]-i64(a[i][k])*a[k][j]);
    }
 }
 printf("%d\n", count);
}
"""


def full_check(a,b):
    assert len(a)==len(b)==N
    # Deliberate zero rows force exactly 2n-1 failures in a small test.
    idx=[0,1,2,6,19,28,39,45,62,1729,2302,2303]
    t=[a[i] for i in idx]
    v=[b[i] for i in idx]
    t[0]=times(0,t[0])
    v[-1]=times(0,v[-1])
    expected=python_check(t,v)
    assert expected==2*len(t)-1
    compiler=shutil.which('c++')
    if compiler is None or '--python' in sys.argv:
        return python_check(a,b),expected
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/'test.cpp'
        exe=path.with_suffix('')
        path.write_text(FAST)
        subprocess.run([compiler,'-std=c++14','-O3',str(path),'-o',str(exe)],check=True)
        def run(x,y):
            stream=str(len(x))+'\n'+'\n'.join(' '.join(map(str,flat(z))) for z in x+y)
            return int(subprocess.check_output([str(exe)],input=stream,text=True))
        assert run(t,v)==expected
        return run(a,b),expected


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    a,b,d,edges,src=prepare()
    tests=check_schur(a,b,d,src)
    n,faults=full_check(a,b)
    assert n==0
    hist=Counter(d)
    ranks=[sum(x*y for i,x in hist.items() for j,y in hist.items() if i+j==8-k)
           for k in range(9)]
    assert sum(ranks)==48**4 and ranks[:2]==[2304,27648]
    rec=dict(direction=[3,4,5],mix_axis=[7,1,-5],cos='1/7',u='4/9',s='8/5',
             modulus=MOD,corner_count=sum(ranks),singular_mod_prime=n,
             schur_checks=tests,corank_counts=[hist[i] for i in range(5)],
             ranks_before_centering=ranks,matched_steps=len(edges),
             vertical_incidence_count=2*ranks[1],
             controls=['same generator sign on auxiliary block','unrotated matched pair',
                       'zero row and column families in accelerated test'],
             planted_failures=faults)
    path=ROOT/'receipts/35_coupled.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(rec,indent=2)+'\n')
    print('35 coupled four-site transform passed',sum(ranks),ranks[:2])


if __name__=='__main__':
    main()
