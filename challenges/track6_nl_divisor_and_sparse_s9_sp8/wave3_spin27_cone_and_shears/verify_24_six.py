#!/usr/bin/env python3
"""Critical integral transform. Rebuild the obstruction transfer, verify
the extra direction term by term on the 2,304 inputs and recompute the
degree-two character with all singular contributions. No dependencies.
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
T = [[r[j:j+4] for j in range(0,16,4)] for r in REFLECTIONS]
VERT = range(48)
P,Q5=C[3:5]
I16=eye(16)
Z16=times(0,I16)
W=word('ZJXJ')
R=times(2,W)
D=times(2,I16)
G=[word(s) for s in ('ZIII','IIII','XXII','XZII','XJJI','XJXJ','XJZJ')]


def op(a,b):
    return add(mm(a,b),mm(b,a),-1)


def block(x,y,u,v):
    return [a+b for a,b in zip(x,y)]+[a+b for a,b in zip(u,v)]


def setup(g):
    # Set common curvature normalization to one. Store four times the bivector.
    k=op(g,W)
    assert all(x%2==0 for row in k for x in row)
    h=[[x//2 for x in row] for row in k]     # twice bivector
    b=add(g,mm(h,W),-1)
    beta=add(op(g,R),times(2,mm(mm(W,h),W)))
    assert tr(h)==times(-1,h)
    assert add(add(mm(tr(b),R),mm(R,b),-1),mm(mm(W,h),W),-2)==beta
    # Compute the entire 32-square kernel expression, including mixed terms.
    a=block(b,Z16,Z16,g)
    m=block(R,D,D,W)
    z=block(h,Z16,Z16,Z16)
    base=times(2,add(mm(tr(a),m),mm(m,a),-1))
    res=add(base,mm(mm(m,z),m),-1)
    assert res==block(times(2,beta),Z16,Z16,Z16)
    if h!=Z16:
        assert add(base,mm(mm(m,z),m))!=res
    return b,h,beta


def product_sparse(a,b):
    # The first matrix is a signed permutation.
    return [[s*x for x in b[j]] for j,s in a]


def action():
    assert mm(W,W)==I16 and all(tr(g)==g for g in G)
    aa=list(map(setup,G))
    for i,(b,k,c) in enumerate(aa):
        if i==5:
            assert b==Z16 and k==mm(G[i],W) and c==times(2,k)
        else:
            assert b==G[i] and k==c==Z16
    sp=[[(next((j,s) for j,s in enumerate(row) if s)) for row in g] for g in G]
    assert all(sum(bool(s) for s in row)==1 for g in G for row in g)
    # Precompute autocorrelations of the D4 inputs.  Matrix s stands for
    # 12 times S, and e for 6 times the slope E=2 H tensor S.
    stats=[0]*7
    nonzero=[0]*7
    h=aa[5][1]
    poison=0
    for p,q in product(T,repeat=2):
        s=[[0 if i%2!=j%2 else (q if i%2 else p)[i//2][j//2] for j in r8] for i in r8]
        assert mm(s,s)==times(144,I)
        e=block(s,times(0,I),times(0,I),times(-1,s))
        # The K contribution is beta + E k E / 2. Check also singular s+12P.
        v=mm(mm(e,h),e)
        assert v==times(-72,aa[5][2])
        assert v!=Z16
        stats[5]+=1
        for i in (0,1,2,3,4,6):
            g=G[i]
            a=product_sparse(sp[i],e)
            comm=add(a,tr(a),-1)
            if i<2:
                assert comm==Z16
            else:
                c=C[i-2]
                # g=X tensor c, so [g,e] has top-right block -{c,s}.
                m=add(mm(c,s),mm(s,c))
                assert comm==block(times(0,I),times(-1,m),m,times(0,I))
                if i!=6:
                    assert not any(m[j][k] for j,k in product(r8,repeat=2) if (j^k)&1)
                else:
                    poison+=int(any(m[j][k] for j,k in product(r8,repeat=2) if (j^k)&1))
            nonzero[i]+=int(comm!=Z16)
            stats[i]+=1
    assert stats==[2304]*7 and nonzero[5]==0 and nonzero[6]==poison>0
    assert mm(h,h)==times(-1,I16)
    assert aa[5][2]!=Z16 and mm(W,G[6])==mm(G[6],W)
    return dict(polarized_inputs=7,kernel_checks=7*32**2,corner_counts=stats,
                residual_nonzeros=nonzero,mixed_unhandled_seventh=poison,
                additional_axis='XJXJ',twice_bivector='-JIII',beta='-2 JIII')


def char():
    # Independently use direct determinants of all 7 by 7 submatrices.
    axes=[''.join(v) for v in product('IXJZ',repeat=3) if v.count('J')%2==0]
    mats=[word(v) for v in axes]
    rows=[[(i,j,u[i][j]) for i,j in product(r8,repeat=2) if u[i][j]] for u in mats]
    ranks=[9 if any(abs(x)==8 for x in r)
           else 16 if sum(r[i] for i in (0,5,10,15))==0 else 8 for r in REFLECTIONS]
    assert sum(ranks)==448
    mass=0
    cov=Counter()
    first=Counter()
    special=0
    for i,j in product(VERT,repeat=2):
        s=[[0 if (k^l)&1 else T[i if k%2==0 else j][k//2][l//2] for l in r8] for k in r8]
        a=add(s,P,12)
        d=det(a)
        def adj(k,l):
            return (-1)**(k+l)*det([[x for r,x in enumerate(row) if r!=k]
                                     for t,row in enumerate(a) if t!=l])
        # M/d = P - 2(s/12+P)^(-1)
        M=[[d*P[k][l]-24*adj(k,l) for l in r8] for k in r8]
        assert tr(M)==M and mm(M,a)==add(times(d,mm(P,a)),I,-24*d)
        wt=ranks[i]*ranks[j]
        mass+=wt*d*d
        w=[sum(t*M[k][l] for k,l,t in g) for g in rows]
        if not d:
            special+=wt*w[0]**2
        for x,r in enumerate(w):
            if r:
                first[x]+=wt*r*d
                for y,t in enumerate(w):
                    cov[x,y]+=wt*r*t
    assert not any(first.values()) and cov[0,0]==special>0
    rank=Q(mass*2**16,12**16)
    u=rank*Q(11,116)
    gap=rank*Q(28,116)
    high=('III','XII','ZII','JJI','JXJ','JZJ')
    missing=axes.index('JZJ')
    for i,j in product(range(36),repeat=2):
        val=rank*Q(cov[i,j],64*mass)
        target=u*(3 if axes[i] in high else 1) if i==j else 0
        assert val+(gap if i==j==missing else 0)==target
    assert rank==2**28*464 and u==11*2**30 and gap==28*2**30
    assert 28*(2**15)**2==gap and 26*(2**15)**2!=gap
    assert 27*(2**15)**2!=gap
    # Cross tests. Relative slope for neutral +-m Q is proportional to
    # S + ((m^2-1) P + 2m Q)/(m^2+1), an involution in the opposite block.
    cross=[]
    for m in (2**15,-2**15):
        b=add(times(m*m-1,P),Q5,2*m)
        assert mm(b,b)==times((m*m+1)**2,I)
        assert all(not b[i][j] for i,j in product(r8, repeat=2) if not (i^j)&1)
        sub=[[b[2*i][2*j+1] for j in range(4)] for i in range(4)]
        assert abs(det(sub))==(m*m+1)**4
        assert mm(add(W,word('ZJZJ'),-m),add(W,word('ZJZJ'),-m))==times(1+m*m,I16)
        cross.append(dict(slope=m,off_diagonal_determinant=str(det(sub)),rank_floor=4))
    assert all(op(g,word('ZJZJ'))==Z16 for g in G[:6])
    assert op(G[6],word('ZJZJ'))!=Z16
    return dict(rank=int(rank),rank_with_lines=int(rank)+28,ch2_Z=int(u),missing_square_coefficient=int(gap),
                norm_of_line_slope=2**15,opposite_pairs=14,cross=cross,
                full_rank_lost_variance=str(Q(special,cov[0,0])),covariance_entries=36**2)


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    a=action()
    z=char()
    o=dict(obstruction_transfer=a,integrated_character=z,
           graph_dimension=6,seventh_invariant=False,
           controls=['wrong right action sign','quadratic term omitted',
                     'seventh direction inserted','singular adjugates removed',
                     'one or two neutral lines removed'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/24_six.json').write_text(json.dumps(o,indent=2)+'\n')
    print('24 critical transform passed',a['residual_nonzeros'],z['ch2_Z'])


if __name__=='__main__':
    main()
