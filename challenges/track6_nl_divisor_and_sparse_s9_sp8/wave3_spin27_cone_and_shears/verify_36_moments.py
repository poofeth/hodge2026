#!/usr/bin/env python3
"""Exact first and second characters of the four-site transform."""
from itertools import permutations
from math import lcm, prod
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


# Reorder the two slots of each pair using (I,K).
J4=word('IJ')
P0=block(O4,I4,I4,O4)
Q0=block(O4,J4,tr(J4),O4)
R4=range(4)
U,V=20,72
DEN=45


def setup():
    g=block(I4,O4,O4,K)
    assert mm(g,mm(alt(P),tr(g)))==P0
    assert mm(g,mm(alt(Q5),tr(g)))==Q0
    assert all(RANKS[T.index(mm(K,mm(t,tr(K))))]==w for t,w in zip(T,RANKS))


def rotations():
    perm=set()
    for p in permutations(R4):
        for e in product((1,-1),repeat=3):
            u=[[(1,*e)[j]*I4[i][j] for j in R4] for i in p]
            for v in ((0,0,0,0),(1,1,1,1),(1,1,1,-1)):
                g=mm(add(times(2,I4),[[a*b for b in v] for a in v],-1),u)
                if mm(g,J4)!=mm(J4,g): continue
                assert mm(g,tr(g))==times(4,I4)
                a=tuple(T.index([[x//4 for x in row] for row in mm(g,mm(t,tr(g)))]) for t in T)
                assert [mm(g,mm(t,tr(g))) for t in T]==[times(4,T[i]) for i in a]
                assert [RANKS[i] for i in a]==RANKS
                perm.add(a)
    assert len(perm)==48
    assert all(tuple(x[i] for i in y) in perm for x,y in product(perm,repeat=2))
    return sorted(perm)


def orbits(group,prefix=(),order=1):
    if len(prefix)==4:
        yield prefix,order
        return
    if len(group)==1:
        for z in product(VERT,repeat=4-len(prefix)):
            yield prefix+z,order
        return
    unseen=set(VERT)
    while unseen:
        i=min(unseen)
        sphere={p[i] for p in group}
        assert sphere<=unseen
        unseen-=sphere
        yield from orbits([p for p in group if p[i]==i],prefix+(i,),order*len(sphere))


def basis(t):
    v=[]
    for s in (1,-1):
        for row in add(times(12,I4),t,s):
            if not any(row):continue
            z=[x//gcd(*row) for x in row]
            w=v+[z]
            if det(mm(w,tr(w))):
                v=w
        if s==1: k=len(v)
    assert len(v)==4 and det(v)
    assert mm(v,t)==[[a*(12 if i<k else -12) for a in row] for i,row in enumerate(v)]
    return v,k


B,L=map(list,zip(*(basis(t) for t in T)))
M=lcm(*(det(b)**2 for b in B))
weights=[w*M//det(v)**2 for w,v in zip(RANKS,B)]


def prepare():
    # H=(45/2) times the interaction in the eigenbases of the four sites.
    # Return the off-sign, derivative in Q, and same-sign derivatives in I.
    tables={}
    for i,j in product(VERT,repeat=2):
        a=mm(B[i],tr(B[j]))
        b=mm(B[i],mm(J4,tr(B[j])))
        for x,y in product((0,1),repeat=2):
            vals=[[] for _ in range(4)]
            for k in R4:
                p=1 if k<L[i] else -1
                # -p P Q - Q has coefficients (+p,-1,+1,-p) on J4.
                h=((p,-1),(1,-p))[x][y]
                g=(DEN-U)*p if x==y else -DEN-U
                f=DEN if x==y else DEN*p
                u=[];v=[];r=[];s=[]
                for l in R4:
                    q=1 if l<L[j] else -1
                    u.append(g*a[k][l]+V*h*b[k][l] if p!=q else 0)
                    v.append(DEN*h*b[k][l] if p!=q else 0)
                    r.append(f*a[k][l] if p==q==1 else 0)
                    s.append(f*a[k][l] if p==q==-1 else 0)
                for f0,y0 in zip(vals,(u,v,r,s)):
                    f0.append(y0)
            tables[x,y,i,j]=[vals[0],vals[1],add(vals[0],vals[2]),add(vals[0],vals[3])]
    return tables


def fill(tab,z,idx):
    i,j,k,l=z
    return block(tab[0,0,i,k][idx],tab[0,1,i,l][idx],
                 tab[1,0,j,k][idx],tab[1,1,j,l][idx])


def derivative(a,b):
    return sum(det(a[:i]+[row]+a[i+1:]) for i,row in enumerate(b) if any(row))


def test(tab):
    def direct(i,j):
        S=block(T[i],O4,O4,T[j])
        x=add(S,P0,12)
        y=add(mm(P0,S),I,-12)
        return mm(x,tr(block(B[i],O4,O4,B[j]))),mm(y,tr(block(B[i],O4,O4,B[j])))
    tests=0
    for t in range(54):
        z=tuple((t*a+b)%48 for a,b in [(1,0),(7,13),(11,23),(19,37)])
        x,y=direct(*z[:2])
        X,Y=direct(*z[2:])
        q=mm(tr(x),mm(Q0,X))
        r=mm(tr(x),X)
        a=add(add(times(U,mm(tr(x),Y)),mm(tr(y),X),DEN),q,V)
        h=fill(tab,z,0)
        assert a==times(288,h)
        assert times(DEN,q)==times(288,fill(tab,z,1))
        assert times(DEN,r)==times(288,add(add(fill(tab,z,2),fill(tab,z,3)),h,-2))
        k=sum(L[i] for i in z)
        if abs(k-8)==1:
            assert derivative(h,r)*DEN==288*det(fill(tab,z,2 if k>8 else 3))
        elif k!=8:
            assert not det(h) and not derivative(h,r)
        tests+=1
    return tests


def evaluate(tables,group):
    g0=g1=g2=gi=0
    hist=Counter()
    rows=0
    for z,o in orbits(group):
        n=sum(L[i] for i in z)
        hist[n]+=o
        rows+=1
        if abs(n-8)>1:continue
        w=o*prod(weights[i] for i in z)
        if n==8:
            a=fill(tables,z,0)
            d=det(a)
            q=derivative(a,fill(tables,z,1))
            g0+=w*d*d
            g1+=w*d*q
            g2+=w*q*q
        else:
            h=det(fill(tables,z,2 if n>8 else 3))
            gi+=w*h*h
    assert rows==113236 and sum(hist.values())==48**4
    total=Q(g0*2**16,(448*M)**4*DEN**16)
    mean=Q(g1,8*g0)
    base=Q(gi,192*g0)
    axial=Q(g2,64*g0)-mean**2
    deficit=3*base-axial
    assert 0<axial<base<deficit<mean**2
    assert Q(1248,10000)<deficit/mean**2<Q(1249,10000)
    # Dropping the unmatched terms loses the whole positive base.
    assert not Q(0,192*g0)==base
    record=dict(orbits=rows,counts=[hist[i] for i in range(17)],square_mass=total,
                normalized_mass=total*(Q(49,464)**2),mean_Q=mean,base=base,
                variance_Q=axial,deficit=deficit,ratio=axial/base,
                required_extra_rank_ratio=deficit/(mean**2-deficit),
                line_fraction=deficit/mean**2)
    return record


def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    setup()
    rotations0=rotations()
    tab=prepare()
    checks=test(tab)
    out=evaluate(tab,rotations0)
    out.update(order=len(rotations0),interaction_tests=checks,
               faults=['drop the terms of signature difference one',
                       'use raw second moment as centered variance'])
    assert out['variance_Q']+out['mean_Q']**2>3*out['base']
    p=ROOT/'receipts/36_moments.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,default=str,indent=2)+'\n')
    print('36 coupled moments passed',float(out['mean_Q']),float(out['base']),float(out['ratio']))


if __name__=='__main__':main()
