#!/usr/bin/env python3
"""Exact line-axis packets in the regular critical system."""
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
D=add(add(times(3,word('XI')),word('ZI'),4),word('JJ'),5)
A=add(add(times(3,word('XI')),word('ZI'),4),word('JJ'),-5)
K=word('JX')
order=[2*i+j for j in range(2) for i in range(4)]


def block(a,b,c,d):
    return [x+y for x,y in zip(a,b)]+[x+y for x,y in zip(c,d)]


def alt(a):
    return [[a[i][j] for j in order] for i in order]


def stack(v,axis=A):
    # v is 12 times the original reflection. The fractional linear
    # image is L^{-1} M, where t=2/5. All rows are multiplied by 60.
    return add(times(5,v),axis,-24),add(times(60,I4),mm(v,axis),2)


COLOR=[alt(word(t)) for t in ('III','IIJ','IJX','IJZ')]
P0=alt(P)
Q0=alt(Q5)
D8=block(D,O4,O4,D)


def corner(i,j):
    L,M=stack(T[i])
    y=block(M,mm(L,K),times(60,tr(K)),times(5,T[j]))
    b=block(L,O4,O4,times(60,I4))
    d,r=adjugate(y)
    assert d==det(y)!=0
    return times(Q(1,d),add(times(d,P0),mm(r,b),-2))


def projector():
    op=[]
    assert tr(P0)==P0 and tr(Q0)==Q0
    assert times(-1,Q0)==alt(mm(C[0],mm(C[1],mm(C[2],C[3])))) or (
        Q0==alt(mm(C[0],mm(C[1],mm(C[2],C[3])))))
    for v,a,b in product(COLOR,range(2),range(2)):
        g=mm(P0 if a else I,mm(Q0 if b else I,v))
        sg=(-1)**a
        assert mm(g,tr(g))==I
        assert mm(g,mm(D8,tr(g)))==times((-1)**(a+b),D8)
        assert mm(g,mm(Q0,tr(g)))==times(sg,Q0)
        op.append((sg,g))
    def apply(x,op=op):
        y=times(0,I)
        for sg,g in op:
            y=add(y,mm(g,mm(x,tr(g))),sg)
        return y
    tests=0
    for z in product('IXJZ',repeat=3):
        if z.count('J')%2:continue
        x=alt(word(z))
        assert apply(x)==times(2*inner(x,Q0),Q0)
        tests+=1
    assert tests==36
    assert apply(Q0,[(1,g) for sg,g in op])==times(0,I)
    assert apply(Q0,op[:-1])!=times(16,Q0)
    # Each color and P permutes the original weighted input.
    idx={tuple(s):w for s,w in zip(REFLECTIONS,RANKS)}
    for g in COLOR+[P0]:
        assert mm(P0,g)==mm(g,P0)
        for a in (0,4):
            b=0 if any(g[a][:4]) else 4
            h=[row[b:b+4] for row in g[a:a+4]]
            assert mm(h,tr(h))==I4
            for t,w in zip(T,RANKS):
                assert idx[tuple(sum(mm(h,mm(t,tr(h))),[]))]==w
    # At all unrotated involutions P X=X S, P Y=-Y S, also at nonregular X.
    for i,j in product(VERT,repeat=2):
        s=block(T[i],O4,O4,T[j])
        x=add(s,P0,12)
        y=add(mm(P0,s),I,-12)
        assert mm(x,s)==times(12,mm(P0,x))
        assert mm(y,s)==times(-12,mm(P0,y))
    return apply


def rank_one(x):
    i,j=next(((i,j) for i,row in enumerate(x) for j,v in enumerate(row) if v),(-1,-1))
    return i!=-1 and all(x[i][j]*s==row[j]*x[i][k] for row in x for k,s in enumerate(row))


def packets():
    p=projector()
    cases=[]
    for i,j,w in [(0,0,0),(1,5,9),(3,12,-9)]:
        v=corner(i,j)
        assert p(v)==times(w,Q0)
        m=0
        for t in VERT:
            for x,y in ((t,j),(i,t)):
                if not rank_one(add(T[i if x!=i else j],T[t],-1)):continue
                if x==i and y==j:continue
                q=corner(x,y)
                assert rank_one(add(v,q,-1))
                m+=1
        expected=24 if w==0 else 12
        assert m==expected
        cases.append(dict(site=[i,j],Q_coefficient=w,incident_in_one_copy=m,
                          incident_in_packet=16*m))
    return cases


def balance():
    t=16
    single=-3712
    same=-9984
    other=4992
    c=3*t
    a=c*single+c*(c-1)//2*same
    b=c*single+3*t*(t-1)//2*same+3*t*t*other
    assert a<0<b and Q(b,b-a)==Q(10,117*t)
    assert a*10+b*(117*t-10)==0
    assert a*10+b*107!=0
    w=t*Q(33,116)
    d=t*Q(21,29)
    h=t*Q(-73,26912)
    x=Q(1,22)
    y=Q(12,5)
    assert -2*h/(w*w*x*x)==Q(73,36)
    assert d/(y*y)==Q(175,87)
    n=330
    assert (n*x).denominator==(n*y/9).denominator==1
    assert 3*(n*n-5*n*x)>n*n+8*n*y/9
    assert (110*y/9).denominator!=1
    for i,j in product(range(-5,6),range(-8,9)):
        m=n*n+i*n*x
        k=j*n*y
        assert m.denominator==k.denominator==1
        for l in (-n*n,-1,0,1,n*n):
            z=l-k/9
            assert z.denominator==1 and abs(z)<3*m
            assert 9*z+k==9*l
    return dict(packet_size=t,mixture_scores_over_5887=[a,b],
                counts=[5,931],W=str(w),D=str(d),log_Z2=str(h),
                count_step=str(x),shift_step=str(y),scale_period=n,
                threshold_capacity_check=11*17*5)


def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    z=dict(packets=packets(),balance=balance(),linear_checks=36,
           controls=['omit elliptic signs','omit one copy','retain old weights',
                     'denominator clearing misses the factor three'])
    p=ROOT/'receipts/38_packets.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(z,indent=2)+'\n')
    print('38 packets passed',z['balance'])


if __name__=='__main__':main()
