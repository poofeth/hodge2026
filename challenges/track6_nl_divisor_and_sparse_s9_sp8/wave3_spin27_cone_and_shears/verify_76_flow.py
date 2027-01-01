#!/usr/bin/env python3
"""Rank balances for the common inverse. All polynomial flows use fractions."""
from fractions import Fraction as Q
from pathlib import Path
from math import comb, factorial, prod
import json

ROOT = Path(__file__).resolve().parent
SITES = [(5,23),(5,30),(6,18),(7,8),(8,13),(8,23),(9,16),(10,10),
         (10,11),(10,13),(10,14),(10,18),(10,39),(11,10),(11,18),
         (11,26),(12,14),(13,19),(13,23),(14,5),(14,28)]


def profile(a, k):
    """F(u,v) of exponential covariance as coefficients in u^2,v^2."""
    d, w = (Q(a,10)-3)/2, Q(k*k,6480)
    F = [[Q(0)]*9 for _ in range(9)]
    for n in range(9):
        for j in range(9-n):
            z = w**(n+j)*d**j/(factorial(n)*factorial(j))
            z *= zn(n)
            for b in range(9-n-j):
                m = 8-n-b
                F[m-j][b] += z*comb(8-n,b)*prod(range(2*(m-j)+1,2*m+1))
    return F


def zn(n):
    return prod((16-2*i)*(24-2*i) for i in range(n))


def field(F):
    # Coefficients of u^(2a) v^(2b+1).
    return [(16-4*a-2*b)*F[a][b]+2*(b+1)*((F[a-1][b+1] if a else 0)-F[a][b+1])
            for b in range(8) for a in range(9-b)]


def solve(col):
    mat = [list(x)+[Q(0)] for x in zip(*col, strict=True)]
    m = len(col)
    mat.append([Q(1)]*(m+1))
    for k in range(m):
        j = next(j for j in range(k,len(mat)) if mat[j][k])
        mat[j],mat[k]=mat[k],mat[j]
        v = [x/mat[k][k] for x in mat[k]]
        for i,p in enumerate(mat):
            if i!=k and p[k]:
                mat[i] = [y-p[k]*x for x,y in zip(v,p)]
        mat[k] = v
    assert not any(any(row) for row in mat[m:])
    wt = [row[-1] for row in mat[:m]]
    assert min(wt)>0 and sum(wt)==1
    return wt


def inverse_z(F):
    out = []
    for n in range(17):
        # [x^(16-n)] sum_l F_l (x-1/2)^(16-2l) (x+1/2)^(2l)
        b = sum(row[0]*sum((-1)**a*comb(16-2*l,a)*comb(2*l,n-a)
                            for a in range(n+1)) for l,row in enumerate(F))/2**n
        if n%2:
            assert b==0
        else:
            out.append(b/zn(n//2))
    return [x/out[0] for x in out]


def rho(z):
    return 11*z[2]/(6*z[1]**2)


def polynomial(F):
    y = [2*row[1] for row in F]
    c = [(y[j]-(y[j-1] if j else 0)+(4*j-16)*row[0])/16
         for j,row in enumerate(F)]
    assert c.pop()==0
    return c


def balance_data():
    L = [profile(*x) for x in SITES]
    P = [polynomial(f) for f in L]
    for p,(a,k),f in zip(P,SITES,L,strict=True):
        assert p[-1]==1-(45+Q(a,10))*Q(k*k,6480)
        assert sum(p)==sum((Q(j,4)-1)*r[0] for j,r in enumerate(f))
        assert all(p)
        assert sum(x*y<0 for x,y in zip(p,p[1:]))==int(p[0]>0>p[-1])
    wt = solve([field(f) for f in L])
    F = [[sum(w*f[i][j] for f,w in zip(L,wt)) for j in range(9)] for i in range(9)]
    assert not any(field(F)) and not any(polynomial(F))
    Z = inverse_z(F)
    return P,wt,Z


def grade(P):
    return [[i for i,p in enumerate(P) if l<=sum(x>0 for x in p)<=h]
            for l,h in ((0,0),(1,2),(3,7),(8,8))]


def join(M,groups):
    """Strictly positive scalar flows on each complete consecutive bipartite graph."""
    edges={}
    for j in range(len(M[0])):
        cap = Q(0)
        for k,I in enumerate(groups):
            a = [M[i][j] for i in I]
            if k==0:
                b = [Q(0)]*len(I)
            elif k==len(groups)-1:
                b = a
            else:
                free = cap-sum(max(x,0) for x in a)
                assert free>0
                b = [max(x,0)+free/len(I) for x in a]
            assert sum(b)==cap
            if k>0:
                for i,x in zip(groups[k-1],supply,strict=True):
                    for t,y in zip(I,b,strict=True):
                        assert min(x,y)>0
                        edges.setdefault((i,t),[]).append(x*y/cap)
            supply = [y-x for x,y in zip(a,b)]
            cap = sum(supply)
        assert cap==0
    return edges


def valid(M,edges):
    div = [[Q(0)]*8 for _ in M]
    for (i,t),c in edges.items():
        if len(c)!=8 or min(c)<=0:
            return False
        for j,a in enumerate(c):
            div[i][j] -= a
            div[t][j] += a
    return div==M


def finite(x,d=16):
    return f'{float(x):.{d}g}'


def main():
    P,wt,Z = balance_data()
    assert Q(765749335591668,10**15)<rho(Z)<Q(765749335591669,10**15)
    assert rho([1,Q(1,80),Q(1,15360)])==Q(55,72)
    def passes(r):
        return Q(11,21)<=r<=1
    assert passes(rho(Z)) and not passes(2*rho(Z)) and not passes(rho(Z)/2)
    A,B,C,D=groups=grade(P)
    assert [len(g) for g in groups]==[8,4,4,5]
    assert [i for i,p in enumerate(P) if sum(p)*p[-1]<0]==[4,9,10,16]
    M = [[w*t for t in p] for p,w in zip(P,wt)]
    cap = -sum(sum(M[i]) for i in A)
    demand = sum(max(sum(M[i]),0) for i in B+C)
    assert 0<cap<demand
    edges = join(M,groups)
    assert len(edges)==68 and valid(M,edges)
    assert all(Q(32,10**11)<x<2 for c in edges.values() for x in c)
    edge = A[0],B[0]
    altered = {e:c.copy() for e,c in edges.items()}
    altered[edge][4]*=2
    assert not valid(M,altered)
    try:
        join(M,[A,B+C,D])
    except AssertionError:
        pass
    else:
        raise AssertionError('missed insufficient incoming capacity')
    out = dict(units='Input rank one. Columns numbered from zero.',
               rho=str(rho(Z)),rho_display=finite(rho(Z)),unit_axis_rho='55/72',
               normalized_Z_1=str(Z[1]),normalized_Z_2=str(Z[2]),
               columns=[dict(index=i, a=str(Q(a,10)), w=str(Q(k*k,6480)),
                             weights_in_increasing_even_degree=list(map(str,p)),
                             input=finite(p[-1]),at_one=finite(sum(p)),at_zero=finite(p[0]))
                        for i,((a,k),p) in enumerate(zip(SITES,P))],
               layers=groups,three_layer_source_cap_at_one=finite(cap),
               three_layer_required_at_one=finite(demand),arrows=len(edges),
               minimum_edge_coefficient=finite(min(min(v) for v in edges.values())),
               maximum_edge_coefficient=finite(max(max(v) for v in edges.values())),
               minimum_positive_rank=finite(min(wt)),
               check='All 168 divergence entries by fractions. Edge values displayed rounded.',
               flows={f'{i}>{j}':[finite(x) for x in c] for (i,j),c in edges.items()},
               rejected=['double fourth term','halve fourth term','merge inner layers',
                         'double one intermediate edge coefficient'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/76_flow.json').write_text(json.dumps(out,indent=2)+'\n')
    print('rho',finite(rho(Z)),'three grades',finite(cap),'<',finite(demand),
          'four grades',len(edges),'edges')


if __name__=='__main__':
    main()
