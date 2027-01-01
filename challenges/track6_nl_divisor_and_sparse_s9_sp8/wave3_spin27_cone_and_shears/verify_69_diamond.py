#!/usr/bin/env python3
"""An exact 45-degree flag diamond with no jumps and a curved minimal-rank version."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent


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


def inverse(m):
    n=len(m)
    a=[[Q(x)for x in r+s] for r,s in zip(m,eye(n))]
    d=Q(1)
    for i in range(n):
        j=next(j for j in range(i,n) if a[j][i])
        if i!=j:
            a[i],a[j]=a[j],a[i]
            d=-d
        t=a[i][i]
        d*=t
        a[i]=[x/t for x in a[i]]
        for j in range(n):
            if i!=j:a[j]=[x-a[j][i]*y for x,y in zip(a[j],a[i])]
    ans=[r[n:] for r in a]
    assert mm(m,ans)==eye(n)
    return ans,d


def block(a,b,c,d):
    return [x+y for x,y in zip(a,b)]+[x+y for x,y in zip(c,d)]


def gauss(a,b):
    return block(a,times(-1,b),b,a)


def integ(a):
    return all(Q(x).denominator==1 for r in a for x in r)


def star(a):
    return mm(mm(conj,a),conj)


I=eye(2)
O=times(0,I)
X=[[0,1],[1,0]]
Z=[[1,0],[0,-1]]
C=add(Z,X,-1)
J=[[0,1],[-1,0]]
conj=block(I,O,O,times(-1,I))
D=gauss([[-1,1],[1,-1]],[[0,0],[0,-2]])
gamma=times(Q(1,2),gauss(times(-1,I),I))
R=times(Q(1,2),gauss([[2,1],[0,1]],[[0,-1],[0,-1]]))
B=mm(D,star(tr(R)))
Y=mm(gamma,B)
corners=[(0,0),(1,0),(0,1),(1,1)]
S=[times(-1,I),Z,X,I]
mu=times(Q(1,3),add(Z,X))


def main():
    assert mm(C,mu)==times(-1,mm(mu,C))
    assert all(mm(s,s)==I for s in S)
    tables=[]
    for a,b in [(1,1),(2,0)]:
        t=a*a+b*b
        L=gauss([[1,-1],[0,a]],[[0,0],[0,b]])
        invL,detL=inverse(L)
        assert t==detL
        A=mm(tr(invL),star(B))
        assert integ(times(2,A)) and integ(times(2,Y))
        totals=[]
        base=None
        squares=[]
        for (j,k),s in zip(corners,S):
            e=[[2*j,0],[0,2*k]]
            F=add(D,gauss(e,O))
            N=mm(F,invL)
            assert integ(N)
            inv,r=inverse(N)
            totals.append(int(r))
            assert integ(times(2,mm(inv,Y))) and integ(times(2,mm(tr(inv),A)))
            # Lower-left block after negative inverse and the two pullbacks.
            slope=times(-4,mm(mm(tr(Y),tr(inv)),A))
            if base is None:base=slope
            slope=add(add(slope,base,-1),eye(4),-2)
            assert slope==times(2,gauss(s,O))
            # The Fourier image of each return is along B^t F^{-1} e_i.
            w=mm(star(tr(B)),inverse(F)[0])
            parts=[]
            for i in range(2):
                e=times(0,I)
                e[i][i]=1
                h=mm(mm(w,gauss(e,O)),tr(w))
                assert h==gauss([row[:2] for row in h[:2]],O)
                parts.append([row[:2]for row in h[:2]])
            u=add(times(-4*(-1)**j,parts[0]),parts[1],4*(-1)**k)
            assert u==add(mm(C,s),mm(s,C))
            squares.append([[str(x)for x in row]for row in u])
        assert totals==[(4//t)*w for w in (1,2,2,1)]
        raw=times(0,I)
        for s,r in zip(S,totals):
            raw=add(raw,s,r)
        assert raw==times(sum(totals),mu)
        assert integ(base) and integ(times(36,mu)) and not integ(times(4,mu))
        tables.append(dict(lambda_pair=[a,b],surface_dimension=4//t,ranks=totals,
                            curved_returns=squares))
    # Each direction can be projected to an eigenline of an order-two
    # translation on the two-dimensional surface space. Avoid all of them.
    forward=[1,2]
    reverse=[-2,1]
    assert dot(forward,reverse)==0 and dot(forward,forward)>0
    for m in (X,Z,J):
        w=mm(m,tr([forward]))
        assert forward[0]*w[1][0]!=forward[1]*w[0][0]
    assert dot([1],[1])==1
    signed=[]
    for changed in (False,True):
        def coeff(c,i):
            return -1 if changed and i==0 and not c[1] else 1
        def path(c,i):
            d=list(c)
            d[i]=1-d[i]
            return (-1)**(1-i)*coeff(c,i)*coeff(d,1-i)
        signed.append([path(c,0)+path(c,1) for c in corners])
    assert not any(signed[0]) and all(abs(x)==2 for x in signed[1])
    ranks=[1,2,2,1]
    def test(c):
        y=0
        for s,n in zip(S,ranks):
            m=add(s,mu,-1)
            h=add(mm(c,m),mm(m,c))
            y+=n*(inner(h,h)-inner(h,I)**2)
        return y
    q=[test(c)for c in (I,Z,X,C,add(Z,X))]
    assert q[0]>0 and q[3]==0 and q[4]>0
    shifted=[add(s,mu,-1)for s in S]
    assert all(inverse(m)[1]!=0 for m in shifted)
    out=dict(systems=tables,unshifted_scale=4,centered_scale=36,
          pairing_checks=dict(forward=forward,dual=reverse),mixed_twosteps=signed[0],
          gram_tests_I_Z_X_ZminusX_ZplusX=[str(x) for x in q],
          rejected=dict(sign_changed=signed[1],rank_one_nonzero_return=1,
                        same_label_return=dot(forward,forward),centering_at_4=False))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/69_diamond.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':
    main()
