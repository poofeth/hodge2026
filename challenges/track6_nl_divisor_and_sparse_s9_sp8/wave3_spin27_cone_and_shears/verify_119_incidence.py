#!/usr/bin/env python3
"""Opposite edge returns at the critical inverse. Uses only the standard library."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement as cw, product
from collections import defaultdict
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
I=range(4)
J=range(8)
Y=list(product(I,repeat=2))


def e(i,n=4):
    return tuple(int(i==j) for j in range(n))


def add(a,b,c=1):
    assert len(a)==len(b)
    return tuple(x+c*y for x,y in zip(a,b))


def mul(c,x):
    return tuple(c*y for y in x)


def matadd(a,b,c=1):
    return tuple(add(x,y,c) for x,y in zip(a,b))


def mm(a,b):
    return tuple(tuple(sum(x*y for x,y in zip(r,s)) for s in zip(*b)) for r in a)


def mv(a,b):
    return tuple(sum(x*y for x,y in zip(r,b)) for r in a)


def tr(a):
    return tuple(zip(*a))


def outer(a,b):
    return tuple(mul(x,b) for x in a)


def reduce_matrix(a):
    n=len(a)
    t=[list(map(Q,row+e(i,n))) for i,row in enumerate(a)]
    d=1
    for j in range(n):
        k=next((i for i in range(j,n) if t[i][j]),None)
        if k is None:return 0,None
        if k!=j:
            d=-d;t[j],t[k]=t[k],t[j]
        v=t[j][j];d*=v
        t[j]=mul(1/v,t[j])
        for i in range(n):
            if i!=j and t[i][j]:t[i]=add(t[i],t[j],-t[i][j])
    return d,tuple(tuple(r[n:]) for r in t)


def qmat(p):
    def left(j):
        return p^j, 1 if p*j==0 or (p-j)%3==2 else -1
    return tr(tuple(mul(s,e(i)) for i,s in map(left,I)))


C=tuple(qmat(i) for i in I)
P=tuple(mul(1 if i<4 else -1,e(i,8)) for i in J)
Unit=tuple(e(i,8) for i in J)


def eight(c):
    return tuple((0,)*4+row for row in c)+tuple(row+(0,)*4 for row in tr(c))


def geom(transposed):
    k=(Q(1,3),Q(-2,3),Q(2,3),0)
    K=(0,)*4+k if transposed else k+(0,)*4
    base=((1,2,-1,0),(1,2,0,1),(-1,0,3,2),(0,1,1,0))
    samples=[]
    for i in range(-1,4):
        a=matadd(base,outer(k,e(i)))
        if transposed:a=tr(a)
        x=mv(a if transposed else tr(a),k)
        Xx=x+(0,)*4 if transposed else (0,)*4+x
        v=tuple(mul(Q(1,2),r) for r in matadd(P,eight(a)))
        dv,X=reduce_matrix(v);d=1/dv
        s=matadd(X,P,-1)
        assert mm(s,s)==Unit and reduce_matrix(X)[0]==d
        u=mv(X,K);delta=mv((K,),u)[0]
        z=matadd(X,outer(u,u),-1/delta)
        sz=matadd(z,P,-1)
        assert mm(sz,sz)==Unit and mv(z,K)==(0,)*8
        ds=reduce_matrix(matadd(z,outer(K,K)))[0]
        assert d==delta*ds and d and ds
        assert u==mul(delta,add(K,mv(z,Xx),Q(-1,2)))
        if samples:assert z==samples[0][0] and ds==samples[0][1]
        # Cyclic trace uses the same adjugate-vector at both endpoints.
        for t in (Q(2,5),Q(1,29)):
            w,inv=reduce_matrix(matadd(z,P,t))
            b,jv=reduce_matrix(matadd(X,P,t))
            assert w and b and mul(w,mv(inv,u))==mul(b,mv(jv,u))
        samples.append((z,ds,d,u,delta,x))
    mass=ds*ds*7
    neg=0
    for c in C:
        y=mv(c if transposed else tr(c),k)
        phi=mul(2*mass,(-sum(y),)+y)
        assert sum(phi)==0
        goal=mul(7,mv(z,mv(eight(c),K)))
        def left(h):
            row=(0,)*8
            for w,(_,_,d,u,delta,x) in zip(h,samples):row=add(row,u,-w*delta/(d*d))
            return row
        assert left(phi)==goal and any(goal)
        assert left(mul(-1,phi))!=goal and left(add(phi,e(2,5)))!=goal
        neg+=2
    return dict(samples=len(samples),orient='column' if transposed else 'row',
                adjugate_checks=10,matched=4,rejected=neg)


class Rows:
    def __init__(self,keys,p=1009):
        self.keys=keys
        self.ind={k:i for i,k in enumerate(keys)}
        self.p=p
        self.basis={}
        self.count=0
    def push(self,row):
        p=self.p
        self.count+=1
        r={self.ind[k]:x%p for k,x in row.items() if x%p}
        while r:
            j=min(r)
            if j not in self.basis:
                a=pow(r[j],-1,p)
                self.basis[j]={i:(x*a)%p for i,x in r.items()}
                return
            a=r[j]
            for i,x in self.basis[j].items():
                v=(r.get(i,0)-a*x)%p
                if v:r[i]=v
                else:r.pop(i,None)
    @property
    def rank(self):return len(self.basis)


def pair(a,b):
    return tuple(sorted((a,b)))


def delta(x,y):return int(x==y)


def fourth(i,j,k,l):
    return delta(i,j)*delta(k,l)+delta(i,k)*delta(j,l)+delta(i,l)*delta(j,k)


def cov(u,v):
    i,j=u;k,l=v
    return 4*delta(u,v)+2*sum(c[i][j]*c[k][l] for c in C)


def test_weight():
    for c,d in product(C,repeat=2):
        assert matadd(mm(c,tr(d)),mm(d,tr(c)))==tuple(mul(2*delta(c,d),e(i)) for i in I)
    keys=list(cw(Y,2))+list(cw(I,4))
    T=Rows(keys)
    sol={k:cov(*k) if len(k)==2 else fourth(*k) for k in keys}
    errors=0
    for c,(a,b),(i,j) in product(C,Y,cw(I,2)):
        r=defaultdict(int)
        for u in I:
            r[pair((a,b),(j,u))]+=c[i][u]
            r[pair((a,b),(i,u))]+=c[j][u]
            r[tuple(sorted((i,j,a,u)))]-=4*c[u][b]
        assert sum(sol[k]*v for k,v in r.items())==0
        errors+=int(bool(r[((0,0),(0,0))]))
        T.push(r)
    assert T.rank==len(keys)-1 and errors>0
    V=tuple(tuple(cov(x,y) for y in Y) for x in Y)
    V2=mm(V,V)
    assert all(V2[i][j]==16*V[i][j]-48*delta(i,j) for i,j in product(range(16),repeat=2))
    assert sum(V[i][i] for i in range(16))==96 and reduce_matrix(V)[0]==12**4*4**12
    # A positive exact fourth design on the twelve D4 lines.
    rays=[add(e(i),e(j),s) for i in I for j in I if i<j for s in [-1,1]]
    def moments(lst):
        return {u:sum(t[i]*t[j]*t[k]*t[l] for t in lst) for u in cw(I,4) for i,j,k,l in [u]}
    correct={u:2*fourth(*u) for u in cw(I,4)}
    assert moments(rays)==correct
    assert all(moments(rays[:i]+rays[i+1:])!=correct for i in range(12))
    assert sum(fourth(i,i,j,j) for i,j in Y)==24
    return dict(variables=len(keys),equations=T.count,rank=T.rank,prime=T.p,
                eigenvalues=[[4,12],[12,4]],total_mass_per_unit=24,one_entry_faults=errors,
                example_rays=len(rays),deleted_ray_faults=len(rays))


def fit():
    keys=list(product(I,repeat=3))
    R=Rows(keys)
    def entry(c,i,j,a,row,sign):
        for u in I:
            row[j,u,a]+=sign*c[i][u]
            row[i,u,a]+=sign*c[j][u]
    eq=[]
    for c,i,j,a in product(C,I,I,I):
        r=defaultdict(int)
        entry(c,i,j,a,r,1);entry(c,a,j,i,r,-1)
        R.push(r);eq.append(r)
    assert R.rank==60
    basis=Rows(keys)
    for p in I:
        x={(i,j,a):cov((i,j),(a,p)) for i,j,a in keys}
        assert all(sum(x[u]*v for u,v in r.items())==0 for r in eq)
        basis.push(x)
    assert basis.rank==4
    neg=0
    for u in keys:
        assert any(r[u] for r in eq)
        neg+=1
    return dict(variables=len(keys),rank=R.rank,nullity=basis.rank,prime=R.p,one_entry_faults=neg)


def main():
    result=dict(geometry=[geom(False),geom(True)],moments=test_weight(),assignments=fit())
    p=HERE/'receipts/119_incidence.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(result,indent=2)+'\n')
    print('119 passed',result)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    main()
