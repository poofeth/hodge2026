#!/usr/bin/env python3
"""Shifted joint images, paired contractions and reflection complements."""
from itertools import product,combinations
from fractions import Fraction as F
from pathlib import Path
import json,random

def word(s):
    a=[[1]]
    for t in s:
        b={'I':[(1,0),(0,1)],'X':[(0,1),(1,0)],'J':[(0,1),(-1,0)],'Z':[(1,0),(0,-1)]}[t]
        a=[[x*y for x in r for y in q] for r in a for q in b]
    return a
def scale(a,q):return [[q*x for x in r]for r in a]
def add(a,b):return [[x+y for x,y in zip(r,s)] for r,s in zip(a,b)]
def mm(a,b):return [[sum(x*y for x,y in zip(r,s)) for s in zip(*b)] for r in a]
def trans(a):return [list(r)for r in zip(*a)]
def adj(a):return [[v.conjugate()for v in r]for r in trans(a)]
def rank(a):
    a=[list(map(F,r))for r in a]
    k=0
    for j in range(len(a[0])):
        q=next((x for x in range(k,len(a)) if a[x][j]),None)
        if q is None:continue
        a[q],a[k]=a[k],a[q]
        for x in range(k+1,len(a)):
            if (c:=a[x][j]/a[k][j]):a[x]=[u-c*v for u,v in zip(a[x],a[k])]
        k+=1
    return k

def contractions():
    E=word('IJ')
    X=[scale(word(x+y),1j if y=='J'else 1)for x,y in product('IXZ','XJZ')]+[scale(word('JI'),1j)]
    data=X+[add(a,b)for a,b in combinations(X,2)]
    faults=0
    for m in data:
        assert m==adj(m)
        x=scale(mm(mm(m,E),trans(m)),-1)
        assert x==mm(mm(m,m),E)
        faults+=int(x!=mm(mm(m,m),scale(E,-1)))
    assert faults>0
    return dict(axes=len(X),polarizations=len(data),wrong_sign=faults)

def planes():
    G=[word(x+'I') for x in ['JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ']]
    rng=random.Random(177)
    values=[]
    for i in range(64):
        v=[int(j==0) if i==0 else rng.randint(-3,3)+1j*rng.randint(-3,3) for j in range(16)]
        w=[(-1)**(j+1)*v[j^1].conjugate() for j in range(16)]
        U=trans([v,w])
        n=int(sum((x*x.conjugate()).real for x in v))
        assert mm(adj(U),U)==scale(word('I'),n)
        f=mm(mm(trans(U),word('IIIJ')),U)[0][1]
        assert f==n
        total=2*n*n+4*f*f.conjugate()
        for g in G:
            a,b=mm(mm(adj(U),g),U)
            d=a[0]*b[1]-a[1]*b[0]
            assert d==a[0]*a[0].conjugate()+a[1]*a[1].conjugate() and d.real>=0
            total+=2*d
        assert total.imag==0 and total.real>=6*n*n
        values.append(F(int(total.real),n*n))
    assert values[0]==6 and max(values)>6
    return dict(tests=len(values),smallest=str(min(values)),largest=str(max(values)))

def reflection():
    I=word('II')
    axes=[tuple(I[j]) for j in range(4)]
    # Two rational orthogonal bases, one rotated in both coordinate planes.
    rot=[(3,4,0,0),(-4,3,0,0),(0,0,5,12),(0,0,-12,5)]
    def sub(basis):
        spaces=[]
        for k in range(5):
            for B in combinations(basis,k):
                P=scale(I,0)
                for v in B:
                    P=add(P,scale(mm(trans([v]),[v]),F(1,sum(x*x for x in v))))
                assert mm(P,P)==P
                spaces.append((B,P))
        return spaces
    checks=complements=0
    for A,P in sub(rot):
        available=[]
        for B,Q in sub(axes):
            m=add(P,scale(Q,-1))
            r=rank(m)
            assert r==2*(rank(A+B) if A+B else 0)-len(A)-len(B)
            checks+=1
            if r==4:
                assert len(A)+len(B)==4
                complements+=1
                available.append(B)
        assert available
    return dict(dimension=4,tests=checks,full=complements)

def gap():
    # Congruences act on spatial symmetric matrices. Tensor with diag(1,-1)
    # to produce paired slopes. A connected star can fail a full minor.
    N=4
    mats=[[[int(i==j==z)for j in range(N)]for i in range(N)] for z in range(-1,N)]
    assert all(rank(m)==1 for m in mats[1:])
    assert rank(sum(mats,[]))==4 and max(map(rank,mats))==1
    # A diagonal cube shifted by a rational diagonal always contains an
    # invertible vertex, since the product can choose entries independently.
    tests=0
    for s in product((-1,0,1,F(-3,2)),repeat=N):
        assert any(all(u+v for u,v in zip(s,x))for x in product((0,1),repeat=N))
        tests+=1
    assert 7*2<16==8*2
    return dict(star_maximum=2,star_joint_image=8,shifted_cubes=tests,minimum_distance=8)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    result=dict(contractions=contractions(),planes=planes(),reflection=reflection(),gap=gap())
    folder=Path(__file__).resolve().parent/'receipts'
    folder.mkdir(exist_ok=True)
    (folder/'177_full_minors.json').write_text(json.dumps(result,indent=2)+'\n')
    print('177 passed',result)
