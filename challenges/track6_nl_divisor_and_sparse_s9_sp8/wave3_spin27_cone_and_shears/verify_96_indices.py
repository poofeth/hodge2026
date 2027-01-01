#!/usr/bin/env python3
"""Indices after a sequence of opposite rank-one twists on the critical supports."""
from collections import Counter
from itertools import combinations,product
from pathlib import Path
import json
from fractions import Fraction as Q
from math import gcd

ROOT=Path(__file__).resolve().parent


def eye(n):
    return tuple(tuple(int(i==j) for i in range(n)) for j in range(n))


def add(a,b,c=1):
    return tuple(tuple(x+c*y for x,y in zip(r,s)) for r,s in zip(a,b))


def mul(c,a):
    return tuple(tuple(c*x for x in r) for r in a)


def tr(a):
    return tuple(zip(*a))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def mm(a,b):
    cols=tr(b)
    return tuple(tuple(dot(i,j) for j in cols) for i in a)


def kron(a,b):
    return tuple(tuple(x*y for x in r for y in s) for r in a for s in b)


def w(name):
    v=((1,),)
    for a in name:v=kron(v,{'I':eye(2),'X':((0,1),(1,0)),'J':((0,1),(-1,0)),'Z':((1,0),(0,-1))}[a])
    return v


def pr(x):
    d=dot(x,x)
    assert 12%d==0
    return tuple(tuple(12*a*b//d for b in x) for a in x)


def refs():
    e=eye(4)
    rr=[tuple(a+t*b for a,b in zip(x,y)) for x,y in combinations(e,2) for t in [1,-1]]
    short=list(e)+[(1,*z) for z in product([1,-1],repeat=3)]
    top=mul(12,e)
    PP={top:8,mul(0,e):8}
    for v in short:PP[add(top,pr(v),-1)]=8
    for v in rr:
        PP[pr(v)]=8
        u=tuple(dot(a,v) for a in w('IJ'))
        PP[add(pr(u),pr(v))]=16
    for v,u in combinations(rr,2):
        if dot(v,u):
            M=tuple(tuple(4*(2*a*c+2*b*d-dot(v,u)*(a*d+b*c))
                    for c,d in zip(v,u)) for a,b in zip(v,u))
            assert M not in PP or PP[M]==9
            PP[M]=9
    assert Counter(PP.values())=={8:26,16:6,9:16} and sum(PP.values())==448
    out={add(mul(2,p),top,-1):m for p,m in PP.items()}
    assert all(mm(t,t)==mul(144,e) for t in out)
    return out


def basis(a):
    # Indices of a maximal set of independent columns by integral reduction.
    m=[list(row) for row in a]
    r=0
    J=[]
    for j in range(len(m[0])):
        l=next((i for i in range(r,len(m)) if m[i][j]),None)
        if l is None:continue
        m[l],m[r]=m[r],m[l]
        for i in range(r+1,len(m)):
            if not m[i][j]:continue
            s=m[i][j]
            u=[x*m[r][j]-s*y for x,y in zip(m[i],m[r])]
            d=gcd(*u)
            if d:m[i]=[x//d for x in u]
            else:m[i]=u
        r+=1
        J.append(j)
    return J


def inertia(a):
    # Exact rational congruences. Exchanging the sign at a hollow pivot
    # would reverse the sample inertia test in the final singular example.
    n=len(a)
    assert a==tr(a)
    m=[list(r) for r in a]
    pos=neg=0
    while m:
        d=len(m)
        j=next((i for i in range(d) if m[i][i]),None)
        if j is None:
            pair=next(((r,t) for r,t in combinations(range(d),2) if m[r][t]),None)
            if pair is None:break
            j,t=pair
            for i in range(d):m[j][i]+=m[t][i]
            for i in range(d):m[i][j]+=m[i][t]
        B=m[j][j]
        if B>0:pos+=1
        else:neg+=1
        R=[i for i in range(d) if i!=j]
        m=[[abs(B)*m[i][h]-(1 if B>0 else -1)*m[i][j]*m[j][h] for h in R] for i in R]
        if m:
            g=gcd(*(z for r in m for z in r))
            if g>1:m=[[x//g for x in r] for r in m]
    return pos,neg,n-pos-neg


def restrict(X,I):
    return tuple(tuple(r[i] for i in I) for r in X)


def frames():
    # Signed permutations by cyclic shift and a 16 by 16 Hadamard matrix.
    H=tuple(tuple((-1)**((i&j).bit_count()) for i in range(16)) for j in range(16))
    assert mm(H,tr(H))==mul(16,eye(16))
    for row in range(16):
        assert sorted((row+k)%16 for k in range(16))==list(range(16))
    v=tuple(range(1,17))
    A=[tuple(h[i]*v[(i+k)%16] for i in range(16)) for h in H for k in range(16)]
    assert mm(tr(A),A)==mul(16*dot(v,v),eye(16))
    assert mm(tr(A[1:]),A[1:])!=mul(16*dot(v,v),eye(16))


def witness(C,F,h):
    B=kron(w('Z'),F)
    U=kron(eye(2),C)
    r=8-h
    assert inertia(B)==(r-h,r-h,2*h)
    if not h:return dict(h=h,negative=r,total_index=r)
    # Give one actual selection of the first 2h real rank-one terms.
    # Use the first moment-curve parameter extending the projected span.
    V=[]
    T=[]
    for j in range(2*h):
        for t in range(1,18):
            v=tuple(sum(t**i*x for i,x in enumerate(c)) for c in tr(U))
            if len(basis(B+tuple(V+[v])))==2*(r-h)+j+1:break
        else:raise ArithmeticError('no independent extension')
        V.append(v)
        T.append(t)
    def tested(s,err):
        X=mul(s**h,B)
        for j,v in enumerate(V):
            outer=tuple(tuple(x*y for x in v) for y in v)
            sign=1 if (err and j==1) else (-1)**j
            X=add(X,outer,sign*s**(h-1-j//2))
        return inertia(X)
    # Just the leading terms suffice in this sample. The openness
    # argument for a whole finite support uses all 16 terms.
    for s in (100,10**6,10**18,10**36,10**72):
        p=tested(s,False)
        q=tested(s,True)
        if p==(r,r,0) and q==(r+1,r-1,0):break
    assert p==(r,r,0) and q==(r+1,r-1,0)
    return dict(h=h,parameters=T,denominator=s,negative=p[1],total_index=p[1]+h,
                reversed_sign_total=q[1]+h)


def samples():
    # Every possible support codimension and paired zero multiplicity.
    trials=[]
    for h in range(9):
        for a in range(9-h):
            r=8-h
            m=[1]*(r-a)+[0]*a
            D=tuple(tuple((m+[-x for x in m])[i]*(i==j) for j in range(2*r)) for i in range(2*r))
            if r:
                assert inertia(D)==(r-a,r-a,2*a)
                ix=[i for i,z in enumerate(D) if not z[i]]
                b=tuple(tuple(x+(i==j and i in ix)*((-1)**ix.index(i) if i in ix else 0)
                         for j,x in enumerate(row)) for i,row in enumerate(D))
                assert inertia(b)==(r,r,0)
            trials.append(h+r)
    assert len(trials)==45 and set(trials)=={8}
    return len(trials)


def main():
    frames()
    palette=refs()
    P=w('JXJ')
    A=w('JZJ')
    pair=Counter()
    singular=Counter()
    examples={}
    for x,y in product(palette,repeat=2):
        S=add(kron(x,((1,0),(0,0))),kron(y,((0,0),(0,1))))
        Y=add(S,P,12)
        I=basis(Y)
        h=8-len(I)
        C=restrict(Y,I)
        # Pull the restricted form P-2(S/12+P)^+ back by the columns C.
        R=restrict(tuple(Y[i] for i in I),I)
        F=add(mm(mm(tr(C),P),C),R,-24)
        assert F==tr(F) and len(basis(F))==8-2*h
        assert len(basis(add(S,P,-12)))==8-h
        pair[h]+=1
        if h not in examples:examples[h]=witness(C,F,h)
        G=add(mm(add(P,A,2),Y),eye(8),-24)
        singular[8-len(basis(G))]+=1
    assert pair=={0:368,1:864,2:736,3:288,4:48}
    assert singular=={0:624,1:1056,2:520,3:96,4:8}
    result=dict(coranks=dict(sorted(pair.items())),plain_shift_by_2=dict(sorted(singular.items())),
                regular_choices=[examples[i] for i in sorted(examples)],synthetic_cases=samples(),
                signed_permutations_per_frame=256)
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/96_indices.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)


if __name__=='__main__':
    main()
