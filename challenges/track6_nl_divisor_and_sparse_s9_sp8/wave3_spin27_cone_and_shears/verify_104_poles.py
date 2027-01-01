#!/usr/bin/env python3
"""Independent exact audit of the 6020-vertex component at the critical shift."""
from collections import Counter
from itertools import combinations, product
from math import gcd
from operator import itemgetter, mul
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
R=range(8)


def dot(u,v):return sum(map(mul,u,v))
def mt(A):return tuple(zip(*A))
def mm(A,B):
    B=mt(B)
    return tuple(tuple(dot(u,v) for v in B) for u in A)
def flat(A):return tuple(x for r in A for x in r)
def neg(x):return tuple(-t for t in x)
def add(A,B):return tuple(tuple(x+y for x,y in zip(a,b)) for a,b in zip(A,B))
def scale(n,A):return tuple(tuple(n*x for x in a) for a in A)
def mat(v):return tuple(v[8*i:8*i+8] for i in R)
def word(w):
    # Binary signed permutation acting on the left.
    flip=sum(1<<j for j,s in enumerate(reversed(w)) if s in 'XJ')
    parity=sum(1<<j for j,s in enumerate(reversed(w)) if s in 'ZJ')
    return tuple(tuple(int(i^flip==j)*(-1)**((i&parity).bit_count()) for j in R) for i in R)


I=word('III')
C=list(map(word,['XII','ZII','JJI','JXJ','JZJ']))
P=C[3]
A=C[:3]+C[4:]
B8=['01','04','07','012','014','016','0123','0124','0125','0145','0146','0167']
DG=[(1,1,1,1,0,0,0,0),(1,-1,0,0,1,-1,0,0),
    (0,0,1,-1,0,0,1,-1),(1,1,-1,-1,1,1,-1,-1)]


def rank(rows):
    tab={}
    for r in rows:
        u=list(r)
        for k,a in enumerate(u):
            if u[k]==0:continue
            if k not in tab:
                tab[k]=u
                break
            v=tab[k]
            u=[x*v[k]-y*u[k] for x,y in zip(u,v)]
            d=gcd(*u)
            if d>1:u=[x//d for x in u]
    return len(tab)


def generators():
    h=list(map(word,['IIJ','IJX','IJZ']))
    rotations=[add(I,mm(x,y)) for x,y in combinations(C,2)]
    candidates=h+C+[add(add(I,h[0]),add(h[1],h[2]))]+[mm(rotations[0],s) for s in rotations[1:]]
    candidates.extend(add(I,mm(x,y)) for x,y in combinations(A,2))
    axes=[word(w) for w in product('IXZJ',repeat=3) if w.count('J')%2==0]
    ops=[]
    for g in candidates:
        gt=mt(g)
        d=dot(g[0],g[0])
        assert mm(g,gt)==scale(d,I)
        p=mm(mm(g,P),gt)
        if p not in (scale(d,P),scale(-d,P)):continue
        # Also check that the four unshifted Clifford directions permute up to sign.
        assert all(mm(mm(g,x),gt) in [scale(j*d,y) for y in A for j in [-1,1]] for x in A)
        table={scale(d*s,x):i if s>0 else i+36 for i,x in enumerate(axes) for s in (1,-1)}
        ops.append(itemgetter(*(table[mm(mm(gt,x),g)] for x in axes)))
    return list(map(flat,axes)),ops


def reflection(b):
    # Integral numerator of the reflection, in spatial matrix coordinates.
    basis=[]
    for v in b:
        for w in basis:
            d=dot(w,w)
            a=dot(w,v)
            v=tuple(d*x-a*y for x,y in zip(v,w))
            c=gcd(*v)
            assert c
            v=tuple(x//c for x in v)
        basis.append(v)
    n=1
    for w in basis:n*=dot(w,w)
    X=tuple(tuple(sum(2*(n//dot(w,w))*w[i]*w[j] for w in basis)-n*I[i][j] for j in R) for i in R)
    c=gcd(*flat(X))
    assert n%c==0
    return tuple(a//c for a in flat(X)),n//c


def orbits():
    ax,gens=generators()
    reps=[]
    allv={}
    counts=Counter()
    for name,basis in [('B8_'+s,[I[int(i)] for i in s]) for s in B8]+[('DG_0123',DG)]:
        x,d=reflection(basis)
        # The Pauli permutations can introduce eighths upon reconstruction.
        x,d=tuple(8*a for a in x),8*d
        pos=tuple(dot(v,x) for v in ax)
        todo=[pos]
        seen=set(todo)
        for y in todo:
            yz=y+neg(y)
            for op in gens:
                z=op(yz)
                if z not in seen:
                    seen.add(z)
                    todo.append(z)
        orbit=seen|{neg(y) for y in seen}
        for y in orbit:
            assert (d,y) not in allv
            allv[d,y]=name
        counts[name]=len(orbit)
        reps.append((name,d,pos,x))
    assert len(allv)==6020
    return reps,allv,counts,ax


def spatial(y,ax):
    u=tuple(dot(y,t) for t in zip(*ax))
    assert all(a%8==0 for a in u)
    return mat(tuple(a//8 for a in u))


def small():
    # The action of a nonzero vector of one P eigenspace under
    # the four remaining generators spans the other eigenspace.
    for c in C:
        assert mm(c,c)==I and mt(c)==c
    for c,d in combinations(C,2):
        assert mm(c,d)==scale(-1,mm(d,c))
    assert rank(add(I,P))==rank(add(I,scale(-1,P)))==4
    assert len({flat(x) for x in C})==5
    x=tuple(a+b for a,b in zip(I[0],P[0]))
    basis=[tuple(dot(r,x) for r in c) for c in A]
    assert rank(basis)==4 and rank(basis[:3]+basis[:1])==3
    # An affinely independent configuration can carry all four leading
    # mixed components while the pole-pole coefficient is zero.
    directions=[(1,0,0,0,0)]+[(1,)+tuple(int(i==j) for i in range(4)) for j in range(4)]
    mixed=[(0,)+t[1:] for t in directions[1:]]
    assert rank(directions)==rank(directions+mixed)==5
    assert rank(directions[:-1])==4 and rank(directions[:-1]+mixed)==5
    return dict(control_span=5,deletion_span=4,duplicate_Clifford_span=3)


def main():
    controls=small()
    reps,allv,counts,ax=orbits()
    rows=[];reg_by_name={}
    for name,d,y,x in reps:
        assert spatial(y,ax)==mat(x)
        degrees=[]
        for sign in [1,-1]:
            u=y if sign==1 else neg(y)
            v=spatial(u,ax)
            assert mm(v,v)==scale(d*d,I)
            assert sum(v[i][i] for i in R)%d==0
            k=4+u[0]//(2*d)
            r=rank(add(v,scale(d,P)))
            # tr(ST)=6 in the two reflection bases. Coefficients here
            # are tr(S W_i), so the integer dot product is 48*d*e.
            nb=Counter()
            for (e,z),target in allv.items():
                l=4+z[0]//(2*e)
                if abs(k-l)!=1 or dot(u,z)!=48*d*e:continue
                T=spatial(z,ax)
                assert rank(add(scale(e,v),scale(-d,T)))==1
                nb[target,rank(add(T,scale(e,P)))]+=1
            deg=sum(nb.values())
            degrees.append(deg)
            rows.append(dict(name=name,sign=sign,level=k,rank=r,degree=deg,
                             neighbors=[[a,b,n] for (a,b),n in sorted(nb.items())]))
        assert degrees[0]==degrees[1]
        reg_by_name[name]=degrees[0]
    assert sum(counts[s]*deg for s,deg in reg_by_name.items())==2*23808
    poles=[r for r in rows if r['rank']==7]
    assert {r['name'] for r in poles}=={'B8_012','B8_014'}
    for row in poles:
        fixed=flex=0
        for target,r,num in row['neighbors']:
            if r!=8:continue
            if reg_by_name[target]<8:fixed+=num
            else:flex+=num
        cap=flex+int(fixed>0)
        row.update(regular_with_zero_centered_slope=fixed,other_regular=flex,
                   distinct_regular_cap=cap)
        assert cap<5
    assert {r['distinct_regular_cap'] for r in poles}=={2,3}
    out=dict(vertices=sum(counts.values()),edges=23808,
             rank_seven_minimum_regular_neighbors=5,
             regular_nonzero_minimum_neighbors=8,
             regular_cap_by_pole_type={r['name']:r['distinct_regular_cap'] for r in poles},
             orbit_sizes=counts,rows=rows,controls=controls)
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/104_poles.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out['regular_cap_by_pole_type'],counts)


if __name__=='__main__':main()
