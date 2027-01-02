#!/usr/bin/env python3
"""Highest color, primitive degree three, and two exact fourth and sixth moment tests."""
from functools import lru_cache
from itertools import product,combinations,permutations
from collections import Counter
from math import prod,comb
from fractions import Fraction as F
from pathlib import Path
import json

@lru_cache(None)
def orbit():
    rho=(8,6,4,2,0)
    return [(tuple(rho[i]-s[i]*rho[p[i]]for i in range(5)),sign(p))
            for p in permutations(range(5)) for s in product((-1,1),repeat=5) if prod(s)==1]
def weights():
    tiny=[w for w in product((-1,1),repeat=5)if prod(w)==1]
    zero=(0,)*6
    data=[Counter()for _ in range(8)]
    data[0][zero]=1
    for col in (-1,1):
        for w in tiny:
            for k in reversed(range(1,8)):
                for t,n in data[k-1].items():
                    data[k][tuple(x+y for x,y in zip(t,w+(col,)))]+=n
    def mult(k,chirality,c):
        w=(1,1,1,1,chirality)
        return sum(s*data[k][tuple(x+y for x,y in zip(w,d))+(c,)]for d,s in orbit())
    rows=[]
    for k in (1,3,5,7):
        assert sum(data[k].values())==comb(32,k)
        nonzero=[[s,c,n]for s in (-1,1)for c in range(-k,k+1,2)if (n:=mult(k,s,c))]
        sig=(-1)**(k//2)
        assert nonzero==[[sig,-1,1],[sig,1,1]]
        rows.append([k,nonzero])
    # Counting a weight without removing the larger representations fails.
    defect=data[5][(1,1,1,1,1,3)]
    assert defect>0 and mult(5,1,3)==0
    return dict(half_spin=rows,raw_weight_fault=defect)

def sign(seq):
    if len(seq)!=len(set(seq)):return 0
    return (-1)**sum(i>j for i,j in combinations(seq,2))
def word(s):
    a=[[1]]
    for t in s:
        b={'I':[(1,0),(0,1)],'X':[(0,1),(1,0)],'J':[(0,1),(-1,0)],'Z':[(1,0),(0,-1)]}[t]
        a=[[x*y for x in r for y in q] for r in a for q in b]
    return a
G=[word(x+'I') for x in ['JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ','III']]
eps=word('IIIJ')
def t2(i,j,k,l):
    a,b=k^1,l^1
    return (-1)**(k+l)*(2*sum(g[i][a]*g[j][b]-g[i][b]*g[j][a] for g in G)+4*eps[i][j]*eps[a][b])
@lru_cache(None)
def moment(z,q):
    # Exterior divided powers of t2. Fix the first z and select its partner.
    if not z:return 1
    acc=0
    for j in range(1,len(z)):
        for x,y in combinations(q,2):
            a=t2(z[0],z[j],x,y)
            if not a:continue
            rest=tuple(i for i in q if i!=x and i!=y)
            acc+=(-1)**(j-1)*sign((x,y)+rest)*a*moment(z[1:j]+z[j+1:],rest)
    return acc

def pair(a,b,active=(0,1,2),wrong=False):
    cols=tuple(j for i in active for j in (2*i,2*i+1))
    total=0
    for (z,q),x in a.items():
        for (u,v),y in b.items():
            # Conjugation in the second argument changes every index and
            # contributes a minus for each odd index.
            zz=z+tuple(i^1 for i in u);qq=q+tuple(i^1 for i in v)
            if not sign(zz) or not sign(qq):continue
            if not set(qq)<=set(cols):continue
            rem=tuple(i for i in cols if i not in qq)
            assert len(rem)==len(zz)
            e=len(q)*len(u)+sum(u)+sum(v)
            if wrong:e-=sum(u)
            total-=(-1)**e*sign(zz)*sign(rem+qq)*x*y*moment(tuple(sorted(zz)),rem)
    return total

def gram():
    x={((),(0,2,4)):1}
    y={((i,j),(k,)):s for i,j,k,s in [
        (1,3,4,1),(1,5,2,-1),(1,7,0,-1),(3,5,0,1),(3,7,2,-1),(5,7,4,-1),
        (9,11,4,1),(9,13,2,-1),(9,15,0,1),(11,13,0,1),(11,15,2,1),(13,15,4,1)]}
    u={((1,),(0,2)):1,((5,),(2,4)):-1,((7,),(0,4)):-1}
    v={((i,j,k),()):s for i,j,k,s in [(1,5,7,-3),(1,9,11,1),(1,13,15,1),(5,9,15,-1),
                                     (5,11,13,-1),(7,9,13,-1),(7,11,15,1)]}
    entries=[x,y,u,v]
    assert all(len(z)+len(q)==3 and all(i%2 for i in z) and all(i%2==0 for i in q)
               for a in entries for z,q in a)
    even=[[pair(a,b)for b in entries[:2]]for a in entries[:2]]
    odd=[[pair(a,b)for b in entries[2:]]for a in entries[2:]]
    assert even==[[1,48],[48,4032]] and odd==[[30,600],[600,33600]]
    assert pair(u,u,wrong=True)<0
    bad=dict(y);bad[min(bad)]*=-1
    assert pair(x,bad)!=48
    lower=[F(a[0][1]**2,a[0][0]*a[1][1])for a in [even,odd]]
    assert lower==[F(4,7),F(5,14)]
    assert F(11,12)*lower[0]==F(11,21)
    # Parameter 1 on three axes and w on the others. The constant
    # term agrees with the computed test and all planes are enumerated.
    coeff=[]
    for a in entries:
        row=[]
        for b in entries:
            if (len(next(iter(a))[0])-len(next(iter(b))[0]))%2:
                row.append(None)
                continue
            f=[0]*4
            for ids in combinations(range(8),3):
                f[sum(i>=3 for i in ids)]+=pair(a,b,ids)
            assert f[0]==pair(a,b)
            row.append(f)
        coeff.append(row)
    assert all(coeff[i][j]==coeff[j][i]for i,j in product(range(4),repeat=2))
    return dict(even=even,odd=odd,kappa_lower=str(lower[0]),rho_lower=str(F(11,21)),
                sixth_factor=str(lower[1]),planes=comb(8,3),coefficients=coeff,
                words=[[[list(z),list(q),s]for (z,q),s in a.items()]for a in entries])

def ranks():
    # Newton: for r=2,3 the fourth character is c2^2/12.
    vals=[[r,str(F(r,6))]for r in range(2,5)]
    assert all(F(x[1])<F(4,7) for x in vals[:2]) and F(vals[2][1])>F(4,7)
    # Signed leading minors at the threshold, and below it.
    assert F(4,7)*4032==48**2 and F(3,6)*4032<48**2
    assert 30*33600*F(5,14)==600**2
    return dict(no_fourth_Chern_class=vals,minimum_rank=4)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(weights=weights(),pairing=gram(),ranks=ranks())
    folder=Path(__file__).resolve().parent/'receipts'
    folder.mkdir(exist_ok=True)
    (folder/'175_triples.json').write_text(json.dumps(out,indent=2)+'\n')
    print('175 passed',out['weights'],out['pairing']['coefficients'])
