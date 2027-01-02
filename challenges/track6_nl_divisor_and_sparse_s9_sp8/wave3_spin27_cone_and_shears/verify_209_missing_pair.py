#!/usr/bin/env python3
"""Output restricted to seven pairs, with all ambient translations kept."""
from functools import lru_cache
from itertools import product,combinations
from math import comb
from fractions import Fraction as F
from pathlib import Path
import json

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

    A=[[pair(a,b) for b in [x,y]]for a in [x,y]]
    assert A==[[1,48],[48,4032]]
    det=A[1][1]//2-A[0][1]**2
    assert det==-288
    bad={k:v for k,v in y.items() if 15 not in k[0]}
    assert pair(x,bad)!=48
    return dict(gram=A,det_at_three=det,dropped_normal=pair(x,bad))

def eq(m=2,n=7):
    cols=[]
    for p in combinations(range(16),m):
        for q in combinations(range(2*n),m+1):
            if sum((i%2) for i in p+q)==m+2:cols.append((p,q))
    D={}
    for num,(p,q) in enumerate(cols):
        for k,w in enumerate(G):
            for j,i in enumerate(p):
                z,c=next((a,w[a][i]) for a in range(16) if w[a][i])
                if z>=2*n or z in q:continue
                r=(k,p[:j]+p[j+1:],tuple(sorted(q+(z,))))
                D.setdefault(r,{})[num]=c*(-1)**(m-1-j+sum(t<z for t in q))
    return cols,D
def solve(cols,D,p=101):
    piv={}
    for row in sorted(D.values(),key=len):
        while row:
            j=max(row)
            if j not in piv:
                c=pow(row[j],-1,p)
                piv[j]={a:b*c%p for a,b in row.items()}
                break
            r=piv[j];d=row[j]
            for a,b in r.items():
                v=(row.get(a,0)-b*d)%p
                if v:row[a]=v
                else:row.pop(a,None)
    return piv

def lowering():
    cols,rows=eq()
    assert len(cols)==comb(8,2)*7*comb(7,2)+8**2*comb(7,3)==6356
    assert len(rows)==17920
    # Lose all translations in the last input pair. Columns with
    # exactly those two input indices become zero.
    lost=sum(p==(14,15) for p,q in cols)
    assert lost==35
    n=len(rows)
    piv=solve(cols,rows)
    assert len(piv)==len(cols)
    return dict(cols=len(cols),rows=n,pivots=len(piv),prime=101,zero_columns_after_loss=lost)
def line():
    vals=[7*m*m-8*m for m in (5,6,7)]
    assert min(vals)>0
    return vals

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(kernel=lowering(),color=gram(),line=line())
    f=Path(__file__).resolve().parent/'receipts/209_missing_pair.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('209 passed',out)
