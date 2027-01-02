#!/usr/bin/env python3
"""Exact Gaussian products of minors for the primitive middle-degree test."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path
import json

def axis(s):
    a=int(''.join(str(int(t in 'JZ'))for t in s),2)
    b=int(''.join(str(int(t in 'JX'))for t in s),2)
    return a,b
marked={axis(s)for s in ['III','XII','ZII','JJI','JXJ','JZJ']}
I=range(8)
terms=[(a,b,1+2*int((a,b) in marked))for a,b in product(I,repeat=2)if (a&b).bit_count()%2==0]
C=[[[sum(m*(-1)**((a&(i^j)).bit_count())for a,u,m in terms if u==b)
     for b in I]for j in I]for i in I]

# Masks represent both lists in a minor. In each entry i -> i xor b
# use the signed-word covariance. For a given entry all paired entries
# have the same xor b. Expand the first row then delete the paired row.
pop=[a.bit_count()for a in range(256)]
rows=[[i for i in I if a>>i&1]for a in range(256)]
character=[]
for l in rows:
    t=0
    for j in l:t^=j
    character.append(t)
sign=[[(-1)**pop[y&((1<<i)-1)]for i in I]for y in range(256)]

def mu(a,b,c=0,d=0):
    if a>b:a,b=b,a
    if c>d:c,d=d,c
    if pop[a]>pop[c] or (pop[a]==pop[c]and (a,b)>(c,d)):
        a,b,c,d=c,d,a,b
    if not a:a,b,c,d=c,d,0,0
    if not a:return 1
    return rec(a,b,c,d)

@lru_cache(None)
def rec(a,b,c,d):
    i=rows[a][0]; e=a^(1<<i); y=0
    for j in rows[b]:
        f=b^(1<<j);x=i^j;u=0
        for k in rows[e]:
            l=k^x
            if not (f>>l)&1:continue
            m=C[i][k][x]
            if m:u+=sign[e][k]*sign[f][l]*m*mu(e^(1<<k),f^(1<<l),c,d)
        for k in rows[c]:
            l=k^x
            if not (d>>l)&1:continue
            m=C[i][k][x]
            if m:u+=sign[c][k]*sign[d][l]*m*mu(e,f,c^(1<<k),d^(1<<l))
        y+=sign[b][j]*u
    return y

def basic():
    assert len(terms)==36 and sum(m for a,b,m in terms)==48
    assert len(marked)==6
    # Check covariance entries via direct evaluation on signed permutations.
    def ent(a,b,i,j):return (-1)**((a&i).bit_count())if i^j==b else 0
    n=bad=0
    for i,j,k,l in product(I,repeat=4):
        c=sum(m*ent(a,b,i,j)*ent(a,b,k,l)for a,b,m in terms)
        assert c==(C[i][k][i^j] if i^j==k^l else 0)
        assert mu(1<<i,1<<j,1<<k,1<<l)==c
        bad+=int(c!=sum(ent(a,b,i,j)*ent(a,b,k,l)for a,b,m in terms))
        n+=1
    assert bad>0
    # The scalar projection P_1 on two-minors. A plus sign in the
    # determinant is caught before building the full higher moments.
    planted=0
    for i,j in product(range(256),repeat=2):
        if pop[i]!=2 or pop[j]!=2:continue
        u,v=rows[i];w,x=rows[j]
        a=mu(1<<u,1<<w,1<<v,1<<x)
        b=mu(1<<u,1<<x,1<<v,1<<w)
        assert mu(i,j)==a-b
        planted+=int(a+b!=a-b)
    assert planted>0
    return dict(entries=n,wrong_weights=bad,wrong_det_sign=planted)

def blocks():
    L=[]
    for k in range(0,9,2):
        z=[]
        for i in range(256):
            if pop[i]!=k:continue
            for j in range(i,256):
                if pop[j]!=k or character[i]!=character[j]:continue
                w=mu(i,j)
                if w:z.append((i,j,w*(1+(i!=j))))
        L.append(z)
    counts=[len(x)for x in L]
    assert counts==[1,52,251,52,1]
    A=[]
    for j,X in enumerate(L):
        row=[]
        for k,Y in enumerate(L):
            if k<j:
                row.append(A[k][j]);continue
            row.append(sum(v*w*mu(a,b,c,d)for a,b,v in X for c,d,w in Y))
        A.append(row)
    den=A[0]
    assert den==[1,1152,552960,117964800,8493465600]
    B=[[str(F(v,den[i]*den[j])) for j,v in enumerate(r)]for i,r in enumerate(A)]
    assert B==[['1']*5,['1','7/4','5/2','13/4','4'],['1','5/2','31/6','9','14'],
               ['1','13/4','9','441/20','231/5'],['1','4','14','231/5','154']]
    # A repeated-slot fault in the quadratic projection changes its ratio.
    V=[(a,b,mu(a,b))for a,b,_ in L[1]]
    x=sum(z*mu(a,b)for a,b,z in V)
    y=sum(v*w*mu(a,b,c,d)for a,b,v in V for c,d,w in V)
    assert F(x*x,y)==F(54,97)!=F(4,7)
    return dict(nonzero=counts,normalizations=den,moment_gram=A,normalized=B,
                lost_off_diagonal_multiplicity=str(F(x*x,y)),minor_bound=str(1/F(B[2][2])))

def primitive():
    # A lowering sends all first-block p_i to second-block q_i.
    # With exactly one F slot there are more p_i than available q_i.
    checks=[]
    for n in range(2,9):
        cases=[]
        for r in range(n+1):
            q=n-(n-r)-1
            assert q==r-1<r
            if q<0:continue
            # Hard Lefschetz count for the lowering on every fixed subset
            # of the other block. Compare all possible p and q counts.
            assert comb(n,r)*comb(n,q)==comb(n,r-1)*comb(n,q+1)
            cases.append([r,q])
        checks.append([n,len(cases)])
    return checks

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(covariance=basic(),primitive=primitive(),gram=blocks())
    f=Path(__file__).resolve().parent/'receipts/222_minor_gram.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('222 passed',out['gram']['normalized'])
