#!/usr/bin/env python3
"""Full middle-degree positivity by 128 exact signed translation blocks."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb,gcd,lcm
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

B=[[1]*5,[1,F(7,4),F(5,2),F(13,4),4],[1,F(5,2),F(31,6),9,14],
   [1,F(13,4),9,F(441,20),F(231,5)],[1,4,14,F(231,5),154]]
O=[[1]*4,[1,F(5,3),F(7,3),3],[1,F(7,3),F(24,5),F(42,5)],[1,3,F(42,5),F(231,10)]]
def minorlists(z,parity):
    L=[(i,j)for i in range(256)for j in range(i,256)
       if pop[i]==pop[j]and pop[i]%2==parity and (character[i]^character[j])==z]
    return L

def odd():
    # Test on coefficients of the trace against each odd minor.
    L=minorlists(0,1)
    one=[(i,j)for i,j in L if pop[i]==1]
    a={(i,j):sum(mu(i,j,k,l)for k,l in one) for i,j in L}
    var=sum(a[t]for t in one)
    V=[[(i,j,a[i,j]*(1+(i!=j)))for i,j in L if a[i,j]and pop[i]==2*k+1]for k in range(4)]
    d=[sum(a[i,j]*w for i,j,w in row)for row in V]
    assert d==[4608,5308416,2123366400,271790899200]and var==192
    M=[[sum(x*y*mu(i,j,k,l)for i,j,x in v for k,l,y in w)for v in V]for w in V]
    A=[[F(var*M[i][j],d[i]*d[j])for j in range(4)]for i in range(4)]
    assert A==O
    return dict(projected=[len(t)for t in V],variance=var,denominators=d,
                matrix=[[str(x)for x in row]for row in A])

def shifts():
    out=[]
    for i in range(256):
        v=[]
        for t in I:
            a=[r^t for r in rows[i]]
            s=(-1)**sum(r>u for k,r in enumerate(a)for u in a[k+1:])
            v.append((sum(1<<j for j in a),s))
        out.append(v)
    for i in range(256):
        for t,u in product(I,repeat=2):
            j,s=out[i][t]
            k,b=out[j][u]
            assert out[i][t^u]==(k,s*b)
    return out
shift=shifts()
def orbit(x):
    i,j=x
    A=[]
    for t in I:
        a,u=shift[i][t];b,v=shift[j][t]
        A.append(((min(a,b),max(a,b)),u*v))
    return A
def reps(L):
    # If a stabilizer has a nontrivial sign after projecting to a
    # character, that projected orbit vanishes.
    S=set()
    Y=[[]for _ in I]
    for x in L:
        if x in S:continue
        A=orbit(x)
        S.update(k for k,v in A)
        n=len(set(k for k,v in A))
        for l in I:
            T={};keep=True
            for t,(y,v) in enumerate(A):
                v*=(-1)**pop[t&l]
                if y in T and T[y]!=v:keep=False;break
                T[y]=v
            if keep:Y[l].append((x,[(a,b,v*(8//n))for (a,b),v in T.items()]))
    assert S==set(L) and sum(map(len,Y))==len(L)
    return Y

def rank_psd(A):
    # Integer Schur complements. Zero pivot iff the residual row vanishes.
    n=len(A)
    rank=0;prev=1
    for k in range(n):
        p=A[k][k]
        if p<0:return -1
        if p==0:
            if any(A[k][k+1:]):return -1
            continue
        for i in range(k+1,n):
            q=A[k][i];R=A[i];T=A[k]
            for j in range(i,n):
                d=p*R[j]-q*T[j]
                R[j],r=divmod(d,prev)
                assert not r
        rank+=1
        prev=p
    return rank
def certify(par,z):
    L=minorlists(z,par)
    base=O if par else B
    den=lcm(*(F(x).numerator for r in base for x in r))
    ratios=[[int(F(den,x))for x in r]for r in base]
    dims=[]
    for block in reps(L):
        n=len(block)
        A=[[0]*n for _ in block]
        for p,((a,b),_) in enumerate(block):
            for q in range(p,n):
                (c,d),terms=block[q]
                k=sum(t*mu(a,b,u,v)for u,v,t in terms)
                r=ratios[pop[a]//2][pop[c]//2]
                A[p][q]=k*r
        h=gcd(*(x for row in A for x in row))
        if h>1:A=[[x//h for x in row]for row in A]
        rank=rank_psd(A)
        assert rank>=0,(par,z,dims,n,rank)
        dims.append([n,rank])
    return dims
def whole():
    out=[]
    for p in (0,1):
        t=[]
        for z in I:
            T=certify(p,z)
            t.append(T)
        out.append(t)
    ranks=[[sum(b for a,b in block)for block in row]for row in out]
    assert ranks==[[362]+[296]*7,[346]+[296]*3+[293]*4]
    full=sum(comb(8,j)**2 for j in range(9))
    uncompressed=sum(k for row in out for block in row for k,_ in block)
    assert full==12870 and uncompressed==6563
    assert rank_psd([[1,1],[1,1]])==1
    assert rank_psd([[1,2],[2,1]])==-1
    assert rank_psd([[0,1],[1,5]])==-1
    return dict(rows=full,unordered=uncompressed,blocks=out,ranks=ranks,
                even=sum(ranks[0]),odd=sum(ranks[1]),groups=2*8*8)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(odd=odd(),full=whole())
    f=Path(__file__).resolve().parent/'receipts/224_minors_reduction.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('224 passed',out['full']['ranks'])
