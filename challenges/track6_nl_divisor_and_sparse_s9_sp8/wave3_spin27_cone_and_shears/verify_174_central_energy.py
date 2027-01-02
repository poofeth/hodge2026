#!/usr/bin/env python3
"""Varying metric, Clifford normal spaces, rank and exterior tests at the Gaussian point."""
from itertools import product,combinations
from pathlib import Path
import json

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
def tr(a):return sum(x[i] for i,x in enumerate(a))
def conj(a):return [[z.conjugate()for z in r]for r in a]
def pk(a,b):return mm(a,b)==scale(mm(b,a),-1)
def rkmod(a,p=1009):
    a=[list(r) for r in a]
    k=0
    for i in range(len(a[0])):
        j=next((j for j in range(k,len(a)) if a[j][i]%p),None)
        if j is None:continue
        a[j],a[k]=a[k],a[j]
        x=pow(a[k][i],-1,p)
        a[k]=[x*v%p for v in a[k]]
        for j in range(k+1,len(a)):
            c=a[j][i]%p
            if c:a[j]=[(v-c*w)%p for v,w in zip(a[j],a[k])]
        k+=1
    return k

I=word('IIII');eps=word('IIIJ')
G=[word(s+'I') for s in ['JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ']]
D=mm(mm(G[0],G[1]),G[2])
def geometry():
    assert tr(D)==0 and mm(D,D)==I and D==trans(D)
    assert all(pk(a,D)==(j>=3) for j,a in enumerate(G))
    five=mm(mm(D,G[3]),G[4])
    assert mm(five,five)==scale(I,-1)
    assert all(mm(g,five)==mm(five,g)for g in G[:5])
    counts=[0]*5;axes=[];tested=0
    for x in product('IXJZ',repeat=4):
        name=''.join(x);W=word(name);M=scale(W,1j if x.count('J')%2 else 1)
        if mm(M,eps)!=scale(mm(eps,conj(M)),-1):continue
        for j in range(3,8):
            if not all(pk(g,M) for g in G[:j]):break
            counts[j-3]+=1
            assert pk(M,D)
            if j==4:axes.append(name)
            if j!=3:continue
            for v in [(1,-3,2),(0,0,1)]:
                u=11;b=u*u-sum(t*t for t in v)
                H=scale(I,u)
                for g,t in zip(G,v):H=add(H,scale(g,1j*t))
                J=mm(H,eps)
                assert mm(H,conj(H))==scale(I,b)
                assert mm(J,conj(J))==scale(I,-b)
                assert mm(mm(trans(J),H),conj(J))==scale(conj(H),b)
                assert mm(mm(trans(H),M),conj(H))==scale(M,b)
                assert tr(mm(conj(H),M))==0
                assert mm(H,H)!=scale(I,b)
                tested+=1
    assert counts==[16,6,2,1,0] and len([x for x in axes if x[-1]!='I'])==3
    return dict(metric_checks=tested,active_dimensions=counts,four_directions=axes)

def wedge_injectivity(row,k):
    ps=list(combinations(range(8),2))
    ts=list(combinations(range(8),k))
    target=list(combinations(range(8),k+2))
    a=[[0]*len(ts) for _ in target]
    for i,p in enumerate(ps):
        if not row[i]:continue
        for j,t in enumerate(ts):
            if set(p)&set(t):continue
            a[target.index(tuple(sorted(p+t)))][j]+=row[i]*(-1)**sum(x>y for x in p for y in t)
    return rkmod(a)

def blocks():
    # Columns have squared length two. Compress the first marking to the
    # plus and minus spaces. Keep all scaled entries integral.
    U=trans([[int(i==j)+s*D[j][i]for j in range(16)]
             for s in (1,-1) for i in range(16) if any(D[i][j]for j in range(i+1,16))])
    assert mm(trans(U),U)==scale(I,2)
    assert mm(D,U)==[[x*(1 if j<8 else -1) for j,x in enumerate(row)] for row in U]
    mats=[mm(mm(trans(U),a),U)for a in G+[I]]
    f=mm(mm(trans(U),eps),U)
    def entry(i,j,k,l):
        # T(Z)=2*(I+sum exterior squares of g)+4*eps*eps^t.
        v=2*sum(m[i][k]*m[j][l]-m[i][l]*m[j][k] for m in mats)+4*f[i][j]*f[k][l]
        assert v%4==0
        return v//4
    ps=list(combinations(range(16),2))
    assert sum(entry(i,j,i,j) for i,j in ps)==384
    assert sum(entry(*a,*b)**2 for a in ps for b in ps)==7680
    pm=list(product(range(8),range(8,16)))
    A=[[entry(i,l,k,j) for k,l in pm] for i,j in pm]
    assert trans(A)==A
    B=mm(A,A)
    assert mm(B,A)==add(scale(B,32),scale(A,-192))
    # Traces of spectral polynomials for the eigenvalues 8 and 24.
    n24=tr(B)-8*tr(A);n8=24*tr(A)-tr(B)
    assert n24==24*16*4 and n8==8*16*12
    assert rkmod(A)==16
    wrong=[[entry(i,j,k,l) for k,l in pm] for i,j in pm]
    assert rkmod(wrong)==48
    rows=[]
    for base in (0,8):
        row=[entry(base,base+1,i,j)for i,j in combinations(range(base,base+8),2)]
        assert [wedge_injectivity(row,k)for k in (1,2)]==[8,28]
        assert wedge_injectivity(row[:1]+[0]*27,2)<28
        rows.append(row)
    # A line square becomes an outer product after the same transpose.
    for t in range(1,6):
        X=[[((i+2*j+t)**3-3*i*j)%11 for j in range(8)]for i in range(8)]
        line=[[X[i][j-8]*X[k][l-8] for k,l in pm] for i,j in pm]
        assert rkmod(line)==1
    return dict(partial_transpose_rank=16,ordinary_rank=48,multiplicities=[48,12,4],
                spectrum=[0,8,24],nondegenerate_rows=rows,wedge_ranks=[8,28])

def dimensions():
    cases=[]
    for r in range(1,6):
        for s in range(1,r+1):
            for k in range(8-s,8):
                if k>=5:continue
                if r==s:
                    assert s<16
                    cases.append([r,s,k,'lines'])
                else:
                    assert [r,s,k]==[5,4,4]
                    cases.append([r,s,k,'rank two'])
    return cases

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(geometry=geometry(),matrix=blocks(),cases=dimensions())
    folder=Path(__file__).resolve().parent/'receipts'
    folder.mkdir(exist_ok=True)
    (folder/'174_central_energy.json').write_text(json.dumps(out,indent=2)+'\n')
    print('174 passed',out['geometry'],out['cases'])
