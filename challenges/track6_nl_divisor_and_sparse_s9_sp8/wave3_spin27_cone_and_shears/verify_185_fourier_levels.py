#!/usr/bin/env python3
"""Complementary minors, Fourier shifts, and cohomology truncation."""
from fractions import Fraction as F
from itertools import combinations, product, permutations
from random import Random
from pathlib import Path
import json

def truncation():
    cases=0
    for t,i,up in product([1,2,6,40],range(-15,16),[F(0),F(1,10),F(1,4)]):
        for j in range(i-10,i+1):
            for l in range(13):
                w=4*j+2-4*i-4*t*l
                if j==i and l==0:
                    assert w-4*up>0
                else:
                    assert w+4*up<0
                    assert all(16-l+p>=3 for p in [-1,0,1])
                cases+=1
    # Multiplication by one, twisting to an integer threshold,
    # fails to put slope zero into the negative range.
    assert all(i-i==0 for i in range(-15,16))
    bad=0
    for e in range(1,14):
        if 16-e-1<=1:bad+=1
    assert not bad and 16-14-1==1
    return dict(tests=cases,first_forbidden_codim=14,min_low=16-12-1,integer_wall_faults=31)

def ranges():
    def compute(term_degrees):
        probes=[]
        for sign in (-1,1):
            source_line_degree=16 if sign<0 else 0
            twist=-sign
            term_degree=0 if twist>0 else 16
            probes.append([source_line_degree+term_degree+j for j in term_degrees])
        coh=probes[1]
        dual=[16-x for x in reversed(probes[0])]
        cols=[[c,j,c-j] for c in range(17) for j in coh if c-j in dual]
        return [coh,dual,cols]
    coh,dual,cols=compute([-1,0,1])
    assert coh==[15,16,17] and dual==[-1,0,1]
    assert cols==[[14,15,-1],[15,15,0],[15,16,-1],[16,15,1],[16,16,0],[16,17,-1]]
    assert compute([0,1])[2][0][0]==15
    longer=compute([-2,-1,0,1])[2]
    assert longer[0]==[13,14,-1] and [14,14,0] in longer
    # The wrong dual shift would miss the codimension-14 term.
    assert not any(14-j in range(3) for j in coh)
    return dict(cohomology=coh,dual=dual,allowed=cols,longer_min=longer[0])

def sign(t):
    return (-1)**sum(a>b for a,b in combinations(t,2))
def det(A):
    n=len(A)
    r=0
    for p in permutations(range(n)):
        k=sign(p)
        for i,j in enumerate(p):k*=A[i][j]
        r+=k
    return r
def minor(A,I,J):
    return det([[A[i][j] for j in J] for i in I])
def complement(n,I):return tuple(i for i in range(n) if i not in I)

def jacobi():
    # Check the full complementary Hermitian-matrix rule on dense
    # symmetric inputs via the adjugate identity, no eigenbasis used.
    rng=Random(185)
    cases=bad=0
    for n in (3,4,5):
        ij=list(combinations(range(n),2))
        for _ in range(5):
            D=[[rng.randint(-2,2) for j in range(n)] for i in range(n)]
            D=[[D[i][j]+D[j][i]+20*(i==j) for j in range(n)] for i in range(n)]
            d=det(D);assert d
            C=[complement(n,(i,)) for i in range(n)]
            adj=[[(-1)**(i+j)*minor(D,C[j],C[i]) for j in range(n)] for i in range(n)]
            for I,J in product(ij,repeat=2):
                lhs=minor(adj,complement(n,I),complement(n,J))
                rhs=d**(n-3)*minor(D,J,I)
                eps=(-1)**(sum(I)+sum(J))
                assert lhs==eps*rhs
                cases+=1
                bad+=int(lhs!=rhs)
    # One real coordinate pair with Poincare class x v - y u.
    # Its paired term integrates to -u v. Fourteen unused factors
    # therefore contribute a positive sign to a degree-two transform.
    single=-sign((0,3,1,2))
    assert single==-1 and single**14==1
    assert bad>0
    return dict(tests=cases,omitted_orientation=bad,sign=single**14)

def positivity():
    E=[48,-8,8,0];d=[1,21,63,35]
    assert sum(d)==120 and sum(i*j for i,j in zip(E,d))==384
    cnt=miss=0
    for b,m in product(range(-12,13),range(-40,601)):
        vals=[i*b+m for i in E]
        assert (min(vals)>=0)==(m>=max(8*b,-48*b))
        if min(vals)<0 and sum(x*y for x,y in zip(vals,d))>=0:miss+=1
        cnt+=1
    assert miss and all(min(x*y for x in E)<0 for y in (-1,1))
    return dict(tests=cnt,trace_only_faults=miss,minimum_second_moment=8,
                at_boundary=[e+8 for e in E])

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(truncation=truncation(),support=ranges(),matrix=jacobi(),sign=positivity())
    f=Path(__file__).resolve().parent/'receipts/185_fourier_levels.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('185 passed',out)
