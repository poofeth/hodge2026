#!/usr/bin/env python3
"""Check the common coefficient ring, all branch jets, and the four-column reduction."""
from itertools import combinations_with_replacement, permutations, product
from math import comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
AX=tuple(range(7))


def monomials(j):
    return list(combinations_with_replacement(AX,j))


def glued(rows):
    seen={}
    for i,r in enumerate(rows):
        for w in r:
            if i in w:return False
        for d in range(7):
            for w in monomials(d):
                if i not in w:
                    v=r.get(w,0)
                    if w in seen and seen[w]!=v:return False
                    seen[w]=v
    return True


def truncate(f):
    return {w:v for w,v in f.items() if len(w)<7 and v}


def mul(f,g):
    h={}
    for a,x in f.items():
        for b,y in g.items():
            k=tuple(sorted(a+b))
            if len(k)<7:h[k]=h.get(k,0)+x*y
    return truncate(h)


def ring():
    counts=[]
    per=[]
    for d in range(9):
        w=monomials(d)
        seen={x for i in AX for x in w if i not in x}
        invis=set(w)-seen
        counts.append(len(seen))
        per.append(sum(1 for x in w if 0 not in x))
        assert len(w)==comb(6+d,6) and per[-1]==comb(5+d,5)
        if d<=6:assert not invis
        if d==7:assert invis=={AX}
    assert sum(counts[:7])==1716 and sum(per[:7])==924
    f={w:sum((i+2)*(k+3) for k,i in enumerate(w))+1 for d in range(7) for w in monomials(d)}
    rows=[{w:v for w,v in f.items() if i not in w} for i in AX]
    assert glued(rows)
    # The ambiguous coefficient (1,1,2) must agree on every branch
    # where it is visible. A term in order seven may be private.
    rows[0][(1,1,2)]+=1
    assert not glued(rows)
    rows[0][(1,1,2)]-=1
    rows[0][(1,)*7]=77
    assert glued(rows)
    # Test multiplication of shared polynomials and distinct tails.
    g={(i,):i+1 for i in AX}|{(i,i,j):i+j+2 for i,j in product(AX,repeat=2) if i<=j}
    joint=mul(f,g)
    for i,r in enumerate(rows):
        assert mul(r,{w:v for w,v in g.items() if i not in w})=={w:v for w,v in joint.items() if i not in w}
    # In degree 7 the extra tangent generators of the pinched base
    # are the branch coefficients modulo those obtained by products.
    extra=7*per[7]-counts[7]
    return dict(shared_coefficients=sum(counts[:7]),per_hyperplane=sum(per[:7]),
                linear_matching_equations=7*sum(per[:7])-sum(counts[:7]),
                common_degree_ranks=counts[:7],degree_seven_kernel=[list(AX)],
                private_generators_mod_products=extra,tangent_dimension=7+extra)


def det(M):
    a={}
    for p in permutations(range(len(M))):
        r={(): (-1)**sum(i>j for i,j in zip_indices(p))}
        for i,c in enumerate(p):r=mul(r,M[i][c])
        for k,v in r.items():a[k]=a.get(k,0)+v
    return truncate(a)


def zip_indices(p):
    return ((v,w) for k,v in enumerate(p) for w in p[k+1:])


def sample():
    # A Schur complement at a corank-two point. The two lower rows
    # involve all seven parameters after translation. Work at the
    # moving critical section, with a general moving upper block.
    one={():1}
    L=[{(j,):(i+1)*(j+1)%(i+4)+1 for j in AX} for i in range(8)]
    M=[[one,{},L[0],L[1]],[{},one,L[2],L[3]]]
    for i in range(2):
        row=[L[4+2*i],L[5+2*i]]
        for j in (2,3):
            a=mul(row[0],M[0][j])
            for w,v in mul(row[1],M[1][j]).items():a[w]=a.get(w,0)+v
            row.append(a)
        M.append(row)
    assert det(M)=={}
    for i in AX:
        assert not det([[{w:v for w,v in a.items() if i not in w} for a in row] for row in M])
    # Perturb two lower Schur entries with total degree 6.
    M[2][2][(0,1,2)]=1
    M[3][3][(3,4,5)]=-3
    assert det(M)=={tuple(range(6)):-3}
    return dict(corrected_nonzero_terms=0,planted_degree=6,planted_coefficient=-3,
                detected_by_omission=6)


def main():
    data=dict(base=ring(),local=sample())
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/102_jets.json').write_text(json.dumps(data,indent=2)+'\n')
    print(data)


if __name__=='__main__':
    main()
