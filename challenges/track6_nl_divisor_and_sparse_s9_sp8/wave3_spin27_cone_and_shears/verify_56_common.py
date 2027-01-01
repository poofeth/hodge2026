#!/usr/bin/env python3
"""One common inverse of centered D4 products. Fractions only."""
from collections import defaultdict
from fractions import Fraction as Q
from math import comb, factorial, prod
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
SUPPORT = [(5,23),(5,30),(6,18),(7,8),(8,13),(8,23),(9,16),(10,10),
           (10,11),(10,13),(10,14),(10,18),(10,39),(11,10),(11,18),
           (11,26),(12,14),(13,19),(13,23),(14,5),(14,28)]


def critical():
    # The single-factor coefficients of verifier 37, in descending powers.
    f = [Q(k,29) for k in (29,216,1036,616,3630,616,1036,216,29)]
    g = [Q(k,116) for k in (0,11,66,165,220,165,66,11,0)]
    mom = [Q(1)]
    for j in range(1,9):
        u = 16-2*j
        lhs = 10752*g[j]+2*j*(2*j-1)*f[j]
        rhs = 10752*g[j-1]+(u+2)*(u+1)*f[j-1]
        mom.append(mom[-1]*rhs/lhs)
    assert mom == mom[::-1]
    det = mom[2]*mom[4]-mom[3]**2
    assert det < 0 and mom[0]*mom[2] > mom[1]**2
    return dict(moments=mom,minor_23=det)


def term(i,j):
    # Top polarization of Z^i h^(2j) times exp(u h+v p).
    c = prod((16-2*k)*2*(12-k) for k in range(i))
    return {(2*(8-i-j-b),2*b):c*comb(8-i,b)*factorial(16-2*i-2*b)//
            factorial(16-2*i-2*b-2*j) for b in range(9-i-j)}


def lin(cols,wts):
    v = defaultdict(Q)
    for vj,wt in zip(cols,wts,strict=True):
        for k,c in vj.items():
            v[k] += wt*c
    return {k:c for k,c in v.items() if c}


def gaussian(a,w=Q(1)):
    return lin([term(i,j) for i in range(9) for j in range(9-i)],
               [w**(i+j)*((a-3)/2)**j/(factorial(i)*factorial(j))
                for i in range(9) for j in range(9-i)])


def field(poly):
    out = defaultdict(Q)
    for (i,j),c in poly.items():
        out[i,j+1] += (16-2*i-j)*c
        if j:
            out[i+2,j-1] += c*j
            out[i,j-1] -= c*j
    return {k:c for k,c in out.items() if c}


def kernel(cols):
    """Rational nullspace, treating sparse input dictionaries as columns."""
    rows = [[Q(c.get(k,0)) for c in cols] for k in sorted(set().union(*cols))]
    piv = []
    for j in range(len(cols)):
        t = len(piv)
        m = next((l for l in range(t,len(rows)) if rows[l][j]),None)
        if m is None:
            continue
        rows[t],rows[m] = rows[m],rows[t]
        r = [a/rows[t][j] for a in rows[t]]
        for i,row in enumerate(rows):
            if i!=t and row[j]:
                rows[i] = [v-row[j]*q for v,q in zip(row,r)]
        rows[t] = r
        piv.append(j)
    out = []
    for f in set(range(len(cols)))-set(piv):
        v = [Q(i==f) for i in range(len(cols))]
        for i,p in enumerate(piv):
            v[p] = -rows[i][f]
        assert not lin(cols,v)
        out.append(v)
    return len(piv),out


def eval2(p,u,v):
    return sum(c*u**a*v**b for (a,b),c in p.items())


def invert(p,x,y,s=Q(1,2)):
    dx = x-s
    d = dx*dx+y*y
    return d**8*eval2(p,1+dx/d,y/d)


def show(p):
    assert not field(p)
    # Independently use the defining inversion on a 17 by 17 grid.
    # First recover its axial polynomial by binomial expansion.
    r = [Q(0)]*17
    for (i,j),c in p.items():
        if j:
            continue
        for l in range(i+1):
            for h in range(17-l):
                r[h] += c*comb(i,l)*comb(16-l,h)*Q(-1,2)**(16-l-h)
    assert not any(r[1::2])
    for x in range(-8,9):
        for y in range(-8,9):
            assert invert(p,x,y) == sum(r[2*j]*(x*x+y*y)**j for j in range(9))
    assert r[16] == eval2(p,1,0) > 0
    z = [r[16-2*i]/term(i,0)[16-2*i,0]/r[16] for i in range(9)]
    assert z[0] == 1 and z[1] > 0
    return dict(output_rank_multiplier=r[16],normalized_Z_coefficients=z)


def main():
    neg = critical()
    allcols = [term(i,j) for i in range(9) for j in range(9-i)]
    assert kernel(allcols)[0] == 25
    assert kernel(list(map(field,allcols)))[0] == 20
    h = gaussian(Q(1))
    parts = [{k:c for k,c in h.items() if sum(k)==16-2*j} for j in range(9)]
    rank,null = kernel(list(map(field,parts)))
    assert rank==8
    moms = [Q(1,prod(50-4*r for r in range(1,j+1))) for j in range(9)]
    assert [m/null[0][0] for m in null[0]]==moms
    special = show(lin(parts,moms))
    special['moments'] = moms
    assert field(lin(parts,[m**2 for m in moms]))
    cols = [gaussian(Q(a,10),Q(i*i,6480)) for a,i in SUPPORT]
    rank,null = kernel(list(map(field,cols)))
    assert rank==20 and len(null)==1 and min(null[0])>0
    wt = [v/sum(null[0]) for v in null[0]]
    p = lin(cols,wt)
    full = show(p)
    assert Q(1243,10**5) < full['normalized_Z_coefficients'][1] < Q(1244,10**5)
    full['column_rank'] = rank
    full['pre_rank_weights'] = [dict(a=Q(a,10),w=Q(i*i,6480),weight=v)
                                for (a,i),v in zip(SUPPORT,wt,strict=True)]
    assert field(lin(cols,wt[::-1]))
    assert invert(p,1,0,Q(2,5)) != invert(p,0,1,Q(2,5))
    bad_rank,bad_null = kernel([field(cols[0])]+list(map(field,cols[:-1])))
    assert bad_rank==20 and len(bad_null)==1 and min(bad_null[0])<0
    out = dict(single_critical=neg,unit_axis=special,positive_simplex=full,
               rejected=['squared scale moments','reversed ranks','wrong final twist',
                         'duplicate a vertex and delete one'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/56_common.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
    print('one-axis law',special['normalized_Z_coefficients'][1])
    print('simplex',rank,float(min(wt)),float(full['normalized_Z_coefficients'][1]))


if __name__=='__main__':
    main()
