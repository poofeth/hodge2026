#!/usr/bin/env python3
"""An exact full-character lattice system with strongly connected slope graph."""
from collections import defaultdict, Counter
from itertools import product, combinations
from fractions import Fraction as Q
from math import prod, comb, factorial
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
SUPPORT = [(5,23),(5,30),(6,18),(7,8),(8,13),(8,23),(9,16),(10,10),
           (10,11),(10,13),(10,14),(10,18),(10,39),(11,10),(11,18),
           (11,26),(12,14),(13,19),(13,23),(14,5),(14,28)]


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


def simplex():
    cols = [gaussian(Q(a,10),Q(i*i,6480)) for a,i in SUPPORT]
    r,k=kernel(list(map(field,cols)))
    assert r==20 and len(k)==1 and min(k[0])>0
    mu=[x/sum(k[0]) for x in k[0]]
    z=show(lin(cols,mu))['normalized_Z_coefficients']
    rho=11*z[2]/(6*z[1]**2)
    assert Q(11,21)<rho<1 and Q(11,27)<rho
    return mu,rho,z


def comparison(i,j):
    a,b=SUPPORT[i]
    c,d=SUPPORT[j]
    x=Q(d*d,b*b)
    lo,hi=sorted([x,x*c/a])
    # Evaluate at 1 using nine nodes where t Sigma_j <= Sigma_i.
    if hi<=1:
        return lo**(-18)
    grid=[Q(8+k,16)/hi for k in range(9)]
    row=[]
    for u in grid:
        assert 0<lo*u<=hi*u<=1
        row.append(prod((1-v)/(u-v) for v in grid if v!=u))
    assert all(sum(r*u**p for r,u in zip(row,grid))==1 for p in range(9))
    return sum(c/(lo*t)**18 for c,t in zip(row,grid) if c>0)


def palette(mu):
    n=len(SUPPORT)
    assert n==21
    # Continue until the moment comparison proves strict positivity.
    bound=[sum(mu[j]*comparison(i,j) for j in range(n))/mu[i] for i in range(n)]
    m=1
    while 3**m<=40*max(bound):
        m+=1
    M=3**m
    assert M>840
    eta=Q(40,M)
    gain=1-21*eta
    color=list(combinations(range(n),2))
    # Each pair gets two disjoint adjacent pairs of residues. One
    # always occurs across a ternary change of the first factor.
    marks=[]
    for i,j in color:
        l=len(marks)
        marks.extend([i,j,i,j])
        assert all(any((s-t)%3!=1 for s in (l,l+2)) for t in range(3))
    assert Counter(marks)=={i:40 for i in range(n)}
    # The suffix-only coloring can miss a pair for one carry.
    assert any(not any((s-t)%3!=1 for s in [0]) for t in range(3))
    a=[[Q(i==j)*gain+eta for j in range(n)] for i in range(n)]
    inv=[[(Q(i==j)-eta)/gain for j in range(n)] for i in range(n)]
    assert all(sum(x*y for x,y in zip(a[i],inv[j]))==int(i==j)
               for i,j in product(range(n),repeat=2))
    assert Q(28,100)<min(1-eta*c for c in bound)
    assert min(1-3*eta*c for c in bound)<=0
    # A genuinely impossible small grid size based on constants alone.
    fail=next(j for j in range(m) if 3**j>840)
    assert min(mu)<Q(40,3**fail)
    assert min(sum(x*y for x,y in zip(row,mu)) for row in inv)>0
    return dict(low_digits=m,modulus=M,overrides_per_color=40,
                pair_count=len(color),min_comparison_margin=min(1-eta*c for c in bound),
                previous_bound_margin=min(1-3*eta*c for c in bound),
                bad_small_digit_count=fail,wrong_small_margin=min(mu)-Q(40,3**fail))


def unit(i):
    return tuple(int(i==k) for k in range(8))


def blend(x,y,k):
    return tuple(u+k*v for u,v in zip(x,y))


def outer(u,v):
    return tuple(x*y for x in u for y in v)


def basis():
    a=list(range(8))
    return [(unit(i),unit((i+1)%8)) for i in a]+[
        (blend(unit(i),unit(j),1),blend(unit(i),unit(j),-1)) for i,j in combinations(a,2)]


def lattice():
    frames=basis()
    assert len(frames)==36
    def coords(w):
        a=[w[i]*(w[i]-sum(w[j] for j in range(8) if i!=j)) for i in range(8)]
        a.extend(w[i]*w[j] for i,j in combinations(range(8),2))
        p=[outer(v,v) for v,_ in frames]
        assert tuple(sum(t*x for t,x in zip(a,z)) for z in zip(*p))==outer(w,w)
        return a
    for i,(u,v) in enumerate(frames):
        assert coords(u)==[int(k==i) for k in range(36)]
        assert sum(x*x-y*y for x,y in zip(u,v))==sum(x*y for x,y in zip(u,v))==0
    extra=[]
    for i,j in combinations(range(8),2):
        a=coords(blend(unit(i),unit(j),-1))
        assert sum(a)==3 and sorted(t for t in a if t)==[-1,2,2]
        extra.append(a)
    for ix in combinations(range(8),5):
        a=coords([int(i in ix) for i in range(8)])
        assert sum(a)==-5 and sorted(t for t in a if t)==[-3]*5+[1]*10
        extra.append(a)
    assert all(0 in t and sum(t)%7 for t in extra)
    # A parity error in one diagonal coordinate passes the two-coordinate
    # shift but changes the increments for set size five.
    f=[i%2 for i in range(-5,6)]
    assert len(set(f[i+2]-f[i] for i in range(9)))==1
    assert len(set(f[i+3]-f[i] for i in range(8)))>1
    return len(extra)


def fans(m):
    d=1
    while d<=3**m:
        d*=10
    high=[d*10**i for i in range(36)]
    assert all(x%7 for x in high)
    lower_budget=4*sum(3**i for i in range(m))
    moves=set()
    def fan(v,w,k):
        a,b,c=outer(v,v),outer(w,w),blend(outer(v,w),outer(w,v),1)
        positions=[tuple(2*k*s*y for y in t)
                   for t in [blend(a,b,1),blend(a,b,-1),c] for s in (-1,1)]
        assert len(set(positions))==6
        assert max(abs(x) for row in positions for x in row)<=4*k
        aa,bb=positions[0:2]
        for r in positions[2:]:
            for l in [blend(r,aa,-1),blend(bb,r,-1)]:
                assert all(z%2==0 for z in l)
        steps={tuple(x-y for x,y in zip(r,aa)) for r in positions[2:]}
        assert {tuple(x-y for x,y in zip(bb,r)) for r in positions[2:]}==steps
        assert not steps&moves
        moves.update(steps)
        assert tuple(4*k*x for x in a) in steps
        return steps
    for i in range(m):
        fan(unit(0),unit(1),3**i)
    for j,(v,w) in enumerate(basis()):
        k=high[j]
        assert lower_budget<2*k
        lower_budget+=8*k
        fan(v,w,k)
        step=4*k
        assert {step*r%7 for r in range(7)}==set(range(7))
        # Overlapping offset centers allow independently chosen source
        # and sink lifts of each adjacent pair, using even multiples
        # to keep the distance odd.
        for x,y in product(range(7),repeat=2):
            for sgn in [-1,1]:
                l=next(j for j in range(0,13,2) if (x+sgn*j*step)%7==0)
                r=next(j for j in range(0,13,2) if (y+sgn*j*step)%7)
                assert (1+sgn*(r-l)*step)%2
    rank=6**(36+m)
    return dict(high_scale=d,total_factors=m+36,fiber_rank=rank,
                ordered_step_directions=2*len(moves),twice_coordinate_radius_bound=lower_budget)


def coefficients():
    # On one fan R_j=e_(j,0)+e_(5,j'). The diagonal of each
    # [R_j,R_j^t] separates positions jointly.
    values=[[] for i in range(6)]
    for j,p in enumerate([2,1,4,3],1):
        for i in range(6):
            values[i].append(int(i==j)+int(i==5)-int(i==0)-int(i==p))
    assert len({tuple(x) for x in values})==6
    assert len({tuple(x[:2]) for x in values})<6
    return values


def main():
    mu,rho,z=simplex()
    p=palette(mu)
    out=dict(rho=rho,z1=z[1],z2=z[2],palette=p,grid=fans(p['low_digits']),
             additional_directions=lattice(),one_fan_separation=coefficients(),
             rejected=['one residue pair loses an edge at a ternary carry',
                       'negative zeroth moment with too few factors',
                       'parity fault on a five-coordinate shift',
                       'two coefficient commutators do not separate six vertices'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/85_grid.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
    print('low digits',p['low_digits'],'factors',out['grid']['total_factors'],
          'rho',float(rho),'relative margin',float(p['min_comparison_margin']))


if __name__=='__main__':
    main()
