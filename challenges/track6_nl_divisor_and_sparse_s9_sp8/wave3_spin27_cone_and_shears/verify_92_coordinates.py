#!/usr/bin/env python3
"""Signed matrices, curve components, node charts, and determinant scales."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,permutations,product,combinations_with_replacement
from math import factorial,comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
W=tuple(x for x in range(512) if (x>>2).bit_count()%2==0)
ID=tuple((j,1) for j in range(16))


def q(x):
    return ((x>>2).bit_count()//2+(x&3!=0))&1


def word(w):
    v=list(ID)
    for k,z in enumerate(w):
        for j,(i,s) in enumerate(v):
            h=8>>k
            if (z=='J' and not i&h) or (z=='Z' and i&h):s=-s
            if z in 'XJ':i^=h
            v[j]=i,s
    return tuple(v)


def scale(x,z):
    return tuple((i,a*z) for i,a in x)


def mul(x,y):
    return tuple((x[i][0],x[i][1]*c) for i,c in y)


def conj(x):
    return tuple((i,c.conjugate()) for i,c in x)


def apply(x,v):
    f=[0]*16
    for j,(i,c) in enumerate(x):f[i]=c*v[j]
    return f


G=[word(t+'I') for t in ['JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ']]
C=[ID,word('IIIJ'),scale(word('IIIX'),1j),scale(word('IIIZ'),1j)]
EPS=C[1]


def product_matrix(x):
    a=C[x&3]
    for i,g in enumerate(G):
        if x>>(i+2)&1:a=mul(g,a)
    return a


def pauli():
    X={x:product_matrix(x) for x in W}
    H={x:scale(m,1j**q(x)) for x,m in X.items()}
    J=[mul(g,EPS) for g in G]
    for i in W:
        h=H[i]
        assert mul(h,h)==ID and mul(X[i],EPS)==mul(EPS,conj(X[i]))
        assert sum(z for j,(k,z) in enumerate(h) if j==k)==16*(i==0)
        assert all(h[j][1].conjugate()==h[k][1] for j,(k,z) in enumerate(h))
        for l,g in enumerate(J):
            assert mul(g,conj(h))==scale(mul(h,g),(-1)**(q(i)^(i>>(l+2)&1)))
    for x,y in combinations(W,2):
        assert mul(H[x],H[y])==scale(mul(H[y],H[x]),(-1)**(q(x)^q(y)^q(x^y)))
    skew=[]
    for x in W:
        d=mul(X[x],EPS)
        assert all(d[i]==(j,(-1)**(1+q(x))*s) for j,(i,s) in enumerate(d))
        if not q(x):skew.append(d)
    assert len(skew)==120
    return H


def extend(s,w):
    return s+tuple(sorted(x^w for x in s))


def maximal():
    ok={x:{y for y in W if q(x^y)==q(x)^q(y)} for x in W}
    V=[(0,)]
    for _ in range(4):
        V=[extend(t,x) for t in V for x in W if x>t[-1] and
           ok[x].issuperset(t) and all((x^y)>=x for y in t)]
    return V


def unitary(H):
    K=maximal()
    assert len(K)==2295
    sizes=Counter()
    symp={x:{y:q(x)^q(y)^q(x^y) for y in W} for x in W}
    for R in K:
        # Each character appears once. The other columns come from the
        # full signed-permutation action, which is transitive on characters.
        h=[H[R[1<<j]] for j in range(4)]
        sizes[len({H[x][0][0] for x in R})]+=1
        v=[1]+[0]*15
        sgn=[]
        for g in h:
            w=apply(g,v)
            z=-1 if all(a+b==0 for a,b in zip(v,w)) else 1
            v=[a+z*b for a,b in zip(v,w)]
            sgn.append(z)
        assert all(apply(g,v)==[z*a for a in v] for z,g in zip(sgn,h))
        d=[x for x in v if x]
        r=len(d)
        assert r in (1,2,4,8,16)
        # The normalize-and-clear factor has Gaussian norm 16/r.
        z=(1+1j)**(4-(r.bit_length()-1))
        scaled=[z*a/d[0] for a in v]
        assert all(t.real==int(t.real) and t.imag==int(t.imag) for t in scaled)
        assert sum((t*t.conjugate()).real for t in scaled)==16
        u,v,w,z=(symp[R[1<<k]] for k in range(4))
        assert len({(u[r],v[r],w[r],z[r]) for r in W})==16
    assert sizes[16]>0
    return dict(sorted(sizes.items()))


def grids(h):
    # The missing label is the free elliptic coordinate. Every divisor
    # index must otherwise occur, with exactly one occurrence per index.
    C=list(permutations(range(h)))
    adj=Counter()
    for row in C:
        k=row.index(0)
        for j in range(1,h):
            vals=list(row)
            vals[k]=j
            adj[tuple(vals)]+=1
    assert set(adj.values())=={2} and len(adj)==factorial(h)*(h-1)//2
    n=Counter(t.index(0) for t in C)
    p=factorial(h-1)**2
    assert all(n[i]*n[j]==p for i,j in product(range(h),repeat=2))
    assert sum(n[i]*n[j] for i,j in product(range(h),repeat=2) if i!=j)==h*(h-1)*p
    # An unfiltered diagonal pair maps to one elliptic factor. The
    # pulled-back theta is trivial on the anti-diagonal. A flat correction
    # nonzero on the first list and zero on the second kills its cohomology.
    separating_pairs=sum(bool((x-y)%8) for x,y in product(range(8),repeat=2))
    assert separating_pairs==56
    return dict(components=len(C),nodes=len(adj),per_ordered_pair=p,
                equal_coordinate_pairs=h*p)


def local():
    # Matrix with determinant xy-r^2. Verify both changes of generators
    # and a false chart with one reversed off-diagonal sign.
    count=0
    for x,r in product([Q(-7),Q(1,8),Q(5,2)],[Q(-3),Q(0),Q(1,2)]):
        y=r*r/x
        assert x*y-r*r==0
        assert y-r*(r/x)==0 and -r+x*(r/x)==0
        if r:
            assert y*(r/y)-r==0 and -r*(r/y)+x==0
            assert x*y+r*r!=0
            count+=1
    return count


def integrals(s,v,p,m,sign):
    # W=p I+v T(Z), s equals trace W. Sums of rank-two projectors
    # give (s/8) times the identity. m is the common multiplicity.
    assert 120*p+384*v==s
    assert (48+21*(-8)+63*8)==384
    d=64**2
    c=Q(v)*d*d*m
    assert sign*c>0
    C=c/5
    assert C.denominator==1
    # The n coefficients are exact polynomials indexed in ascending order.
    L=[-s*d*m//8,s*m]
    B=[int(m*d*d*p),2*L[0],L[1]]
    polar=[L[0]**2-B[0],2*L[0]*L[1]-B[1],L[1]**2-B[2]]
    assert polar[2]==s*m*(s*m-1)>0
    # The dual determinant incidence gives c_2(V), with the opposite
    # sign from ch_2(V). Its P0 part is C, independent of the twist.
    return dict(rank=s*m,c1=L,twice_c2_polar_before_Z=polar,c2_Z=int(c),
                primitive_scale=int(C),pair_over_cut_degree_to_12=int(C)*161280*factorial(12))


def main():
    hist=unitary(pauli())
    grid={h:grids(h) for h in (2,4,8)}
    a=2*factorial(7)**2
    laws=[integrals(47880,Q(105,4),315,1,1),
          integrals(1607040,135,12960,a,1),
          integrals(1557360,-135,13410,a,-1)]
    assert laws[1]['primitive_scale']+laws[2]['primitive_scale']==0
    assert laws[1]['rank']!=laws[2]['rank']
    # Every cubic or lower monomial occurs on some coordinate triple.
    # At degree four there are exactly 35 exceptions.
    invisible=[]
    for r in range(6):
        count=sum(comb(7,k)*comb(r-1,k-1) for k in range(4,min(r,7)+1))
        assert count==sum(len(set(t))>3 for t in combinations_with_replacement(range(7),r))
        invisible.append(count)
    assert invisible==[0,0,0,0,35,161]
    result=dict(uniform_support_sizes=hist,grid=grid,negative_local_models=local(),
                degree=64**2,laws=laws,invisible_monomials=invisible)
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/92_coordinates.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)


if __name__=='__main__':
    main()
