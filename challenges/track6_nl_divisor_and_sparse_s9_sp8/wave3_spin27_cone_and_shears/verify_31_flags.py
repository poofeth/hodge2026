#!/usr/bin/env python3
"""Check the flag interpolation argument and its exterior signs.
This tests the identities in FLAGS.md and one small complete finite sample.
It does not enumerate the n=8 sample used in the existence proof.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod, comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def rank(rows,p=1009):
    basis={}
    for row in rows:
        r={x:y%p for x,y in row.items() if y%p}
        while r:
            i=min(r)
            if i not in basis:
                m=pow(r[i],-1,p)
                basis[i]={j:m*y%p for j,y in r.items()}
                break
            m=r[i]
            for j,y in basis[i].items():
                t=(r.get(j,0)-m*y)%p
                if t:
                    r[j]=t
                else:
                    r.pop(j,None)
    return len(basis)


def linear3(m,n,main):
    # Lines (1,b,d), planes ker(-c,-a,1), d=c+a*b. Both fiber
    # polynomials are quadratic after multiplying by the Pluecker norms.
    keys=sorted(product(range(-m,m+1),range(-n,n+1)),key=lambda t:-abs(t[1]))
    ix={x:i for i,x in enumerate(keys)}
    def quad(x,y):
        return (1,x,y,x*x,x*y,y*y)
    rows=[]
    pol=[]
    for b,d in keys:
        for a in range(-m,m+1):
            c=d-a*b
            if (a,c) not in ix:
                continue
            r={6*ix[b,d]+i:a**i for i in range(3)}
            r.update({6*ix[a,c]+3+i:-b**i for i in range(3)})
            rows.append(r)
            pol.append(dict(enumerate(x*y for x in quad(b,d) for y in quad(a,c))))
    k=6*len(keys)
    a,b=rank(rows),rank(pol)
    if main:
        assert k-a==b==27 and (k,len(rows),a)==(810,819,783)
    else:
        assert k-len(rows)>27 and b==27
    return dict(points_per_side=len(keys),edges=len(rows),variables=k,
                constraint_rank_mod_1009=a,polynomial_rank_mod_1009=b,
                nullity_mod_1009=k-a)


def add(A,B):
    return tuple(tuple(x+y for x,y in zip(r,s)) for r,s in zip(A,B))


def mm(A,B):
    return tuple(tuple(sum(x*y for x,y in zip(r,s)) for s in zip(*B)) for r in A)


def trans(i,j,x,n=8):
    return tuple(tuple(int(a==b)+x*int(a==i and b==j) for b in range(n)) for a in range(n))


def word(i,j,t):
    if i==j+1:
        return [(i,t)]
    # [I+t E_(i,i-1), I+E_(i-1,j)]
    a,b=word(i,i-1,t),word(i-1,j,1)
    return a+b+[(k,-u) for k,u in reversed(a)]+[(k,-u) for k,u in reversed(b)]


def generators():
    ident=trans(0,0,0)
    lengths=[]
    for i in range(1,8):
        for j in range(i):
            r=word(i,j,i-2*j+1)
            h=ident
            for k,t in r:
                h=mm(h,trans(k,k-1,t))
            assert h==trans(i,j,i-2*j+1)
            if i>=j+2 and i-2*j+1:
                g=ident
                for k,t in r[:-1]:
                    g=mm(g,trans(k,k-1,t))
                assert g!=h
            lengths.append(len(r))
    # Three-point grid on an affine chart of each incident projective fiber.
    def dim(r,nodes):
        def rows():
            for v in product(nodes,repeat=r-1):
                w=(1,)+v
                yield {r*i+j:w[i]*w[j] for i in range(r) for j in range(i,r)}
        return rank(rows())
    ranks=[dim(i,range(3)) for i in range(1,9)]
    assert ranks==[comb(i+1,2) for i in range(1,9)]
    assert dim(8,range(2))<ranks[-1]
    return dict(elementary_words=len(lengths),total_simple_steps=sum(lengths),
                largest_word=max(lengths),fiber_ranks=ranks)


def cliff(s):
    # Column representation of one spatial Clifford generator.
    a=((1,),)
    for t in s:
        b={'I':((1,0),(0,1)), 'X':((0,1),(1,0)), 'Z':((1,0),(0,-1)),
           'J':((0,1),(-1,0))}[t]
        a=tuple(tuple(x*y for x in u for y in v) for u in a for v in b)
    return tuple(zip(*a))


def parity(p):
    return (-1)**sum(i>j for i,j in combinations(p,2))


def coord(i,j):
    # The sorted wedge e_i(top) wedge e_(j^c)(bottom), with sign
    # chosen so that the reflection has coefficient u_i u_j.
    jc=tuple(z for z in range(8) if z not in j)
    return i+tuple(z+8 for z in jc),parity(j+jc)


def generator_checks():
    # Check every basis wedge, not just decomposable spatial projectors.
    cmat=[cliff(s) for s in ('XII','ZII','JJI','JXJ','JZJ')]
    n=8
    sizes=[]
    for k in range(n+1):
        sub=list(combinations(range(n),k))
        sizes.append(len(sub)**2)
    assert sum(sizes)==comb(16,8)
    checks=changes=0
    for c in cmat:
        columns=[next((i,v) for i,v in enumerate(col) if v) for col in c]
        for k in range(n+1):
            sub=list(combinations(range(n),k))
            for i,j in product(sub,repeat=2):
                p,eps=coord(i,j)
                direct={}
                for s,x in enumerate(p):
                    y,t=columns[x%8]
                    if x<8:
                        y+=8
                        t=-t
                    if y in p:
                        continue
                    pp=p[:s]+(y,)+p[s+1:]
                    direct[tuple(sorted(pp))]=eps*t*parity(pp)
                # Exterior creation on both indices and its negative transpose.
                formula={}
                for y,(x,t) in enumerate(columns):
                    if x not in i and y not in j:
                        p1,p2=i+(x,),j+(y,)
                        pp,z=coord(tuple(sorted(p1)),tuple(sorted(p2)))
                        formula[pp]=z*t*parity(p1)*parity(p2)
                    elif x in i and y in j:
                        p1,p2=tuple(a for a in i if a!=x),tuple(a for a in j if a!=y)
                        pp,z=coord(p1,p2)
                        formula[pp]=-z*t*parity(p1+(x,))*parity(p2+(y,))
                        changes+=1
                assert direct==formula
                checks+=1
    assert changes and checks==5*comb(16,8)
    return dict(components=sizes,basis_checks=checks,downward_sign_faults=changes)


def dims(n):
    # Weyl dimension, used to give the sizes of the dual spaces.
    def size(d):
        z=prod(Q(d[i]-d[j]+j-i,j-i) for i,j in combinations(range(n),2))
        assert z.denominator==1
        return int(z)
    layer=[size([4]*k+[0]*(n-k)) for k in range(n+1)]
    pair=[size([4]*k+[2]+[0]*(n-k-1)) for k in range(n)]
    assert pair==pair[::-1] and layer==layer[::-1]
    assert pair[0]==comb(n+1,2) and layer[1]==comb(n+3,4)
    if n==3:
        assert pair[1]==27
    return dict(fourth_moments=layer,flag_tests=pair)


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    a=linear3(4,7,True)
    b=linear3(4,6,False)
    out=dict(full_sample_n3=a,truncated_sample_n3=b,
             generators=generators(),exterior=generator_checks(),
             sample_dimensions=dims(3),spatial_dimensions=dims(8),
             controls=['truncate both height intervals by one at each end',
                       'drop last transvection','use only two fiber nodes',
                       'use the same sign for the two exterior moves'],
             scope='Identity checks and a complete three-dimensional sample. '
                   'The general finite support and its positive masses are proved in FLAGS.md.')
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/31_flags.json').write_text(json.dumps(out,indent=2)+'\n')
    print('31 flag identities passed',a['nullity_mod_1009'],out['exterior']['basis_checks'])


if __name__=='__main__':
    main()
