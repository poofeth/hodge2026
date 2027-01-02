#!/usr/bin/env python3
"""Laplacian signs, displacement filtration and a missing-boundary control."""
from pathlib import Path
from itertools import product
import json

def laplace():
    # On an exterior monomial e_i iota_i tests membership, 
    # iota_i e_i tests nonmembership. Their difference includes the rough term.
    tally=[0]*17
    wrong=0
    for v in range(1<<16):
        w=sum(1 if v&(1<<j) else -1 for j in range(16))
        q=v.bit_count()
        assert w==2*(q-8)
        if q<8:
            assert -w>0
            wrong+=int(w<=0)
        tally[q]+=1
    assert tally==tally[::-1] and tally[8]==12870
    return dict(wrong_sign_rejected=wrong,dimensions=tally)

def indices():
    rows=[]
    for width in range(8):
        a=[1+i-j for i,j in product(range(width+1),repeat=2) if 1+i-j>=0]
        assert max(a)==1+width and (8 not in a)==(width<=6)
        rows.append([width,len(a),max(a),a.count(8)])
    # A quotient block from i to j>i. Left and right composition by
    # upper triangular arrows only decrease the displacement, strictly
    # when the arrow changes the level.
    eq=lt=killed=0
    for i,j,l in product(range(9),repeat=3):
        if j<=i:continue
        for p,q in ([(i,l)] if l<=j else [])+([(l,j)] if l>=i else []):
            assert q-p<=j-i and (q-p==j-i)==((p,q)==(i,j))
            eq+=int(q-p==j-i)
            lt+=int(0<q-p<j-i)
            killed+=int(q<=p)
    assert eq and lt and killed
    return dict(widths=rows,unchanged=eq,lowered=lt,killed=killed)

def bracket():
    # d is the higher-from-lower central term u; c the disallowed
    # lower-from-higher correction v. The product records coefficient of uv.
    def prod(X,Y):
        return [[sum(X[i][k][0]*Y[k][j][1]-X[i][k][1]*Y[k][j][0]
                     for k in range(2))for j in range(2)]for i in range(2)]
    def differential(X):
        return [[x+y for x,y in zip(a,b)]for a,b in zip(prod(d,X),prod(X,d))]
    z=(0,0)
    d=[[z,(1,0)],[z,z]]
    c=[[z,z],[(0,1),z]]
    error=differential(c)
    assert prod(d,d)==prod(c,c)==[[0,0],[0,0]] and error==[[1,0],[0,-1]]
    for p,q,i in product(range(2),repeat=3):
        if p>q:continue
        X=[[z,z],[z,z]]
        X[p][q]=(i,1-i)
        a=differential(X)
        assert a[0][0]==a[1][1]==0
    return dict(unfiltered_boundary=error,filtered_diagonal_rank=0)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(laplacian=laplace(),filtration=indices(),fault=bracket())
    directory=Path(__file__).resolve().parent/'receipts'
    directory.mkdir(exist_ok=True)
    (directory/'178_polar_levels.json').write_text(json.dumps(out,indent=2)+'\n')
    print('178 passed',out)
