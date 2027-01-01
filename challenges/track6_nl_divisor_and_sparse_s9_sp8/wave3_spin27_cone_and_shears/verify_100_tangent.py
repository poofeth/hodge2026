#!/usr/bin/env python3
"""Tangent obstruction of the split six-plane determinant and the node model."""
from itertools import combinations, product
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def word(w):
    a=[[1]]
    for z in w:
        b={'I':[[1,0],[0,1]],'X':[[0,1],[1,0]],'J':[[0,1],[-1,0]],'Z':[[1,0],[0,-1]]}[z]
        a=[[x*y for x in u for y in v] for u in a for v in b]
    return a


def mm(a,b):
    col=list(zip(*b))
    return [[sum(x*y for x,y in zip(r,s)) for s in col] for r in a]


def minus(a,b):
    return [[x-y for x,y in zip(r,s)] for r,s in zip(a,b)]


def rank(rows,p=1009):
    R={}
    for row in rows:
        a=[x%p for x in row]
        for j in range(len(a)):
            if a[j]:
                if j in R:
                    a=[(x-a[j]*y)%p for x,y in zip(a,R[j])]
                else:
                    t=pow(a[j],-1,p)
                    R[j]=[t*x%p for x in a]
                    break
    return len(R)


def signs(v):
    return [[x*(-1)**((i&j).bit_count()) for i,x in enumerate(v)] for j in range(16)]


def test():
    A=[word(s) for s in ('ZIII','IIII','XXII','XZII','XJJI','XJXJ','XJZJ')]
    C=signs([2**i for i in range(16)])
    D=mm(C,list(map(list,zip(*C))))
    assert all(x for r in D for x in r) and rank(C)==16
    bad=signs([1]*16)
    assert mm(bad,bad)==[[16*int(i==j) for i in range(16)] for j in range(16)]
    P=[[[x*y for y in v] for x in v] for v in C]
    rows=[]
    for B in P[1:]:
        M=minus(B,P[0])
        U=[minus(mm(M,a),mm(a,M)) for a in A]
        rows.extend([u[i][j] for u in U] for i,j in combinations(range(16),2))
    assert rank(rows)==6 and all(not r[1] for r in rows)
    # Coordinate transports send the unique possible axis into the
    # hyperplane being tested. Combining them kills the intersection.
    def omitted(j):
        p=list(range(7))
        if j!=6:
            x,y=[k for k in range(6) if k!=j][:2]
            p[j],p[6]=p[6],p[j]
            p[x],p[y]=p[y],p[x]
        return p
    rotated=[]
    for j in range(7):
        a=omitted(j)
        assert a[1]!=j and a[6]==j
        rotated.extend([[r[i] for i in a] for r in rows])
    assert rank(rotated)==7
    return dict(per_list_lower_bound=rank(rows),all_lower_bound=rank(rotated),
                candidate_axes=[omitted(j)[1] for j in range(7)],
                nonzero_gram_entries=sum(bool(x) for r in D for x in r),
                sign_fault_gram_zeros=sum(not x for r in mm(bad,bad) for x in r))


def node():
    # For det [[x,y],[z,w]], a gradient shift cancels a nonzero
    # apparent quadratic term. Only the corrected value tests smoothing.
    M=[[2,-3],[5,7]]
    def det(a):
        return a[0][0]*a[1][1]-a[0][1]*a[1][0]
    def add(a,b):
        return [[x+y for x,y in zip(r,s)] for r,s in zip(a,b)]
    V=[[-x for x in r] for r in M]
    assert det(M)==29 and det(V)==29
    assert det(add(V,M))==0
    linear=det(add(V,M))-det(V)-det(M)
    assert linear==-58
    critical=det(M)+linear+det(V)
    assert critical==0 and critical+1!=0
    return dict(uncorrected=det(M),mixed=linear,corrected=critical,planted_smoothing=critical+1)


def main():
    data=dict(split=test(),moving_critical_point=node())
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/100_tangent.json').write_text(json.dumps(data,indent=2)+'\n')
    print(data)


if __name__=='__main__':
    main()
