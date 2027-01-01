#!/usr/bin/env python3
"""Support after individual rank loss and the symplectic cut inequalities."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
r8 = range(8)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def add(a, b, k=1):
    return [[x + k*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def times(c, a):
    return [[c*x for x in row] for row in a]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def inner(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))


def mm(a, b):
    col = list(zip(*b))
    return [[dot(u, v) for v in col] for u in a]


def tr(a):
    return [list(v) for v in zip(*a)]


def word(s):
    m = [[1]]
    for z in s:
        t = {'I': eye(2), 'X': [[0, 1], [1, 0]], 'Z': [[1, 0], [0, -1]],
             'J': [[0, 1], [-1, 0]]}[z]
        m = [[u*v for u in a for v in b] for a in m for b in t]
    return m


I = eye(8)
REFLECTIONS = [
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12],
    [12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [6, 6, 6, 6, 6, 6, -6, -6, 6, -6, 6, -6, 6, -6, -6, 6],
    [6, 6, 6, -6, 6, 6, -6, 6, 6, -6, 6, 6, -6, 6, 6, 6],
    [6, 6, -6, 6, 6, 6, 6, -6, -6, 6, 6, 6, 6, -6, 6, 6],
    [6, 6, -6, -6, 6, 6, 6, 6, -6, 6, 6, -6, -6, 6, -6, 6],
    [-12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [6, -6, 6, 6, -6, 6, 6, 6, 6, 6, 6, -6, 6, 6, -6, 6],
    [6, -6, 6, -6, -6, 6, 6, -6, 6, 6, 6, 6, -6, -6, 6, 6],
    [6, -6, -6, 6, -6, 6, -6, 6, -6, -6, 6, 6, 6, 6, 6, 6],
    [6, -6, -6, -6, -6, 6, -6, -6, -6, -6, 6, -6, -6, -6, -6, 6],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [-12, 0, 0, 0, 0, 4, -8, -8, 0, -8, 4, -8, 0, -8, -8, 4],
    [-12, 0, 0, 0, 0, 4, 8, 8, 0, 8, 4, -8, 0, 8, -8, 4],
    [4, 0, -8, -8, 0, -12, 0, 0, -8, 0, 4, -8, -8, 0, -8, 4],
    [4, 0, 8, 8, 0, -12, 0, 0, 8, 0, 4, -8, 8, 0, -8, 4],
    [-12, 0, 0, 0, 0, 4, -8, 8, 0, -8, 4, 8, 0, 8, 8, 4],
    [-12, 0, 0, 0, 0, 4, 8, -8, 0, 8, 4, 8, 0, -8, 8, 4],
    [4, 0, -8, 8, 0, -12, 0, 0, -8, 0, 4, 8, 8, 0, 8, 4],
    [4, 0, 8, -8, 0, -12, 0, 0, 8, 0, 4, 8, -8, 0, 8, 4],
    [4, -8, -8, 0, -8, 4, -8, 0, -8, -8, 4, 0, 0, 0, 0, -12],
    [0, 0, 0, 12, 0, 0, -12, 0, 0, -12, 0, 0, 12, 0, 0, 0],
    [4, 8, 8, 0, 8, 4, -8, 0, 8, -8, 4, 0, 0, 0, 0, -12],
    [0, 0, -12, 0, 0, 0, 0, -12, -12, 0, 0, 0, 0, -12, 0, 0],
    [4, -8, 0, -8, -8, 4, 0, -8, 0, 0, -12, 0, -8, -8, 0, 4],
    [4, 8, 0, 8, 8, 4, 0, -8, 0, 0, -12, 0, 8, -8, 0, 4],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [4, -8, 0, 8, -8, 4, 0, 8, 0, 0, -12, 0, 8, 8, 0, 4],
    [0, 0, 12, 0, 0, 0, 0, 12, 12, 0, 0, 0, 0, 12, 0, 0],
    [4, 8, 0, -8, 8, 4, 0, 8, 0, 0, -12, 0, -8, 8, 0, 4],
    [0, 0, 0, -12, 0, 0, 12, 0, 0, 12, 0, 0, -12, 0, 0, 0],
    [4, -8, 8, 0, -8, 4, 8, 0, 8, 8, 4, 0, 0, 0, 0, -12],
    [4, 8, -8, 0, 8, 4, 8, 0, -8, 8, 4, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 0, 12, 0, 0, 12, 0],
    [-12, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0, 0, -12, 0, 0],
    [-12, 0, 0, 0, 0, 0, 0, 12, 0, 0, -12, 0, 0, 12, 0, 0],
    [-12, 0, 0, 0, 0, 0, 12, 0, 0, 12, 0, 0, 0, 0, 0, -12],
    [0, -12, 0, 0, -12, 0, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [0, 0, -12, 0, 0, -12, 0, 0, -12, 0, 0, 0, 0, 0, 0, -12],
    [0, 0, 0, -12, 0, -12, 0, 0, 0, 0, -12, 0, -12, 0, 0, 0],
    [0, 0, 0, 12, 0, -12, 0, 0, 0, 0, -12, 0, 12, 0, 0, 0],
    [0, 0, 12, 0, 0, -12, 0, 0, 12, 0, 0, 0, 0, 0, 0, -12],
    [0, 12, 0, 0, 12, 0, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
]
T = [[r[j:j+4] for j in range(0,16,4)] for r in REFLECTIONS]
VERT = range(48)
I4=eye(4)
p=1000000007


def rref(rows):
    d={}
    for row in rows:
        v=[x%p for x in row]
        for i,u in sorted(d.items()):
            k=v[i]
            if k:v=[(a-k*b)%p for a,b in zip(v,u)]
        i=next((j for j,x in enumerate(v) if x),None)
        if i is None:continue
        k=pow(v[i],-1,p)
        v=[(x*k)%p for x in v]
        for j,u in list(d.items()):
            k=u[i]
            if k:d[j]=[(a-k*b)%p for a,b in zip(u,v)]
        d[i]=v
    return d


def ker(rows):
    d=rref(rows)
    return [[-d[i][k]%p if i in d else int(i==k) for i in range(len(rows[0]))]
            for k in range(len(rows[0])) if k not in d]


def det(a):
    """Fraction-free elimination with row exchanges."""
    if not a:
        return 1
    m = [list(v) for v in a]
    n = len(a)
    s = d = 1
    for k in range(n-1):
        i = next((i for i in range(k, n) if m[i][k]), None)
        if i is None:
            return 0
        if i != k:
            m[k], m[i] = m[i], m[k]
            s = -s
        h = m[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                q, rem = divmod(m[i][j]*h - m[i][k]*m[k][j], d)
                assert rem == 0
                m[i][j] = q
        d = h
    return s*m[-1][-1]


def cut_test():
    def scenario(bad):
        dims=[4,4,4,3] if bad else [4]*4
        indices=[i for i,n in enumerate(dims) for _ in range(n)]
        n=sum(dims)
        vs=eye(2*n)
        def w(i,a=0,y=0):
            return vs[indices.index(i)+a+n*y]
        def link(i,j):
            # Antisymplectic graph on one pair, supported on sites i,j.
            return [[x+(-1)**t*y for x,y in zip(w(i,0,t),w(j,0,t))]for t in range(2)]
        k=[w(0,a) for a in [1,2,3]]+link(0,1)
        k+=link(0,2) if bad else [w(2,0),w(3,0),w(3,1)]
        assert len(rref(k))==len(k)==n-8
        noniso=sum(dot(x[:n],y[n:])!=dot(y[:n],x[n:]) for x,y in combinations(k,2))
        assert bool(noniso)==bad
        d={}
        for s in range(16):
            keep=[j for j,i in enumerate(indices*2) if not (s>>i)&1]
            subdim=len(k)-len(rref([[u[j]for j in keep]for u in k]))
            d[s]=sum(dim for i,dim in enumerate(dims)if s>>i&1)-subdim
        assert d[0]==0 and d[15]==8 and min(d[s]for s in range(1,16))>0
        sm=pos=0
        for a,b in product(d,repeat=2):
            sm+=d[a]+d[b]<d[a&b]+d[a|b]
            pos+=d[a]+d[b]<d[a&~b]+d[b&~a]
        assert not sm and bool(pos)==bad
        mins=[]
        for i in range(4):
            a=min([s for s in range(16) if s>>i&1],key=lambda s:(d[s],s.bit_count()))
            assert all((a&t)==a for t in d if t>>i&1 and d[t]==d[a])
            mins.append(a)
        crossing=[(a,b)for a,b in combinations(mins,2) if a&b and a&~b and b&~a]
        assert bool(crossing)==bad
        groups=[s for s in sorted(set(mins))if all(not(s&~a==0 and s!=a)for a in mins)]
        if not bad:
            assert groups==[3,4,8] and [d[a]for a in groups]==[3,3,2]
            assert set(mins)=={1,3,4,8}
        return dict(d_values=list(d.values()),minimal_sets=mins,maximal_sets=groups,
                    crossing_minima=crossing,symplectic_cut_failures=pos,nonorthogonal_pairs=noniso)
    return scenario(False),scenario(True)


def edge(s,t):
    a=add(s,t,-1)
    return next(v for v in a if any(v)) if len(rref(a))==1 else None


def falling_rank():
    e=I4[0]
    h=[1,2,3,5]
    d=dot(h,h)
    r=add(times(d,I4),mm(tr([h]),[h]),-2)
    assert mm(r,r)==times(d*d,I4)
    t0=[mm(mm(r,s),r) for s in T]
    a=[add(s,times(12*d*d*3,I4))for s in t0]
    b=[add(s,times(12,[[(-1 if i==0 else 2)*v for v in u]for i,u in enumerate(I4)]))
       for s in T]
    assert all(det(s) and len(rref(s))==4 for s in a)
    lost=[]
    for j,s in enumerate(b):
        assert len(rref(s)) in (3,4)
        if len(rref(s))==3:
            assert det(s)==0 and not any(s[0])
            lost.append(j)
        else:
            assert det(s)
    assert 0 in lost and 47 not in lost
    checked=removed=0
    for i,j in product(VERT,repeat=2):
        u=edge(t0[i],t0[j])
        if u:
            assert len(rref([u,a[i][0]]))==2
            checked+=1
            removed+=len(rref([edge(T[i],T[j]),e]))==1
    assert checked==288 and removed
    # K consists of simultaneous horizontal translations. N is y1+y2+y3=0.
    # All graph matrices are scaled by the same factor 12*d*d.
    bb=[times(d*d,s)for s in b]
    def pack(ids):
        x,y,z=ids
        M=[u+v+w for u,v,w in zip(a[x],bb[y],bb[z])]
        ker0=ker(M)
        assert len(ker0)==8
        cols=tr(ker0)
        ranks=[len(rref(cols[4*i:4*i+4])) for i in range(3)]
        assert ranks==[4-int(y in lost and z in lost),4,4]
        # x1,x2,x3,y1,y2 are free coordinates for N.
        return [x+[v%p for v in mm([x[:4]],a[ids[0]])[0]+mm([x[4:8]],bb[y])[0]]
                for x in ker0]
    def sym(u,v):
        return [(u[i]*v[j]+u[j]*v[i])%p for i in range(20) for j in range(i,20)]
    samples=[(0,0,0),(47,47,47),(12,1,1)]
    samples+=[((k*37+11)%48,(k*13+2)%48,(k*k+19*k+7)%48) for k in range(22)]
    samples+=[((k*k+17*k+3)%48,(k*5+17)%48,(k*17+39)%48)for k in range(16)]
    funcs=[]
    for ids in samples:
        rows=pack(ids)
        funcs.extend([sym(v,w)for i,v in enumerate(rows)for w in rows[i:]])
    rank=len(rref(funcs))
    assert rank==207,rank
    return dict(denominator=12*d*d,singular_labels=lost,
                first_site_rank_counts={3:48*len(lost)**2,4:48**3-48*len(lost)**2},
                both_other_sites_rank_four=48**3,
                first_site_directed_step_tests=checked,rows_tested=len(funcs),symmetric_rank=rank,
                collapsed_step_without_rotation=removed)


def main():
    groups,bad=cut_test()
    out=dict(groups=groups,projection=falling_rank(),prime=p,
             rejected=dict(shared_pair_in_two_leaves=bad,rotation_removed=True))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/74_groups.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':
    main()
