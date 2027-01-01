#!/usr/bin/env python3
"""Primitive Lagrangian planes in Z^4, full linear returns and saturated cliques.
Standard library only. Heights are Gram determinants.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
r4 = range(4)
ij = list(combinations(r4,2))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def add(x,y,s=1):
    return tuple(a+s*b for a,b in zip(x,y))


def mul(s,y):
    return tuple(s*b for b in y)


def canon(v):
    if not any(v):
        return None
    g = gcd(*v)
    if next(x for x in v if x)<0:
        g = -g
    return tuple(x//g for x in v)


def J(v):
    a,b,c,d = v
    return c,d,-a,-b


def I(v):
    a,b,c,d = v
    return -d,c,-b,a


def K(v):
    return J(I(v))


def k_small(v):
    a,b,c,d = v
    return b,-a,d,-c


def cliff(v):
    a,b,c,d = v
    return (c,d,a,b),(b,a,-d,-c),(a,-b,-c,d)


def t(v,w):
    return tuple(dot(c,w) for c in cliff(v))


def wedge(u,v):
    return tuple(u[i]*v[j]-u[j]*v[i] for i,j in ij)


def points(D):
    R = isqrt(D)
    s = range(-R,R+1)
    pts = []
    for a,b,c,d in product(range(R+1),s,s,s):
        if a*a+2*b*b+c*c+d*d>D:
            continue
        z = -b*b-c*d
        if (not a and z) or (a and z%a):
            continue
        for e in ([z//a] if a else s):
            w = (a,b,c,d,-b,e)
            if dot(w,w)<=D and canon(w)==w:
                pts.append(w)
    return sorted(pts,key=lambda v:(dot(v,v),v))


def basis(p,small):
    z = [[0]*4 for _ in r4]
    for (i,j),x in zip(ij,p):
        z[i][j],z[j][i] = x,-x
    for k,u in small:
        if 3*k*k > 4*dot(p,p):
            break
        g = tuple(dot(row,u) for row in z)
        if dot(g,g) != dot(p,p)*k:
            continue
        for b in range(-(k//2),k//2+1):
            w = add(mul(b,u),g,-1)
            if any(x%k for x in w):
                continue
            v = tuple(x//k for x in w)
            if wedge(u,v)==p:
                assert dot(u,J(v)) == 0
                return u,v
    raise ValueError(p)


def shared(F,q):
    a,b = canon(q)
    return canon(add(mul(b,F[0]),mul(-a,F[1])))


def network(D):
    P = points(D)
    h = isqrt(4*D//3)
    n = isqrt(h)
    S = sorted((dot(v,v),v) for v in product(range(-n,n+1),repeat=4)
               if dot(v,v)<=h and canon(v)==v)
    F = [basis(p,S) for p in P]
    E = []
    incident = defaultdict(set)
    for j,(u,w) in enumerate(F):
        for i,(b,c) in enumerate(F[:j]):
            a0,a1,b0,b1 = dot(b,J(u)),dot(b,J(w)),dot(c,J(u)),dot(c,J(w))
            if a0*b1 != b0*a1 or gcd(a0,a1,b0,b1) != 1:
                continue
            v = shared(F[i],(a0,b0) if a0 or b0 else (a1,b1))
            assert v == shared(F[j],(a0,a1) if a0 or a1 else (b0,b1))
            E.append((i,j,v))
            incident[i].add(v)
            incident[j].add(v)
    return P,F,E,incident


def labels(incident):
    C = {}
    def record(i,d):
        if not all(any(x) for x in d.values()):
            return
        key = (i,tuple(sorted(d)))
        assert C.setdefault(key,d) == d
    for i,S in incident.items():
        for v,w in combinations(sorted(S),2):
            if gcd(*wedge(v,w)) != 1:
                continue
            if not any(t(v,w)):
                assert canon(I(v)) == w
                record(i,{v:t(w,w),w:t(v,v)})
            else:
                for s in (-1,1):
                    z = mul(s,w)
                    q = canon(add(z,v,-1))
                    if q in S:
                        d = t(v,z)
                        record(i,{v:add(t(z,z),d,-1),w:add(t(v,v),d,-1),q:d})
    return C


def cross_corner(v,label):
    assert len(label) == 3
    for w in label:
        if v == w:
            continue
        for s in (1,-1):
            z = mul(s,w)
            if canon(add(z,v,-1)) in set(label)-{v,w}:
                return z
    raise AssertionError(label)


def edge_arithmetic(v,w,z):
    p = dot(v,v)
    assert dot(v,J(w)) == dot(v,J(z)) == 0 and abs(dot(w,J(z))) == 1
    a,b,c = dot(v,w),dot(I(v),w),dot(K(v),w)
    A,B,C = dot(v,z),dot(I(v),z),dot(K(v),z)
    assert b*c+B*C == (2*a-p)*c+(2*A-p)*C == 0
    assert abs(b*C-c*B) == p and p%2 == 0
    d = gcd(c,C)
    r,s = c//d,C//d
    e = gcd(b,B)
    f = ((2*A-p)*r-(2*a-p)*s)//(r*r+s*s)
    assert (2*a-p,2*A-p) == (-f*s,f*r)
    assert e in (1,2) and p == d*e*(r*r+s*s)
    assert f*f+4*e*e == 4*d*d+2*d*d*e*e*(r*r+s*s)
    assert add(mul(2*e*r,w),mul(2*e*s,z)) == add(mul(e*(r+s),v),mul(2,K(v)))
    assert e!=2 or (d%2==0 and (r+s)%2)
    assert p%4 != 2 or b%2
    return [p,a,b,c,A,B,C,d,e,r,s,f]


def matches(P,E,C):
    T = defaultdict(lambda:defaultdict(list))
    for (i,l),d in C.items():
        for v,h in d.items():
            T[i,v][h].append((i,l))
    def compute(sign):
        rows = []
        for i,j,v in E:
            for h,ws in T[i,v].items():
                for left in ws:
                    for right in T[j,v].get(mul(sign,h),[]):
                        rows.append((left,right,v,h))
        return rows
    hits = compute(-1)
    fault = compute(1)
    assert hits and len(fault) != len(hits)
    count,seen = Counter(),defaultdict(set)
    out = []
    for (i,s),(j,r),v,h in hits:
        w,z = cross_corner(v,s),cross_corner(v,r)
        assert t(w,add(w,v,-1)) == h == mul(-1,t(z,add(z,v,-1)))
        a = edge_arithmetic(v,w,z)
        count[dot(P[i],P[i]),dot(P[j],P[j]),a[0]] += 1
        seen[i,s].add(v)
        seen[j,r].add(v)
        out.append(dict(v=v,w=w,z=z,h=h,first=P[i],second=P[j],integer_parameters=a))
    assert all(len(S)<len(key[1]) for key,S in seen.items())
    return dict(edge_matches=len(hits), wrong_sign_matches=len(fault),
                max_matched_corners=max(map(len,seen.values())), fully_matched=0,
                census=[[*x,m] for x,m in sorted(count.items())], examples=out)


def dual(F,v):
    a,b = F
    p,q,r=dot(a,a),dot(a,b),dot(b,b)
    d=p*r-q*q
    x,y=dot(v,a),dot(v,b)
    u,w=(r*x-q*y)//d,(p*y-q*x)//d
    assert add(mul(u,a),mul(w,b)) == v and gcd(u,w)==1
    return (w*w,-u*w,u*u)


def rank(rows):
    space = {}
    for row in rows:
        r = list(row)
        for i,b in space.items():
            if r[i]:
                r = [x*b[i]-r[i]*y for x,y in zip(r,b)]
        if any(r):
            space[next(j for j,t in enumerate(r) if t)] = r
    return len(space)


def targets(F):
    a,b=F
    return list(zip(t(a,a),t(a,b),t(b,b)))


def solve(A,B):
    n = len(A[0])
    m = len(B[0])
    R = [list(map(Q,row+list(tar))) for row,tar in zip(A,B)]
    nr = 0
    heads = []
    for j in range(n):
        k = next((k for k in range(nr,len(R)) if R[k][j]),None)
        if k is None:
            continue
        R[nr],R[k]=R[k],R[nr]
        r = R[nr] = [v/R[nr][j] for v in R[nr]]
        for i in range(len(R)):
            if i != nr and R[i][j]:
                R[i] = [x-R[i][j]*y for x,y in zip(R[i],r)]
        heads.append(j)
        nr += 1
    assert not any(any(row) for row in R[nr:])
    X = [[Q(0)]*m for j in range(n)]
    for i,j in enumerate(heads):
        X[j]=R[i][n:]
    return X


def relaxed(P,F,E):
    S = {i for i,p in enumerate(P) if dot(p,p)<=4}
    steps = [len(S)]
    while True:
        ds = defaultdict(list)
        for i,j,v in E:
            if i in S and j in S:
                for k in [i,j]:
                    ds[k].append(dual(F[k],v))
        U = {i for i in S if rank(ds[i])==rank(ds[i]+targets(F[i]))}
        steps.append(len(U))
        if U == S:
            break
        S = U
    edges = [(i,j,v) for i,j,v in E if i in S and j in S]
    assert (len(S),len(edges)) == (10,16)
    weights = {i:1 if dot(P[i],P[i]) == 4 else (4 if dot(F[i][0],k_small(F[i][1])) else 8)
               for i in S}
    A = []
    B = []
    for k in sorted(S):
        t0 = list(zip(*targets(F[k])))
        for e in range(3):
            A.append([(1 if k==i else -1)*dual(F[k],v)[e] if k in (i,j) else 0 for i,j,v in edges])
            B.append(mul(weights[k],t0[e]))
    X = solve(A,B)
    def ok(x):
        return all(tuple(dot(a,c) for c in zip(*x)) == b for a,b in zip(A,B))
    assert ok(X) and sum(weights.values()) == 30
    X[0][0] += 1
    assert not ok(X)
    X[0][0] -= 1
    return dict(height=4,prune=steps,total_multiplicity=30,planes=len(S),edges=len(edges),
                vertices=[dict(index=i,frame=F[i],weight=weights[i]) for i in sorted(S)],
                signed_edge_traces=[[i,j,list(v),list(map(str,q))] for (i,j,v),q in zip(edges,X)])


def parity():
    even = [v for v in product([0,1],repeat=4) if any(v) and sum(v)%2 == 0]
    valid = 0
    for v,w in combinations(even,2):
        if dot(v,J(w))%2:
            continue
        valid += 1
        u = tuple((a+b)%2 for a,b in zip(v,w))
        assert (1,1,1,1) in [v,w,u] and dot(I(v),w)%2 == 0
        assert sorted(map(sum,(v,w,u))) == [2,2,4]
    assert valid == 9
    assert any(dot(I(v),w)%2 for v,w in combinations(even,2))
    tests = 0
    for v in product(range(-1,2),repeat=4):
        if not any(v):
            continue
        p = dot(v,v)
        B = [t(v,v),t(v,K(v)),t(I(v),K(v))]
        assert all(dot(u,u)==p*p for u in B)
        assert not any(dot(x,y) for x,y in combinations(B,2))
        for a,b,c in product(range(-1,2),repeat=3):
            w = add(add(mul(a,v),mul(b,I(v))),mul(c,K(v)))
            h = t(w,w)
            assert tuple(dot(x,h) for x in B) == mul(p*p,(a*a+b*b-c*c,2*a*c,2*b*c))
            tests += 1
    return dict(nonzero_even_classes=len(even),lagrangian_pairs=valid,orthogonal_basis_checks=tests)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    a = parity()
    P,F,E,S = network(36)
    C = labels(S)
    assert (len(P),len(E),len(C)) == (636,4840,2802)
    m = matches(P,E,C)
    assert m['edge_matches']==16 and m['max_matched_corners']==1
    b = relaxed(P,F,E)
    result = dict(through_determinant=36,primitive_planes=len(P),unimodular_edges=len(E),
                  saturated_cliques=len(C),clique_matching=m,parity=a,relaxed_trace=b,
                  controls=['reversed matching sign', 'dropped Lagrangian condition mod two',
                            'one changed vector in the relaxed return solution'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/05_lagrangian.json').write_text(json.dumps(result,indent=2)+'\n')
    print('05 Lagrangian passed',len(P),len(E),len(C),m['census'],b['prune'])


if __name__ == '__main__':
    main()
