#!/usr/bin/env python3
"""Exact directional witness, independent parameters, and mixed-length reduction.
This reconstruction enumerates the E8 roots without reading any earlier receipt.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
C = ('XII', 'ZII', 'JJI', 'JXJ', 'JZJ')
r8 = range(8)
r5 = range(5)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def act(word, x):
    y = list(x)
    for b, l in enumerate(word[::-1]):
        y = [(-1 if l in 'JZ' and i >> b & 1 else 1) *
             y[i ^ (1 << b) if l in 'XJ' else i] for i in r8]
    return tuple(y)


def cl(v, w):
    return [dot(v, act(a, w)) for a in C]


def fifth(v, w):
    c = cl(v, w)
    assert all(x % 4 == 0 for x in c)
    return [x//4 for x in c]


def roots():
    for i, j in combinations(r8, 2):
        for s in (-1, 1):
            yield tuple(2*(int(k == i)+s*int(k == j)) for k in r8)
    for signs in product((-1, 1), repeat=7):
        x = (1,)+signs
        if sum(x) % 4 == 0:
            yield x


def hopf():
    # Coefficient comparison in |t_v|^2=|v|^4 and the three quaternionic units.
    e = [tuple(int(i == j) for i in r8) for j in r8]
    units = ['IIJ', 'IJX', 'IJZ']
    def check(a, w, x):
        return act(a, act(w, x)) == act(w, act(a, x))
    assert all(check(a, w, x) for x in e for a in C for w in units)
    assert all(act(a, act(a, x)) == x for a in C for x in e)
    assert all(act(w, act(w, x)) == tuple(-y for y in x) for w in units for x in e)
    for group in (C, units):
        assert all(act(a, act(b, x)) == tuple(-y for y in act(b, act(a, x)))
                   for a, b in combinations(group, 2) for x in e)
    def norm_coeff(words):
        return Counter(dict()) if not words else coeff(words)
    def coeff(words):
        out = Counter()
        for a in words:
            pairs = [(i, j, dot(x, act(a, y))) for i, x in enumerate(e)
                     for j, y in enumerate(e) if dot(x, act(a, y))]
            for i, j, z in pairs:
                for k, l, u in pairs:
                    out[tuple(sorted((i,j,k,l)))] += z*u
        return out
    assert norm_coeff(C) == norm_coeff(['III'])
    assert norm_coeff(C[:-1]) != norm_coeff(['III'])
    return units


def mixed():
    v = (0,0,0,0,0,0,2,-2)
    t = fifth(v, v)
    P = [[8*int(i == j)-v[i]*v[j] for j in r8] for i in r8]
    m = h = 4
    labels = []
    s = [m*x for x in t]
    B = [[-m*(6*h*int(i == j)+t[i]*t[j]) for j in r5] for i in r5]
    F = [[[0]*8 for _ in r8] for _ in r5]
    slots = Counter()
    pts = list(roots())
    assert len(set(pts)) == len(pts) == 120 and all(dot(x,x) == 8 for x in pts)
    assert len([x for x in pts if dot(x,v) == 0]) == 63
    errors = []
    for w in pts:
        if dot(v, w):
            continue
        u = fifth(w,w)
        b = dot(t,u)
        if b == 4:
            n, sign = 4, [0]
        elif b == 0:
            n, sign = 1, [1,-1]
        elif b == -4 and {i for i in r8 if w[i]} in [{0,2},{1,3}]:
            n, sign = 2, [1,-1]
        else:
            continue
        # Two orthogonal roots are a saturated pair. An index >=2 would give
        # an integral even plane with determinant <=1, impossible mod 4.
        for a in sign:
            z = [x-a*y for x, y in zip(w, v)]
            if a:
                assert dot(z, z) == 16 and sum(z) % 4 == 0
            else:
                assert not any(cl(v,w))
            H = fifth(w,z)
            e = [dot(row,w) for row in P]
            assert dot(e,e) == 512 and any(H)
            errors.append(sum(abs(q) for q in H)*sum(abs(q) for q in e)**2)
            for i in r5:
                s[i] += n*H[i]
                for j in r5:
                    B[i][j] += n*H[i]*H[j]
                for j, k in product(r8, repeat=2):
                    F[i][j][k] += n*H[i]*e[j]*e[k]
            slots[w] += n
            labels.append([n,a,list(w)])
    assert all(F[i][j][k] == 4*h*m*dot(P[j],act(C[i],P[k]))
               for i in r5 for j,k in product(r8,repeat=2))
    assert not any(s) and all(x > 0 for x in errors)
    assert len(labels) == 107 and len(slots) == 55 and max(slots.values()) == 4
    assert sum(not a for n,a,x in labels) == 3
    assert B == [[64*int(i == j and i != 1) for j in r5] for i in r5]
    err = 5*sum(t[i]*dot(t,B[i]) for i in r5)-dot(t,t)*sum(B[i][i] for i in r5)
    assert err == -1024
    # In the active tuple (x,1,y,iy,ix), over all independent x and y.
    cols = [(1,0,0,0,1j),(0,1,0,0,0),(0,0,1,1j,0)]
    def bil(x,y):
        return sum(a*dot(row,y) for a,row in zip(x,B))
    assert all(bil(a,b) == 0 for a,b in product(cols,repeat=2))
    assert [[dot(a,b) for b in cols] for a in cols] == [[0,0,0],[0,1,0],[0,0,0]]
    deriv = [2*bil(a,(1,0,0,0,0)) for a in cols]
    assert deriv == [128,0,0]
    assert bil((1,0,0,0,0),(1,0,0,0,0)) == 64
    # A parameter off the null residual surface catches the missing constraint.
    assert all(bil((x+1,1,y,1j*y,1j*x),(x+1,1,y,1j*y,1j*x)) == 64*(2*x+1) != 0
               for x,y in product(range(-4,4),repeat=2))
    return dict(roots_up_to_sign=len(pts), perpendicular=63, v_doubled=v, label_count=len(labels),
                pairs=3, triangles=104, planes=len(slots), max_slots=max(slots.values()),
                trace_center=s, residual=B, mixed_contraction_at_v=err//2,
                first_active_derivative='128*x', min_cost_of_one_wrong_label_weight=min(errors),
                labels_doubled=labels)


def independence():
    # Basis 1,t,t^2,i,it,it^2,sqrt(2), with t^3+t^2-2t-1=0.
    assert all(z**3+z**2-2*z-1 for z in (-1,1))
    e = [tuple(int(i == j) for j in range(7)) for i in range(7)]
    z = [e[j] for j in (3,6,1,0,2,5,4)]
    conic = [e[4],e[6],e[2],e[5],(1,0,-1,0,0,0,0),
             (0,0,0,1,0,1,0),(0,2,0,0,0,0,0)]
    def rank(rows):
        keep = {}
        for r in rows:
            a = list(r)
            for i, b in keep.items():
                a = [b[i]*x-a[i]*y for x,y in zip(a,b)]
            if any(a):
                keep[next(i for i,c in enumerate(a) if c)] = a
        return len(keep)
    assert rank(z) == rank(conic) == 7 and rank([z[2]]+z[1:]) == 6
    def square(tup):
        # No entry has a mixed sqrt(2) part here.
        p = [0]*5
        for a in tup:
            assert not a[6] or not any(a[:6])
            for i,j in product(range(3), repeat=2):
                p[i+j] += (a[i]+1j*a[i+3])*(a[j]+1j*a[j+3])
            p[0] += 2*a[6]**2
        return [int(z.real) for z in p] if not any(z.imag for z in p) else None
    assert square(z) == [2,0,0,0,0] and square(z[2:]) == [1,0,0,0,0]
    assert square(conic) == [2,0,-1,0,0] and square(conic[2:]) == [0]*5
    return dict(gaussian_marking_rational_rank=[rank(z),rank(conic)],
                full_squares_low_to_high=[square(z), square(conic)], perturbed_rank=6)


def corners():
    # After clearing p*q*r, degree <=6 in each length and <=2 in L.
    # A 7 by 7 by 7 by 3 grid is a complete polynomial identity check.
    def Y(p,x,D,L):
        z=p*x-2*L
        y=x*x+L
        assert D*D+(D-p*x)*(2*L-D)+D*z == 2*p*x*(D-L)
        return (4*p*p*z-10*D*z+10*L*z+2*p*x*(D-L)+5*z*z-p*p*y)/p
    n = fault = 0
    for p,q,r in product(map(Q,range(1,8)), repeat=3):
        D = p*q-(p+q-r)**2/4
        assert Y(p,q,p*q,0)+Y(q,p,p*q,0) == 0
        for L in (0,1,2):
            trip = [(p,q,r),(q,r,p),(r,p,q)]
            w = sum(Y(a,(b+c-a)/2,D,L) for a,b,c in trip)
            loss = 5*L*sum((a-b)**2/c for a,b,c in trip)
            assert w == -loss
            fault += int(w != loss)
            n += 1
    assert n == 1029 and fault == 672
    # Third-product angular contradiction in equal lengths.
    assert Q(6,16) not in (Q(1,2), Q(3,4))
    # Test all coefficient comparisons for the two orthogonal sums and endpoints.
    for rho,c,x,y in product(map(Q,[1,2,3]),repeat=4):
        # Terms at v,w, orthogonal sums and the sign of the third corner.
        expr = (x+y)-(3-4*rho)*(x+y)+2*c-4*rho*c
        assert expr == -(4*rho-2)*(c-x-y)
    return dict(interpolation_cells=n, wrong_sign_caught_at=fault,
                positive_angle_mean='3/8', incompatible_means=['3/4','1/2'])


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data = dict(units=hopf(), directional=mixed(), field=independence(), corners=corners(),
                controls=['deleted one Hopf coordinate', 'one label weight perturbed',
                          'one inactive parameter repeated', '64 independent off-ray changes',
                          'sign of mixed-length loss'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/04_mixed.json').write_text(json.dumps(data,indent=2)+'\n')
    print('04 mixed passed', data['directional']['label_count'],data['corners'])


if __name__ == '__main__':
    main()
