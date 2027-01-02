#!/usr/bin/env python3
"""Four finite shear steps with exact determinant moments.

Rebuild the radial Gaussian heat computation, differentiate in all 36
Pauli directions and solve for each variance. No external packages.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
N = 8
WORDS = [''.join(v) for v in product('IXJZ', repeat=3) if v.count('J') % 2 == 0]
C = ['XII', 'ZII', 'JJI', 'JXJ', 'JZJ']
B = C[2:]
I = 'III'


def chi(a, b):
    return (-1)**sum(u != 'I' and v != 'I' and u != v for u, v in zip(a, b))


def check_words():
    assert len(WORDS) == 36
    assert all(chi(x, y) == (1 if x == y else -1) for x, y in product(C, repeat=2))
    for x, y in product(WORDS, repeat=2):
        v = sum(chi(x, z)*chi(z, y) for z in WORDS)
        assert v == 32*(x == y)+4*chi(x, y)
        assert sum((16*(x == z)-chi(x, z))*(12*(z == y)+chi(z, y))
                   for z in WORDS) == 160*(x == y)
    # Every pair of words is distinguished even after twisting by chi(-,B[0]).
    all_words = list(product('IXJZ', repeat=3))
    signs = [tuple(chi(p, x)*chi(p, B[0]) for p in all_words) for x in WORDS]
    assert len(set(signs)) == 36 and signs.count((1,)*64) == 1
    # Reversing orientation of the last four-space interchanges B with D.
    # Reflection diag(-1,1,1,1) on that factor is repeated on both groups.
    def entries(s):
        m = [[1]]
        for c in s:
            a = dict(I=[[1, 0], [0, 1]], X=[[0, 1], [1, 0]],
                     J=[[0, 1], [-1, 0]], Z=[[1, 0], [0, -1]])[c]
            m = [[u*v for u in row for v in t] for row in m for t in a]
        return {(i, j):v for i, row in enumerate(m) for j, v in enumerate(row) if v}
    D = set(['JIJ', 'JJX', 'JJZ'])
    reflection = [-1, 1, 1, 1]*2
    for x in B:
        y = {(i, j):v*reflection[i]*reflection[j] for (i, j), v in entries(x).items()}
        assert any(y == entries(d) or y == {a:-v for a, v in entries(d).items()} for d in D)


def heat(n, fault=False):
    # m[a,b] is the sum of monomials containing a squares and b singles.
    # exp(4 L) applied to m[n,0].
    ans = {}
    p = {(n, 0):1}
    for i in range(n+1):
        t = Counter()
        for (a, b), z in p.items():
            ans[a, b] = Q(4**i*z, factorial(i))
            if a:
                t[a-1, b] += z*(n+1-a-b)*(n+2-a-2*b)
            if a >= 2:
                t[a-2, b+2] -= z*(1 if fault else 2)*comb(b+2, 2)
            if b >= 2:
                t[a, b-2] -= z*comb(n+2-a-b, 2)
        p = t
    return ans


def check_heat():
    # Independent evaluation of the radial differential operator at
    # 1,2,...,8 for every m[a,b], by differentiating each monomial.
    vals = range(1, N+1)
    tot = Counter()
    ref = Counter()
    for u in product(range(3), repeat=N):
        key = (u.count(2), u.count(1))
        m = prod(v**k for v, k in zip(vals, u))
        tot[key] += m
        fp = [Q(m*k, v) for v, k in zip(vals, u)]
        ref[key] += sum(Q(m*k*(k-1), v*v) for v, k in zip(vals, u))
        ref[key] += sum((fp[j]-fp[i])/(j-i) for j in range(N) for i in range(j))
    for (a, b), z in ref.items():
        t = (N+1-a-b)*(N+2-a-2*b)*tot[a-1, b]
        t -= 2*comb(b+2, 2)*tot[a-2, b+2]
        t -= comb(N+2-a-b, 2)*tot[a, b-2]
        assert t == z
    # For 2 by 2, E[(x+u)(y+v)-w^2]^2 at diagonal x,y.
    # Var(u)=Var(v)=8 and Var(w)=4.
    sample = {(2, 0):1, (1, 0):8, (0, 2):-8, (0, 0):112}
    assert heat(2) == sample and heat(2, True) != sample
    return len(ref)


def spectral():
    # Generate m[a,b] on eigenvalues x +/- r +/- t, two copies each.
    # Only degrees 0,1,2 of the commuting perturbation t are needed.
    p = {(0, 0, 0, 0, 0):1}
    for i in range(8):
        out = Counter()
        for (a, b, x, r, t), z in p.items():
            out[a, b, x, r, t] += z
            for j in (1, 2):
                for l in range(j+1):
                    for v in range(min(j-l, 2-t)+1):
                        k = (a+(j == 2), b+(j == 1), x+j-l-v, r+l, t+v)
                        out[k] += z*comb(j, l)*comb(j-l, v)*(-1)**(l*(i//4)+v*(i % 2))
        p = {k:v for k, v in out.items() if v}
    h = heat(8)
    f = Counter()
    for (a, b, x, r, t), z in p.items():
        if (a, b) in h:
            assert not ((x | r | t) % 2)
            f[x//2, r//2, t//2] += z*h[a, b]
    g = {(x, r):z for (x, r, t), z in f.items() if not t and z}
    per = {(x, r-1):2*r*z for (x, r), z in g.items() if r}
    par = {(x, r):2*z for (x, r, t), z in f.items() if t and z}
    diff = {k:par.get(k, 0)-per.get(k, 0) for k in per.keys() | par.keys()}
    assert not any(z for (x, r), z in diff.items() if r == 0)
    d = {(x, r-1):z for (x, r), z in diff.items() if z}
    assert g[8, 0] == 1 and g[0, 8] == 1 and g[7, 1] == -8
    assert len(g) == 45 and all(x.denominator == 1 for x in [*g.values(), *d.values()])
    return g, d


def normal(a):
    return prod(range(1, 2*a, 2))


def step(g, diff, y, s):
    # Standard deviations squared of x and the five independent shifts.
    v = [Q(2)]*2+[u-1 for u in y]
    assert min(v) >= 0
    means = [0, 0, s, 0, 0]

    @lru_cache(None)
    def moment(j, d):
        return sum(comb(d, 2*k)*normal(k)*v[j]**k*means[j]**(d-2*k)
                   for k in range(d//2+1))

    @lru_cache(None)
    def total(j, r, index=-1, deg=0):
        if j == 5:
            return int(r == 0)
        return sum(comb(r, a)*moment(j, 2*a+(deg if index == j else 0))*
                   total(j+1, r-a, index, deg) for a in range(r+1))

    def m(x):
        return 2**x*normal(x)
    mass = sum(k*m(x)*total(0, r) for (x, r), k in g.items())
    assert mass > 0
    h0 = sum(k*2*x*(2*x-1)*m(x-1)*total(0, r) for (x, r), k in g.items() if x)
    per = sum(k*2*r*m(x)*total(0, r-1) for (x, r), k in g.items() if r)
    grad = [sum(k*2*r*m(x)*total(0, r-1, j, 1) for (x, r), k in g.items() if r) for j in range(5)]
    assert all(u == 0 for j, u in enumerate(grad) if j != 2) and grad[2] > 0
    hc = [per+sum(k*4*r*(r-1)*m(x)*total(0, r-2, j, 2) for (x, r), k in g.items() if r > 1)
          for j in range(5)]
    dc = [sum(k*m(x)*total(0, r, j, 2) for (x, r), k in diff.items()) for j in range(5)]
    h = {p:per+sum(u for c, u in zip(C, dc) if chi(p, c) == 1) for p in WORDS}
    h[I] = h0
    h.update(zip(C, hc))
    mean = grad[2]/(16*mass)
    cov = {p:(12*h[p]+sum(chi(p, q)*h[q] for q in WORDS))/(2560*mass) for p in WORDS}
    for p in WORDS:
        assert 256*cov[p]-16*sum(chi(p, q)*cov[q] for q in WORDS) == h[p]/mass
    uncentered = cov[B[0]]
    cov[B[0]] -= mean**2
    assert cov[B[0]] != uncentered
    assert 256*cov[B[0]]-16*sum(chi(B[0], q)*cov[q] for q in WORDS) != h[B[0]]/mass
    factor = cov[I]/3
    assert factor > 0
    for p in WORDS:
        if p not in B:
            assert cov[p] == factor*(3 if p in [I, *C[:2]] else 1)
    return [cov[p]/factor for p in B], mass, mean


def dilute(y):
    # Deliberate rational convex interpolation using the initial point and
    # the three points with 1/2 extra on one of the variable axes.
    eps = Q(1, 10**10)
    p = [(1-eps)*(q-1) for q in y]
    d = 10**12
    z = [Q(-((-x*d)//1), d) for x in p]
    coef = [2*(v-u) for u, v in zip(p, z)]
    assert all(x >= 0 for x in coef) and sum(coef) < eps
    assert [a+b/2 for a, b in zip(p, coef)] == z
    return [x+1 for x in z]


def traces(y):
    t = 39+sum(y)
    a = Q(3)/t
    b = (6+sum(y))/t
    u = t*(1-16*b+8*a)
    v = t*(3-8*b-8*a)
    ray = [t, u, 7*t-u-v, v]
    h = sum(x*r for x, r in zip((48, -8, 8, 0), ray))
    n = sum(x*x/m for x, m in zip(ray, (1, 21, 63, 35)))
    score = h*h/(7680*n)
    q = sum(y)/3
    assert score == 4*(3*q+11)**2/(5*(9*q*q+42*q+113))
    return ray, score


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check_words()
    tested = check_heat()
    f, d = spectral()
    s_list = [Q(613, 100), Q(626, 100), Q(675, 100), Q(9)]
    y = [Q(1)]*3
    steps = []
    for j, s in enumerate(s_list):
        raw, mass, m = step(f, d, y, s)
        if j == 0:
            assert raw[0] > Q(3, 2) and raw[1:] == [1, 1]
        z = dilute(raw)
        assert all(1 <= x < 3 for x in z)
        ray, score = traces(z)
        steps.append(dict(shift=str(s), input=list(map(str, y)), mass=str(mass),
                          mean_along_shift=str(m), before_dilution=list(map(str, raw)),
                          after_dilution=list(map(str, z)), score=str(score)))
        y = z[1:]+z[:1]
    assert Q(9813573436, 10**10) < score < Q(9813573437, 10**10)
    assert score > Q(9772217514, 10**10) and score < 1
    # Deleting the last step and confusing squared projection with cosine both fail.
    assert Q(steps[-2]['score']) < Q(9813573436, 10**10)
    assert score*score < Q(9813573436, 10**10)
    out = dict(radial_monomials=tested, radial_even_terms=len(f), residual_terms=len(d),
               fixed_variance_checks=4*33, full_hessian_checks=4*36,
               steps=steps, limiting_trace=list(map(str, ray)),
               score=str(score), gap=str(1-score), strict_finite_threshold='9813573436/10000000000',
               controls=['wrong pair heat coefficient', 'omitted centering correction',
                         'missing fourth step', 'extra squaring of fraction'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/11_shears.json').write_text(json.dumps(out, indent=2)+'\n')
    print('11 finite shears passed', float(score), list(map(float, ray)))


if __name__ == '__main__':
    main()
