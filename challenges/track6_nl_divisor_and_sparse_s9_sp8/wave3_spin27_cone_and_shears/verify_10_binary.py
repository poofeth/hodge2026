#!/usr/bin/env python3
"""Exact quaternion arithmetic for the arbitrary-size binary obstruction."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent


class Q:
    """Hamilton convention, complex realization [[a+ib,c+id],[-c+id,a-ib]]."""
    def __init__(self, a=0, b=0, c=0, d=0):
        self.v = tuple(F(x) for x in (a, b, c, d))

    def __repr__(self):
        return str(self.v)

    def __eq__(self, x):
        return self.v == quat(x).v

    def __bool__(self):
        return any(self.v)

    def __add__(self, x):
        return Q(*(a+b for a, b in zip(self.v, quat(x).v)))

    __radd__ = __add__

    def __neg__(self):
        return Q(*(-a for a in self.v))

    def __sub__(self, x):
        return self+(-x)

    def __rsub__(self, x):
        return (-self)+x

    def __mul__(self, x):
        a, b, c, d = self.v
        if not isinstance(x, Q):
            return Q(a*x, b*x, c*x, d*x)
        e, f, g, h = x.v
        return Q(a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                 a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)

    def __rmul__(self, x):
        return self*x

    def bar(self):
        a, b, c, d = self.v
        return Q(a, -b, -c, -d)

    def n(self):
        return sum(x*x for x in self.v)

    def inv(self):
        return self.bar()*(1/self.n())

    def block(self):
        a, b, c, d = self.v
        return ((Q(a, b), Q(c, d)), (Q(-c, d), Q(a, -b)))


def quat(x):
    return x if isinstance(x, Q) else Q(x)


X, Y, Z = Q(0, 1), Q(0, 0, 1), Q(0, 0, 0, 1)


def matrix(rows):
    return [list(map(quat, row)) for row in rows]


def diag(v):
    return [[quat(u) if i == j else Q() for j in range(len(v))] for i, u in enumerate(v)]


def eye(n):
    return diag([1]*n)


def scale(k, a):
    return [[k*x for x in row] for row in a]


def add(*args):
    return [[sum(v) for v in zip(*rows)] for rows in zip(*args)]


def sub(a, b):
    return add(a, scale(-1, b))


def adj(a):
    return [[x.bar() for x in row] for row in zip(*a)]


def mm(a, *args):
    for b in args:
        cols = list(zip(*b))
        assert len(a[0]) == len(b)
        a = [[sum(x*y for x, y in zip(u, v)) for v in cols] for u in a]
    return a


def norm(a):
    return sum(x.n() for row in a for x in row)


def trace(a):
    return sum(row[i].v[0] for i, row in enumerate(a))


def inner(a, b):
    return mm(adj(a), b)[0][0]


def outer(v):
    return mm(v, adj(v))


def solve(a, b):
    m = [u+v for u, v in zip(a, b)]
    n = len(m)
    w = F(1)
    for j in range(n):
        k = next(i for i in range(j, n) if m[i][j])
        m[j], m[k] = m[k], m[j]
        p = m[j][j]
        w *= p.n()
        inv = p.inv()
        m[j] = [inv*x for x in m[j]]
        for i in range(n):
            if i != j and m[i][j]:
                p = m[i][j]
                m[i] = [x-p*y for x, y in zip(m[i], m[j])]
    assert [row[:n] for row in m] == eye(n)
    return w, [row[n:] for row in m]


def part(k, mask):
    ids = [i for i in range(len(k)) if mask >> i & 1]
    w, e = solve([[k[i][j] for j in ids] for i in ids], eye(len(ids)))
    h = diag([0]*len(k))
    for r, i in enumerate(ids):
        for s, j in enumerate(ids):
            h[i][j] = e[r][s]
    return w, h


def data(k, v):
    assert adj(k) == scale(-1, k)
    nw = len(k)
    w, h, s, r = [], [], [], []
    for mask in range(1 << nw):
        a, u = part(k, mask)
        w.append(a)
        h.append(u)
        s.append(mm(v, u, adj(v)))
        b = mm(v, sub(eye(nw), mm(u, k)))
        p = mm(v, u)
        r.append([[[z[j]] for z in (p if mask >> j & 1 else b)] for j in range(nw)])
    center = scale(1/sum(w), add(*(scale(z, x) for z, x in zip(w, s))))
    return w, h, s, r, center


def exterior(s):
    y = len(s)*2
    b = [[s[i//2][j//2].block()[i % 2][j % 2] for j in range(y)] for i in range(y)]
    pairs = list(combinations(range(y), 2))
    return [[b[i][k]*b[j][l]-b[i][l]*b[j][k] for k, l in pairs] for i, j in pairs]


def operator(w, s):
    m = scale(1/sum(w), add(*(scale(z, x) for z, x in zip(w, s))))
    return scale(1/sum(w), add(*(scale(z, exterior(sub(x, m))) for z, x in zip(w, s))))


K = matrix([[X, 1+Y, Z], [-1+Y, 2*Y, 1-X], [Z, -1-X, X+Z]])
V = matrix([[1, X, 0], [0, Y, 1], [Z, 1, Y]])
C = matrix([[0, 1, 0], [-1, 0, 0], [0, 0, Z]])


def vertex_test():
    w, h, s, r, center = data(K, V)
    ids, bits = range(8), range(3)
    a = [add(mm(C, sub(x, center)), mm(sub(x, center), C)) for x in s]
    assert all(adj(x) == x for x in a)
    p = [[outer(u) for u in row] for row in r]
    lap = [[Q() for j in ids] for i in ids]
    edge_count = 0
    for i, j in product(ids, bits):
        t = i ^ (1 << j)
        edge = scale(w[i], p[i][j])
        assert edge == scale(w[t], p[t][j]) and norm(edge)
        lap[i][i] += trace(edge)
        lap[i][t] -= trace(edge)
        if t > i:
            edge_count += 1
            k = sub(K, mm(K, h[i], K))[j][j]
            assert w[t] == w[i]*k.n()
            assert sub(s[t], s[i]) == mm(r[i][j], [[k.inv()]], adj(r[i][j]))
            assert r[t][j] == mm(r[i][j], [[k.inv()]])
    _, sol = solve([row[:-1] for row in lap[:-1]], [[Q(w[i]*trace(a[i]))] for i in range(7)])
    x = [row[0].v[0] for row in sol]+[F(0)]
    residual = [sub(a[i], add(*(scale(x[i]-x[i ^ (1 << j)], p[i][j]) for j in bits))) for i in ids]
    assert all(trace(z) == 0 for z in residual)
    left = sum(w[i]*(norm(a[i])-trace(a[i])**2) for i in ids)
    vertices = sum(w[i]*norm(residual[i]) for i in ids)
    faces = 0
    count = 0
    for j, l in combinations(bits, 2):
        for i in ids:
            if i >> j & 1 or i >> l & 1:
                continue
            u, v, z = i | (1 << j), i | (1 << l), i | (1 << j) | (1 << l)
            def area(k):
                e, f = r[k][j], r[k][l]
                return w[k]*(norm(e)*norm(f)-inner(e, f).n())
            assert area(i) > 0 and area(i) == area(u) == area(v) == area(z)
            faces += 2*area(i)*(x[i]+x[z]-x[u]-x[v])**2
            count += 1
    assert left == faces+vertices > 0 and faces > 0 and vertices > 0
    assert left != faces/2+vertices and left != vertices
    total = sum(w)
    tau = sum(w[i]*norm(sub(s[i], center)) for i in ids)/total
    lower = sum(norm([[row[j]] for row in V])**2 for j in bits)/(total*total)
    assert tau >= lower > 0
    return dict(edges=edge_count, faces=count, lhs=str(left), vertex_term=str(vertices),
                face_term=str(faces), energy=str(tau), singleton_bound=str(lower))


def rotations():
    w, h, s, r, m = data(K, V)
    t0 = operator(w, s)
    out = []
    for p0 in [X, Y, Z, (X+2*Y+2*Z)*F(1, 3)]:
        a, p = F(3, 5), p0*F(4, 5)
        A, P = diag([a, 1, 1]), diag([p, 0, 0])
        t = add(A, mm(P, K))
        det, ti = solve(t, eye(3))
        k1 = mm(add(P, mm(A, K)), ti)
        v1 = mm(V, ti)
        assert sub(A, mm(k1, P)) == adj(ti)
        wt, _, st, _, mt = data(k1, v1)
        shift = mm(v1, P, adj(V))
        assert add(mt, shift) == m and det*sum(wt) == sum(w)
        assert operator(wt, st) == t0
        assert operator(w, st) != t0
        for b in range(0, 8, 2):
            k = sub(K, mm(K, h[b], K))[0][0]
            q, g = a+p*k, p+a*k
            assert q.n()+g.n() == 1+k.n()
            assert q.bar()*p+g.bar()*a == -k
            assert (q.inv()*p).n()*q.n()+(g.inv()*a).n()*g.n() == 1
            for bit, u, d in [(0, q.inv()*p, q), (1, g.inv()*a, g)]:
                assert wt[b+bit]*det == w[b]*d.n()
                assert add(st[b+bit], shift) == add(s[b], mm(r[b][0], [[u]], adj(r[b][0])))
        out.append(str(det))
    assert X*Y == Z and Y*X == -Z
    assert (X+Y)*(Y+Z) != (Y+Z)*(X+Y)
    return dict(rotations=4, determinant_factors=out, endpoints=32, exterior_entries=4*15**2)


def reduction():
    # An internal two-bit class with an external quaternionic port.
    a = matrix([[1], [1+Z]])
    v = matrix([[1], [X]])
    c = matrix([[1-Y]])
    u = matrix([[Z], [1]])
    k = matrix([[X, 1], [-1, 2*Y]])
    cross = mm(c, adj(a))
    t = [[*row, *b] for row, b in zip(k, scale(-1, adj(cross)))]+[cross[0]+[Z]]
    m = [[*x, *y] for x, y in zip(mm(v, adj(a)), u)]
    w, _, s, _, _ = data(t, m)
    z = [part(k, i) for i in range(4)]
    vals = [mm(adj(a), h, a)[0][0] for _, h in z]
    weights = [d for d, _ in z]
    m0 = sum(weights)
    m1 = sum(d*y for d, y in zip(weights, vals))
    m2 = sum(d*y.n() for d, y in zip(weights, vals))
    base = m0-m1.n()/m2
    assert base > 0 and m2 > 0 and m1
    # Algebraic replacement uses alpha'^4=m2/base and
    # K'11=-m1/sqrt(base*m2).  Test all three scaled moments.
    assert base*(1+m1.n()/(base*m2)) == m0
    assert base*(m1*(1/base)) == m1 and base*(m2/base) == m2
    for j in [0, 1]:
        d, h = part([[Z]], j)
        g = mm(adj(c), h, c)[0][0]
        r = sub(v, mm(u, h, c))
        s0 = mm(u, h, adj(u))
        for i in range(4):
            b = i+4*j
            y = vals[i]
            den = 1+g*y
            f = y*den.inv()
            assert d*weights[i]*den.n() == w[b]
            assert den.n()*f == y-y.n()*g and den.n()*f.n() == y.n()
            assert add(s0, mm(r, [[f]], adj(r))) == s[b]
            if j and i:
                assert den.n()*f != y+y.n()*g
    return dict(class_size=2, subset_checks=8, m0=str(m0), m1=list(map(str, m1.v)),
                m2=str(m2), common_factor=str(base))


def lifts():
    k = scale(F(1, 3), matrix([[-4*X, 5*X], [5*X, -4*X]]))
    v = matrix([[2, -1], [-1, 2]])
    w, h, s, r, center = data(k, v)
    # Two lifted real symmetric directions and two automatic quaternionic ones.
    rows = [(matrix([[0, X], [X, 0]]), [-3, -3], [4*X, 4*X]),
            (diag([X, -X]), [4, -4], [3*X, -3*X]),
            (diag([Y, Y]), [0, 0], [5*Y, 5*Y]),
            (diag([Z, Z]), [0, 0], [5*Z, 5*Z])]
    cs = [a for a, _, _ in rows]
    assert all(mm(a, a) == scale(-1, eye(2)) for a in cs)
    assert all(mm(a, b) == scale(-1, mm(b, a)) for a, b in combinations(cs, 2))
    for a, dd, ll in rows:
        d, l = scale(F(1, 5), diag(dd)), scale(F(1, 5), diag(ll))
        assert mm(a, v) == mm(v, sub(l, mm(d, k)))
        assert sub(mm(k, l), mm(adj(l), k)) == add(mm(k, d, k), d)
        if any(dd):
            assert sub(mm(k, l), mm(adj(l), k)) != sub(mm(k, d, k), d)
        power = 0
        for i in range(4):
            p = sub(s[i], center)
            g = add(mm(a, p), mm(p, a))
            u = sub(eye(2), mm(h[i], k))
            rhs = mm(v, add(mm(u, d, adj(u)), mm(h[i], d, h[i])), adj(v))
            assert g == rhs
            power += w[i]*(norm(g)-trace(g)**2)
        assert power == 0
    a = matrix([[0, 1], [-1, 0]])
    p = [sub(x, center) for x in s]
    g = [add(mm(a, x), mm(x, a)) for x in p]
    other = sum(t*(norm(u)-trace(u)**2) for t, u in zip(w, g))
    assert other > 0
    return dict(lifted_directions=len(cs), vertices=4, other_test=str(other))


def lie():
    # Clifford words indexed by subsets. Every letter squares to -1.
    inds = [frozenset(t) for n in [1, 2] for t in combinations(range(5), n)]
    flips = [x for x in inds if len(x) == 2]
    def chars(w):
        return tuple(len(w & x) % 2 for x in flips)
    def bracket(a, b):
        def hit(x, y):
            return (-1)**(len(x & y)+sum(i > j for i in x for j in y))
        return (hit(a, b)-hit(b, a), a ^ b)
    assert len(set(map(chars, inds))) == 15
    assert all(not c or d in inds for c, d in (bracket(x, y) for x, y in product(inds, repeat=2)))
    lengths = []
    for a in inds:
        seen = {a}
        while True:
            bigger = seen | {d for x in seen for y in inds for c, d in [bracket(x, y)] if c}
            if bigger == seen:
                break
            seen = bigger
        assert len(seen) == 15
        lengths.append(len(seen))
    local = 1+3+3+4
    assert local < 15
    # Four letters give complementary pairs among these sign characters.
    bad = [x for x in flips if 4 not in x]
    small = [x for x in inds if 4 not in x]
    assert len(set(tuple(len(x & y) % 2 for y in bad) for x in small)) < len(small)
    return dict(distinct_sign_characters=15, simple_ideal_sizes=lengths,
                largest_local_dimension=local, sharp_period_ceiling=4)


def main():
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    out = dict(face_identity=vertex_test(), rotations=rotations(), reduction=reduction(),
               lift=lifts(), lie=lie(),
               controls=['halved face weight', 'omit squares', 'incorrectly retained old weights',
                         'reversed Schur sign', 'wrong sign in graph stabilizer', 'four-letter sign separation'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/10_binary.json').write_text(json.dumps(out, indent=2)+'\n')
    print('10 binary tests passed', out['face_identity']['lhs'], out['lift'], out['lie']['sharp_period_ceiling'])


if __name__ == '__main__':
    main()
