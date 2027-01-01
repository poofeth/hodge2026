"""Small exact polynomial operations. Exponents fit in six five-bit slots."""
from functools import lru_cache
from itertools import combinations, product
from collections import defaultdict

P = 13
ONE = {0: 1}
X = [{1 << (5*i): 1} for i in range(6)]
PARITY = sum(1 << (5*i) for i in range(6))


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


@lru_cache(None)
def mons(n, d):
    if n == 1:
        return ((d,),)
    return tuple((i,) + t for i in range(d+1) for t in mons(n-1, d-i))


def pack(e):
    return sum(x << (5*i) for i, x in enumerate(e))


def unpack(a):
    return tuple((a >> (5*i)) & 31 for i in range(6))


def terms(f):
    return [list(unpack(a)) + [x] for a, x in sorted(f.items()) if x]


def inc(d, f, c=1, p=P):
    for k, v in f.items():
        w = (d.get(k, 0) + c*v) % p
        if w:
            d[k] = w
        else:
            d.pop(k, None)
    return d


def mul(f, g, p=P):
    a = defaultdict(int)
    for x, v in f.items():
        for y, w in g.items():
            a[x+y] += v*w
    return {k: v % p for k, v in a.items() if v % p}


def lin(c, forms, p=P):
    d = {}
    for x, f in zip(c, forms, strict=True):
        inc(d, f, x, p)
    return d


def deriv(f, i, p=P):
    v = 1 << (5*i)
    return {a-v: b*((a//v) % 32) % p for a, b in f.items() if b*((a//v) % 32) % p}


def jacdet(forms, p=P):
    mat = [[deriv(f, i, p) for i in range(6)] for f in forms]

    @lru_cache(None)
    def rec(cols):
        if not cols:
            return ONE
        d = {}
        for j, c in enumerate(cols):
            v = mat[len(mat)-len(cols)][c]
            if v:
                inc(d, mul(v, rec(cols[:j]+cols[j+1:]), p), (-1)**j, p)
        return d

    return rec(tuple(range(6)))


def rref(a, n, p=P):
    b = [[x % p for x in row] for row in a]
    h = 0
    piv = []
    for i in range(n):
        z = next((z for z in range(h, len(b)) if b[z][i]), None)
        if z is None:
            continue
        b[z], b[h] = b[h], b[z]
        u = pow(b[h][i], -1, p)
        b[h] = [x*u % p for x in b[h]]
        for z in range(len(b)):
            if z != h and b[z][i]:
                m = b[z][i]
                b[z] = [(x-m*y) % p for x, y in zip(b[z], b[h])]
        h += 1
        piv.append(i)
    return b[:h], piv


def inverse(a, p=P):
    n = len(a)
    aug = [list(row) + [int(i == j) for j in range(n)] for i, row in enumerate(a)]
    b, piv = rref(aug, n, p)
    require(len(piv) == n, 'singular change of coordinates')
    return [row[n:] for row in b]


def rank(b, p=P):
    # Forward elimination modifies the input.
    h = 0
    for i in range(len(b[0])):
        k = next((z for z in range(h, len(b)) if b[z][i]), None)
        if k is None:
            continue
        b[k], b[h] = b[h], b[k]
        u = pow(b[h][i], -1, p)
        row = b[h] = [x*u % p for x in b[h]]
        for z in range(h+1, len(b)):
            m = b[z][i]
            if m:
                b[z] = [(x-m*y) % p for x, y in zip(b[z], row)]
        h += 1
    return h


def det(a):
    if not a:
        return 1
    return sum((-1)**i*v*det([r[:i]+r[i+1:] for r in a[1:]])
               for i, v in enumerate(a[0])) % P


def proj(v):
    for a in v:
        if a % P:
            return tuple(x*pow(a, -1, P) % P for x in v)
    return None


def matchings(a):
    if not a:
        yield []
        return
    for j in range(1, len(a)):
        for tail in matchings(a[1:j]+a[j+1:]):
            yield [(a[0], a[j])] + tail


def planes(m):
    roots = [i for i in range(1, P) if i**3 % P == 1]
    for ll in matchings(list(range(m))):
        for w in product(roots, repeat=m//2):
            yield [(i, j, k) for (i, j), k in zip(ll, w)]


def coords(a):
    y = [mul(x, x) for x in X]
    return [lin(r, y[:4]) for r in inverse(a)] + y[4:]


def sextic(u):
    return lin([1]*6, [mul(mul(v, v), v) for v in u])


def branch(a, ll):
    r = [list(row)+[0, 0] for row in a] + [[0,0,0,0,1,0], [0,0,0,0,0,1]]
    return [[(row[j]-w*row[i]) % P for i, j, w in ll] for row in r]


def equations(u, data):
    ll, sel, c = (data[k] for k in ('pairs', 'split', 'change'))
    require(sorted(t for i, j, _ in ll for t in (i, j)) == list(range(6))
            and all(pow(w, 3, P) == 1 for i, j, w in ll), 'bad cubic plane')
    z = [lin([1,w], [u[i],u[j]]) for i, j, w in ll]
    q = [lin([1,-w,w*w], [mul(u[i],u[i]),mul(u[i],u[j]),mul(u[j],u[j])])
         for i, j, w in ll]
    eq = []
    for k, b in enumerate(zip(*inverse(c))):
        h, g = lin(b, q), lin(c[k], z)
        if k < len(sel):
            i, j, a = sel[k]
            v = lin([1,a], [X[i], X[j]])
            t = lin([1,-a], [X[i], X[j]])
            require(g == mul(t,v), 'false linear split')
            g, h = t, mul(v, h)
        eq.extend([g, h])
    require(lin([1]*3, [mul(g,h) for g,h in zip(eq[::2],eq[1::2])]) == sextic(u),
            'surface identity')
    return eq


def trace(a):
    # Compute the dual of the all-even degree 16 part of the four-variable ring.
    f = sextic(coords(a))
    m = [2*pack(e) for e in mons(4, 8)]
    polys = []
    for i in range(4):
        h = mul(X[i], deriv(f, i))
        for e in mons(4, 5):
            g = mul({2*pack(e): 1}, h)
            polys.append([g.get(x, 0) for x in m])
    mat, piv = rref(polys, len(m))
    require(len(mat) == len(m)-1, 'socle dimension')
    j, = set(range(len(m))) - set(piv)
    tail = (4 << 20) + (4 << 25)
    return {m[t]+tail: v for t,v in [(j,1)]+[(t,-r[j] % P) for t,r in zip(piv,mat)] if v}


@lru_cache(None)
def target_groups():
    targets = defaultdict(list)
    for e in mons(6,12):
        a = pack(e)
        targets[a & PARITY, e[4], e[5]].append(a)
    return targets


def moment(t, pol):
    f = defaultdict(int)
    groups = target_groups()
    for e, x in pol.items():
        i, j = 4-(e >> 20 & 31), 4-(e >> 25 & 31)
        for a in groups.get((e & PARITY, i, j), ()):
            f[a] += x*t.get(e+a, 0)
    return {t: v % P for t, v in f.items() if v % P}


def catalecticant(values):
    m = [pack(e) for e in mons(6,6)]
    return [[values.get(a+b, 0) for b in m] for a in m]
