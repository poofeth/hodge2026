"""Geometric certificates for the four-variable block of the sextic."""
from itertools import combinations
from algebra import P, det, inverse, planes, proj, require, rref


def smooth(a):
    m = inverse(a)
    cols = list(zip(*m))
    def cubic(v):
        return sum(x**3 for x in v) % P
    points = [cubic(v) for v in cols]
    require(all(points), 'coordinate vertex')
    discr = []
    for v,w in combinations(cols,2):
        b = 3*sum(x*x*y for x,y in zip(v,w)) % P
        c = 3*sum(x*y*y for x,y in zip(v,w)) % P
        s,t = cubic(v),cubic(w)
        discr.append((b*b*c*c-4*s*c**3-4*b**3*t-27*s*s*t*t+18*s*b*c*t) % P)
    require(all(discr), 'binary cubic')
    for r in a:
        require(r.count(0) == 1 and all(x**3 % P == 1 for x in r if x),
                'branch row type')
    return dict(vertices=points, binary_discriminants=discr, ternary_sections=4)


def line_counts(a):
    counts = []
    for ll in planes(4):
        forms = [proj([r[j]-w*r[i] for i,j,w in ll]) for r in a]
        counts.append(len(set(forms)-{None}))
    require(len(counts)==27 and min(counts)>=3, 'line image')
    return counts


def trim(f):
    while f and f[-1] == 0:
        f.pop()
    return f


def rem(f,g):
    f = f[:]
    while f and len(f) >= len(g):
        r = f[-1]*pow(g[-1],-1,P) % P
        h = len(f)-len(g)
        for j in range(len(g)):
            f[h+j] = (f[h+j]-r*g[j]) % P
        trim(f)
    return f


def gcd(f,g):
    while g:
        f,g = g,rem(f,g)
    return [a*pow(f[-1],-1,P) % P for a in f] if f else []


def bordered(r,ll,a,b):
    (i,j,k),(u,v,w) = ll
    l,m,n = r[j]-k*r[i],r[v]-w*r[u],r[i]*a+r[u]*b
    return det([[6*a*k*k,0,-3*a*a*k,l],
                [0,6*b*w*w,-3*b*b*w,m],
                [-3*a*a*k,-3*b*b*w,2*(a**3+b**3),n],
                [l,m,n,0]])


def pencil(rows,ll):
    polys,at_inf = [],[]
    for r in rows:
        # The determinant is homogeneous of degree 4 in (a,b).
        mat,_ = rref([[i**j for j in range(5)]+[bordered(r,ll,1,i)]
                      for i in range(5)],5)
        f = [row[-1] for row in mat]
        at_inf.append(bordered(r,ll,0,1))
        require(at_inf[-1]==f[4], 'degree of bordered determinant')
        for t in (5,8,12):
            require(sum(x*t**j for j,x in enumerate(f)) % P == bordered(r,ll,1,t),
                    'quartic interpolation')
        polys.append(f)
    g = []
    for f in polys:
        g = gcd(g,trim(f[:]))
    require(g==[1], 'conic finite parameter')
    require(any(at_inf), 'conic infinite parameter')
    return dict(line=ll, quartics=polys, gcd=g, infinity=at_inf)


def geometric_certificate(a):
    s = smooth(a)
    counts = line_counts(a)
    pencils = [pencil(a,ll) for ll in planes(4)]
    return dict(smooth=s, directions=counts, pencils=pencils)
