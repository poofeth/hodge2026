#!/usr/bin/env python3
"""Exact finite contact calculation for two-dimensional Gaussian subtori."""
from collections import Counter,defaultdict
from itertools import product,combinations
from math import comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
P=101
I=10
U=(1,P-1,I,P-I)


def sign(ix):
    return (-1)**sum(a>b for a,b in combinations(ix,2))


def inv(c):
    return pow(c,-1,P)


def unit(i,n):
    return tuple(int(i==j) for j in range(n))


def add(x,y,c=1):
    return tuple((a+c*b)%P for a,b in zip(x,y,strict=True))


def elim(rows):
    piv,idx={},[]
    for j,row in enumerate(rows):
        t={i:c%P for i,c in row.items() if c%P}
        while t:
            k=min(t)
            x=t[k]
            if k not in piv:
                piv[k]={i:y*inv(x)%P for i,y in t.items()}
                idx.append(j)
                break
            for i,y in piv[k].items():
                a=(t.get(i,0)-y*x)%P
                if a: t[i]=a
                else: t.pop(i,None)
    return len(piv),idx


def sum_rows(items):
    c=Counter()
    for r,s in items:
        for i,b in r.items():
            c[i]+=b*s
    return {k:v%P for k,v in c.items() if v%P}


def exterior(*args):
    return sum_rows([({tuple(sorted(j)):1},prodval*sign(j))
                     for terms in product(*[[(i,x) for i,x in enumerate(v) if x] for v in args])
                     for j,prodval in [(tuple(t[0] for t in terms),product_entries(terms))]
                     if len(set(j))==len(j)])


def product_entries(items):
    v=1
    for i,c in items:
        v*=c
    return v%P


def local(wrong=False,drop=False,triangles=False):
    n=4
    e=[unit(i,n) for i in range(n)]
    forms=[(i,j,t) for i,j in combinations(range(4),2) for t in U]
    def ray(q):
        i,j,t=q
        return add(e[i],e[j],t)
    def B(q,y,z):
        i,j,_=q
        k,l=sorted(set(range(4))-{i,j})
        return {forms.index(q):(y[k]*z[l]-y[l]*z[k])%P}
    tests=[]
    # The four unrestricted values of the global tensor with the
    # antiholomorphic slot outside the other three.
    for i,j,t in forms:
        k,l=sorted(set(range(4))-{i,j})
        tests.append({i:t*sign((j,k,l)),j:inv(t)*sign((i,k,l))})
    assert elim(tests)[0]==4
    equations=[]
    for a,b,c in product(U,repeat=3):
        if drop and any(t not in (1,P-1) for t in [a,b,c]): continue
        w=1,a,b,c
        planes=[]
        for i,j,k,l in [(0,1,2,3),(0,2,1,3),(0,3,1,2)]:
            x=i,j,w[j]
            y=k,l,(w[l]*inv(w[k]))%P
            assert add(ray(x),ray(y),w[k])==w
            planes.append((x,y,w[k]))
        for (x,y,s),(z,t,h) in combinations(planes,2):
            # L wedge y wedge t, with L=x+s*y=z+h*t.
            assert exterior(w,ray(y),ray(t))
            v,r=ray(y),ray(t)
            equations.append(sum_rows([(B(x,v,r),1),(B(y,ray(x),r),-(s if wrong else inv(s))),
                                       (B(z,r,v),1),(B(t,ray(z),v),-(h if wrong else inv(h)))]))
    if triangles:
        equations=[]
        for i,j,k in combinations(range(4),3):
            l=next(v for v in range(4) if v not in (i,j,k))
            for a,b in product(U,repeat=2):
                if drop and any(t not in (1,P-1) for t in [a,b]): continue
                x=i,j,a
                y=j,k,b
                z=i,k,(-a*b)%P
                assert add(ray(x),ray(y),-a)==ray(z)
                # z=x-a*y. Its conjugate coefficient on y is -bar a.
                equations.append(sum_rows([(B(z,ray(y),e[l]),1),(B(x,ray(y),e[l]),-1),
                                           (B(y,ray(x),e[l]),-(a if wrong else inv(a)))]))
    rank,idx=elim(equations)
    failed=sum(bool(sum_rows([(tests[i],c) for i,c in row.items()])) for row in equations)
    if not drop and not wrong:
        assert rank==20 and len(equations)==(64 if triangles else 192) and failed==0
        # Delete one row in an independent set, not a redundant equation.
        assert elim([equations[j] for j in idx[1:]])[0]==19
    return dict(rank=rank,independent_rows=idx,global_tests_failed=failed)


def rays(n):
    e=[unit(i,n) for i in range(n)]
    return e+[add(e[i],e[j],u) for i,j in combinations(range(n),2) for u in U]


def key(x,y):
    b=exterior(x,y)
    c=inv(b[min(b)])
    return tuple(sorted((k,v*c%P) for k,v in b.items()))


def small_full(n=4):
    # Independent dual elimination without the B_x reduction. Use a
    # separate dual variable for each primitive triple and conjugate
    # coordinate of the local contact space, compressed by its basis.
    X=rays(n)
    e=[unit(i,n) for i in range(n)]
    triples=list(combinations(range(n),3))
    dirn,spaces,under={},[],defaultdict(dict)
    conjug={x:tuple(inv(c) if c else 0 for c in x) for x in X}
    def basis(x,y):
        b=[]
        for v in e:
            z=exterior(x,y,v)
            if z and elim(b+[z])[0]>len(b):
                b.append(z)
        assert len(b)==n-2
        return b
    def get(x,y):
        k=key(x,y)
        if k not in dirn:
            a=len(dirn)
            dirn[k]=a
            B=basis(x,y)
            f=[{(t,i):c*v%P for t,c in b.items() for i,v in enumerate(conjug[p]) if v}
               for p in [x,y] for b in B]
            i0=2*(n-2)*a
            piv={}
            for i,z in enumerate(f,i0):
                w={i:1}
                while z:
                    t=min(z)
                    m=z[t]
                    if t not in piv:
                        piv[t]=sum_rows([(z,inv(m))]),sum_rows([(w,inv(m))])
                        break
                    q,r=piv[t]
                    z=sum_rows([(z,1),(q,-m)])
                    w=sum_rows([(w,1),(r,-m)])
            assert len(piv)==len(f)
            spaces.append(piv)
        return dirn[k]
    def coords(a,z):
        w=[]
        while z:
            t=min(z)
            m=z[t]
            q,r=spaces[a][t]
            w.append((r,m))
            z=sum_rows([(z,1),(q,-m)])
        return sum_rows(w)
    def edge(x,xb,a,b,y,z):
        g={(t,i):d*v%P for t,d in exterior(x,y,z).items() for i,v in enumerate(xb) if v}
        assert g and a!=b
        return sum_rows([(coords(a,g),1),(coords(b,g),-1)])
    for i,j in combinations(X,2):
        a=get(i,j)
        under[i][a]=j
        under[j][a]=i
    rows=[]
    omit={a:max(x for x,u in under.items() if a in u) for a in range(len(dirn))
          if sum(a in u for u in under.values())==3}
    redundant=[]
    for x,nb in under.items():
        for a,b in combinations(nb,2):
            bucket=redundant if x==omit.get(a) or x==omit.get(b) else rows
            bucket.append(edge(x,conjug[x],a,b,nb[a],nb[b]))
    r0=elim(rows)[0]
    nv=2*(n-2)*len(dirn)
    assert nv-r0==n*comb(n-1,2)+24
    rt=elim(rows+redundant)[0]
    assert nv-rt==n*len(triples)
    for a,b,c in product(U,repeat=3):
        w=1,a,b,c
        q=[]
        for i,j,k,l in [(0,1,2,3),(0,2,1,3),(0,3,1,2)]:
            x=add(e[i],e[j],w[j])
            y=add(e[k],e[l],w[l]*inv(w[k]))
            q.append((get(x,y),y))
        for (s,y),(t,z) in combinations(q,2):
            rows.append(edge(w,tuple(inv(i) for i in w),s,t,y,z))
    r=elim(rows)[0]
    assert nv-r==n*len(triples)==16
    return dict(planes=len(dirn),variables=nv,two_rays_each_rank=r0,with_triples_rank=rt,with_four_sets_rank=r,rows=len(rows))


def main():
    assert I**2%P==P-1
    plain=local()
    triangles=local(triangles=True)
    err=local(wrong=True)
    short=local(drop=True)
    assert err['global_tests_failed'] and short['rank']<20
    n=16
    # A singleton x and a pair x see the same 435 incident planes.
    grid=rays(n)
    counts=[]
    for x in [grid[0],grid[n]]:
        counts.append(len({key(x,y) for y in grid if y!=x}))
    assert counts==[435,435]
    a=comb(n,2)
    b=12*comb(n,3)
    c=16*comb(n,3)
    d=48*comb(n,4)
    total=a+b+c+d
    assert 6*a+2*b+3*c+2*d==435*len(grid)
    h=n*comb(n-1,2)
    k=comb(n,4)
    full=n*comb(n,3)
    assert full==h+4*k
    inputs=total*2*(n-2)
    first=len(grid)*comb(435,2)
    crosses=192*k
    out=dict(prime=P,imaginary=I,one_four_set=plain,triangles=triangles,direct_four_coordinate_system=small_full(),
             gaussian=dict(n=n,planes=total,directed_space_dimension=inputs,edges_shared_input_ray=first,
                      crossing_edges=crosses,two_rays_per_plane_dual=h+24*k,
                      quotient_dimension=full,transfer_rank=inputs-full,
                      independent_conditions_from_either_extra_set=20*k),
             faults=dict(ignored_conjugation=err,just_real_crossings=short))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/88_contacts.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out['gaussian'],out['direct_four_coordinate_system'])


if __name__=='__main__':
    main()
