#!/usr/bin/env python3
"""Small positive surface class. Coefficients are exact Gaussian integers."""
from collections import Counter
from itertools import combinations,product
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parent
N=16
PAIR=list(combinations(range(N),2))
STD=tuple((k,1) for k in range(16))
U=(1,-1,1j,-1j)


def word(w):
    def f(col):
        a,b=col,1
        for k,c in enumerate(w[::-1]):
            if c in 'XJ': a^=1<<k
            if (c=='J' and not (col>>k&1)) or (c=='Z' and (col>>k&1)): b=-b
        return a,b
    return tuple(map(f,range(N)))


def mul(a,b):
    return tuple((a[i][0],c*a[i][1]) for i,c in b)


def apply(a,x):
    v=[0]*N
    for y,(i,c) in zip(x,a,strict=True):
        v[i]=c*y
    return tuple(v)


def plus(x,y,scalar=1):
    return tuple(a+scalar*b for a,b in zip(x,y,strict=True))


def bar(x):
    return tuple(z.conjugate() for z in x)


G=[word(w+'I') for w in ['JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ']]
EPS=word('IIIJ')


def base():
    x=tuple({0:1,2:1j,5:1j,7:-1}.get(i,0) for i in range(N))
    y=tuple(-s for s in apply(EPS,bar(x)))
    return x,y


def frames(join):
    xy=base()
    left=[xy]+[tuple(apply(mul(G[0],g),v) for v in xy) for g in G[1:4]]
    if join:
        return [(u,apply(G[0],u)) for t in left for u in t]
    return left+[tuple(apply(G[0],u) for u in t) for t in left]


def move(p):
    a=list(range(7))
    ww=[]
    for j in range(7):
        k=a.index(p[j])
        if j!=k:
            ww.append(mul(G[a[j]],G[a[k]]))
            a[j],a[k]=a[k],a[j]
    assert a==list(p)
    def f(x):
        for g in ww: x=plus(x,apply(g,x))
        return x
    return f


def inner(x,y):
    return sum(a.conjugate()*b for a,b in zip(x,y,strict=True))


def wedge(x,y):
    return {ij:c for ij in PAIR for i,j in [ij] if (c:=x[i]*y[j]-x[j]*y[i])}


def unit_wedge(x,y):
    # The only denominators used below are powers of two.
    v=wedge(x,y)
    a=v[min(v)]
    d=a.real**2+a.imag**2
    assert int(d)==d and int(d).bit_count()==1
    v={ij:b*a.conjugate()/d for ij,b in v.items()}
    assert all(c in U for c in v.values())
    return v


def incidence(a,b):
    h,k=a
    v,w=b
    n,m=inner(h,h).real,inner(v,v).real
    c,d,e,f=inner(h,v),inner(h,w),inner(k,v),inner(k,w)
    def mag(z):return z.real**2+z.imag**2
    num=mag(c)+mag(d)+mag(e)+mag(f)
    # We certify strict separation by num<n*m without floating tolerances.
    assert 0<=num<n*m
    r=4*num/(n*m)
    assert r==int(r)
    return int(r)


def axes():
    for k in range(4):
        for ij in combinations(range(7),k):
            for col in ('I' if k in (0,3) else 'XJZ'):
                m=mul(word('III'+col),EPS)
                for i in ij:m=mul(G[i],m)
                assert mul(m,m)==tuple((i,-1) for i in range(16))
                yield (k,ij,col),{(i,j):c for j,(i,c) in enumerate(m) if i<j}


def basis_coords(w):
    for name,u in axes():
        val=sum(w.get(i,0)*c for i,c in u.items())
        if val:yield name,val


def add(a,w,n=1):
    for (i,b),(j,c) in product(w.items(),repeat=2):
        a[i,j]+=n*b*c.conjugate()


def lower(a,g):
    out=Counter()
    for (ij,(k,l)),z in a.items():
        for x,y,t in [(k,l,1),(l,k,-1)]:
            r,c=g[x]
            if r not in ij:
                out[tuple(sorted((*ij,r))),y]+=z*t*c*(-1)**sum(i>r for i in ij)
    return len([c for c in out.values() if c])


def design():
    perm=(0,1,2,6,4,3,5)
    starts=[(2,4,5,6,0,1,3),(0,5,3,6,1,2,4),(0,1,6,5,2,3,4)]
    for j,q in enumerate(starts):
        for a in range(7):
            yield j,tuple(perm[(q[k]+a)%7] for k in [0,1,3,2,4,5,6])


def main():
    out=Counter()
    cells=[]
    hist=Counter()
    for j,p in design():
        f=move(p)
        q=Counter()
        for x0,y0 in frames(j):
            x,y=f(x0),f(y0)
            assert inner(x,y)==0 and inner(x,x)==inner(y,y)!=0
            w=unit_wedge(x,y)
            assert len(w)==16
            cells.append((x,y))
            add(out,w)
            t=dict(basis_coords(w))
            assert len(t)==8 and all(i[0]!=1 for i in t)
            add(q,t)
        q={k:v for k,v in q.items() if v}
        assert len(q)==8 and all(i==h and z==128 for (i,h),z in q.items())
        d=Counter(i[0] for i,h in q)
        assert [d[s] for s in range(4)]==([0,0,6,2] if j else [1,0,6,1])
        hist.update(i for i,h in q)
    basis=dict(axes())
    assert len(cells)==168 and len(basis)==120
    assert all(hist[x]==(7,0,2,1)[x[0]] for x in basis)
    meet=Counter(incidence(x,y) for x,y in combinations(cells,2))
    assert max(meet)==2
    z=Counter()
    rank=0
    for u,v in basis.items():
        assert len(v)==8
        add(z,v,(6,-1,1,0)[u[0]])
        rank+=int(hist[u]>0)
    assert rank==99
    assert all(out[i,j]==16*(i==j)+2*z[i,j] for i,j in product(PAIR,repeat=2))
    P={(i,j):5*z[i,j]-16*(i==j) for i,j in product(PAIR,repeat=2)}
    assert sum(t*t for t in P.values())==161280
    pairing=-sum((u*out[j,i]).real for (i,j),u in P.items())
    degree=sum(out[i,i].real for i in PAIR)
    assert pairing==-64512 and degree==2688
    A=[mul(g,EPS) for g in G]
    normals=[lower(out,g) for g in A]
    assert not any(normals)
    # Plant one missing joining plane and a second error preserving degree.
    miss=out.copy()
    add(miss,unit_wedge(*cells[-1]),-1)
    faulty=miss.copy()
    add(faulty,unit_wedge(*cells[0]))
    fault=[lower(faulty,g) for g in A]
    removed=[lower(miss,g) for g in A]
    assert sum(fault)>0 and sum(removed)>0
    assert sum(faulty[i,i].real for i in PAIR)==degree
    result=dict(bases=21,planes=len(cells),degree_per_plane=16,
                theta2_over_2=int(degree),primitive_pairing=int(pairing),rank=rank,
                block_eigenvalues=[112,0,32,16],frame_counts=[7,0,2,1],
                four_times_sum_squared_principal_cosines=dict(sorted(meet.items())),
                period_residual_sizes=normals,removed_one=removed,duplicate_instead=fault)
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/89_frames.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)


if __name__=='__main__':
    main()
