#!/usr/bin/env python3
"""Four coupled sites by signed permutations of the eight spin coordinates."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, combinations, combinations_with_replacement, permutations
from math import comb, prod, factorial
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
cache=lru_cache(None)
r8=range(8)


def tr(a):
    return list(map(list,zip(*a)))


def mm(a,b):
    v=tr(b)
    return [[sum(x*y for x,y in zip(row,col)) for col in v] for row in a]


def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def word(w):
    m=[[1]]
    for z in w:
        a={'I':eye(2),'X':[[0,1],[1,0]],'J':[[0,1],[-1,0]]}[z]
        m=[[x*y for x in r for y in v] for r in m for v in a]
    return m


def pf(a):
    if not a:return 1
    return sum((-1)**(j+1)*a[0][j]*pf([[x for i,x in enumerate(row) if i and i!=j]
               for k,row in enumerate(a) if k and k!=j]) for j in range(1,len(a)) if a[0][j])


def octonions():
    y=[eye(8)]+[[[0]*8 for _ in r8] for _ in range(7)]
    for i in range(1,8):
        y[i][i][0]=1
        y[i][0][i]=-1
    for u,v,w in [(1,2,3),(1,4,5),(1,7,6),(2,4,6),(2,5,7),(3,4,7),(3,6,5)]:
        for i,j,k in ((u,v,w),(v,w,u),(w,u,v)):
            y[i][k][j]=1
            y[j][k][i]=-1
    for i,u in enumerate(y):
        assert mm(u,tr(u))==eye(8)
        for v in y[:i]:
            x=mm(u,tr(v))
            assert not any(x[k][j]+x[j][k] for k,j in product(r8,repeat=2))
    assert pf(mm(mm(word('XJI'),tr(word('JII'))),word('JXJ')))==1 and pf(y[1])==-1
    ans=[]
    for i in r8:
        row=[]
        for j in r8:
            a=[(k,x[i][j]) for k,x in enumerate(y) if x[i][j]]
            assert len(a)==1
            row.append(a[0])
        ans.append(row)
    return ans


def parity(v):
    return (-1)**sum(i>j for i,j in combinations(v,2))


def mask(a):
    return sum(1<<i for i in a)


def table():
    # Rows and columns are the spin coordinates used within the site.
    g=octonions()
    m=[[0]*256 for _ in range(256)]
    m[0][0]=m[255][255]=14
    m[0][255]=m[255][0]=2
    for k in [2,4]:
        x=list(combinations(r8,k))
        a1={j:[(parity(r),r) for r in permutations(j)] for j in x}
        for a,b in product(x,repeat=2):
            z=0
            for sign,v in a1[b]:
                w=0
                for i,j in zip(a,v):
                    l,s=g[i][j]
                    sign*=s
                    w^=1<<l
                if w:continue
                if k==4 and len({g[i][j][0] for i,j in zip(a,v)})==1:sign*=3
                z+=sign
            if k==4:
                assert z%12==0
                z//=12
            u,v=mask(a),mask(b)
            m[u][v]=z
            if k==2:m[255-u][255-v]=(-1)**(sum(a)+sum(b))*z
    assert sum(bool(h) for row in m for h in row)==704
    return m


@cache
def cross(a,b):
    return sum((a>>(i+1)).bit_count() for i in range(4) if b>>i&1)


def shuffle(r):
    return (-1)**sum(cross(a,b) for a,b in combinations(r,2))


# Entries of each row are the even subsets used by one spin coordinate.
R=(0,3,5,9,6,10,12,15)
R5=R+(17,18,20,24,23,27,29,30)


def occupancy(r,n):
    return tuple(255^sum(((a>>j)&1)<<i for i,a in enumerate(r)) for j in range(n))


def powers(r,rows):
    d=Counter(r)
    return tuple(d[h] for h in rows[1:])


def patterns(n):
    if n==4:
        yield from combinations_with_replacement(R,8)
    else:
        assert n==5
        for extra in combinations_with_replacement(R5[8:],2):
            for u in combinations_with_replacement(R,6):yield u+extra


def contract(m,n=4):
    out=Counter()
    ns=[[i for i,x in enumerate(row) if x] for row in m]
    rows=R if n==4 else R5
    cols=[[sum((1-((z>>i)&1))<<(n*i+j) for i in r8) for z in range(256)] for j in range(n)]
    count=0
    for r in patterns(n):
        C=occupancy(r,n)
        if any(a.bit_count()%2 for a in C):continue
        count+=1
        a=powers(r,rows)
        weight=shuffle(r)*factorial(8)//prod(factorial(k) for k in Counter(r).values())
        j=max(range(n),key=lambda i:len(ns[C[i]]))
        active=[i for i in range(n) if i!=j]
        for v in product(*(ns[C[i]] for i in active)):
            b=255*(n%2)
            for h in v:b^=h
            w=m[C[j]][b]
            if not w:continue
            u=cols[j][b]
            for i,k in zip(active,v):
                u+=cols[i][k]
                w*=m[C[i]][k]
            y=tuple((u>>(n*i))&((1<<n)-1) for i in r8)
            out[a,powers(y,rows)]+=w*weight*shuffle(y)
    return count,{k:v for k,v in out.items() if v}


@cache
def expand(z):
    n=z[-1]
    return {tuple(x+y for x,y in zip(z,(i,j,n-i-j,n-i-j,j,i))):
            (-1)**j*comb(n,i)*comb(n-i,j) for i in range(n+1) for j in range(n+1-i)}


def reduce_pf(g):
    out=Counter()
    for (a,b),h in g.items():
        for u,y in expand(a).items():
            for v,z in expand(b).items():
                out[u,v]+=h*y*z
    return {k:v for k,v in out.items() if v}



def cm(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,a*d+b*c


def ca(x,y):
    return x[0]+y[0],x[1]+y[1]


def cc(x):
    return x[0],-x[1]


def cp(x,k):
    r=1,0
    for _ in range(k):r=cm(r,x)
    return r


def three(g):
    t=((1,-2),(1,-2),(0,0),(0,2),(0,0),(0,0),(0,0))

    @cache
    def mon(k):
        v=(1,0)
        for x,l in zip(t,k):
            if l:v=cm(v,cp(x,l))
        return v

    w=(0,0)
    for (a,b),v in g.items():w=ca(w,cm(cm(mon(a),cc(mon(b))),(v,0)))
    assert not w[1]
    return Q(w[0],14**4)


def linear(p,s,t):
    a=[(0,0)]*(len(p)+1)
    for i,x in enumerate(p):
        a[i]=ca(a[i],cm(s,x))
        a[i+1]=ca(a[i+1],cm(t,x))
    return a


@cache
def star_factor(k):
    # K and L have common phases, with ratios (1-i)/2 or (1+i)/2.
    # For the Pfaffian the ratio of the linear term to the constant is one.
    a,b,c,d,e,f,h=k
    if a or f:return None
    p=[((-1)**e,0)]
    for _ in range(b+e):p=linear(p,(2,0),(1,-1))
    for _ in range(c+d):p=linear(p,(2,0),(1,1))
    for _ in range(h):p=linear(p,(2,0),(2,0))
    return p,-b+c+d+3*e+2*h,b+c+d+e,sum(k)


def star(g):
    # Store the polynomial F(K+zL) in z and its conjugate.
    d=Counter()
    for (a,b),v in g.items():
        if star_factor(a) is None or star_factor(b) is None:continue
        x,i,l,n=star_factor(a)
        y,j,m,q=star_factor(b)
        assert (i-j)%8==0 and (l+m)%2==0
        u=cp((0,1),((i-j)//8)%4)
        denom=14**4*2**(n+q+(l+m)//2)
        for h,t in enumerate(x):
            for k,r in enumerate(y):
                c,s=cm(cm(t,cc(r)),u)
                d[h,k,0]+=Q(c*v,denom)
                d[h,k,1]+=Q(s*v,denom)
    assert all(d[i,j,0]==d[j,i,0] and d[i,j,1]==-d[j,i,1] for i in range(9) for j in range(9))
    assert all(not v for (i,j,k),v in d.items() if k)
    return {(i,j):t for (i,j,s),t in d.items() if t and not s}


def profile(d):
    a=Counter()
    for (i,j),c in d.items():
        # z=-2/(1+p+iq), multiply through by the double denominator.
        for l in range(9-i):
            for k in range(9-j):
                b=c*(-2)**(i+j)*comb(8-i,l)*comb(8-j,k)
                a[l,k]+=b
    f=Counter()
    for (i,j),c in a.items():
        for l in range(i+1):
            for k in range(j+1):
                if (l+k)%2:continue
                f[i+j-l-k,l+k]+=c*comb(i,l)*comb(j,k)*(-1)**((l+k)//2+k)
    den=f[16,0]
    assert den==d[0,0]
    return {k:v/den for k,v in f.items() if v}


def read_profile(f):
    def get(i,j):return f.get((i,j),Q(0))
    assert all(not (i%2 or j%2) for i,j in f)
    assert get(0,0)==1 and get(0,16)==1
    assert [get(16-2*j,2*j) for j in range(9)]==[comb(8,j) for j in range(9)]
    # Recover the second character from the degrees just below the leading term.
    T=get(0,14)
    B=get(14,0)
    # The two tests give 384 w+8*beta and 384 w+120*beta.
    w=(15*B-T)/5376
    a=3+(T-B)/112/w
    H=2*get(2,0)
    G=2*get(0,2)
    u=(15*H-G)/10752
    b=3+(G-H)/224/u
    return (w,a),(u,b)


def main():
    m=table()
    n,g=contract(m)
    assert (n,len(g))==(835,2259)
    h=reduce_pf(g)
    assert len(h)==23487
    assert all(h[b,a]==r for (a,b),r in h.items())
    pair=sum(v for (a,b),v in g.items() if all(not t[i] for t in (a,b) for i in (1,2,3,4)))
    assert Q(pair,14**4)==Q(464,49)**2
    assert three(g)==Q(653178733,49)
    d=star(g)
    f=profile(d)
    (w,a),(u,b)=read_profile(f)
    assert d[0,0]==Q(1110905,38416)
    assert (w,a,u,b)==(Q(89606,1110905),Q(104491,89606),
                        Q(89254,1110905),Q(100619,89254))
    m[0][255]=m[255][0]=-2
    assert three(contract(m)[1])!=three(g)
    missing_sign=Counter(g)
    for i,j in g:
        if (i[6]+j[6])%2:missing_sign[i,j]*=-1
    try:
        star(missing_sign)
    except AssertionError:
        pass
    else:
        raise AssertionError("reversed Pfaffian sign was not rejected")
    out=dict(patterns=n,terms=len(g),expanded=len(h),spin_matrix_nonzero=704,
             pair_mass=str(Q(pair,14**4)),three_check=str(three(g)),
             mass=str(d[0,0]),w=str(w),a=str(a),inverse_w=str(u),inverse_a=str(b),
             polynomial=[[i,j,str(v)] for (i,j),v in sorted(f.items())],
             rejected=['volume orientation','Pfaffian sign'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/49_spinor.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out['mass'],out['w'],out['a'],out['inverse_a'])


if __name__=='__main__':main()
