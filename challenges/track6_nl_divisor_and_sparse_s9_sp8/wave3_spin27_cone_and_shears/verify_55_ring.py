#!/usr/bin/env python3
"""An exact 16-coordinate transfer calculation for arbitrarily long critical rings."""
from collections import Counter
from fractions import Fraction as Q

from itertools import product, combinations, permutations
from math import comb, prod
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent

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


def octonions(raw=False):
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
    if raw:return y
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


r16=range(16)
whole=(1<<16)-1
pc=int.bit_count


def sign(a,b):
    return (-1)**sum(pc(b&((1<<j)-1)) for j in r16 if a>>j&1)


def form():
    z=table()
    p={(255^i)+(j<<8):z[i][j]*sign(j,255-j)
       for i in range(256)for j in range(256) if pc(i)==pc(j) and z[i][j]}
    assert len(p)==702 and sum(x*x for x in p.values())==1848
    assert all(p[whole^i]==x*sign(i,whole^i) for i,x in p.items())
    return p


def axes():
    out=[]
    for g in octonions(raw=True):
        out.append([[0]*8+row for row in g]+[row+[0]*8 for row in tr(g)])
    out.append([[int(i==j)*(1 if i<8 else -1) for j in r16]for i in r16])
    for i,g in enumerate(out):
        assert tr(g)==g and mm(g,g)==eye(16)
        for h in out[:i]:
            v=mm(g,h)
            assert all(v[a][b]==-v[b][a] for a,b in product(r16,repeat=2))
    return out


def signed_map(g):
    return [next((i,x)for i,x in enumerate(col)if x)for col in tr(g)]


def action(p,g):
    out=Counter()
    h=signed_map(g)
    for m,x in p.items():
        for j,(i,z) in enumerate(h):
            if m>>j&1:
                r=m^(1<<j)
                if not r>>i&1:
                    out[r|(1<<i)]+=x*z*sign((1<<i)^(1<<j),r)
    return {m:x for m,x in out.items()if x}


def two_body(p,g):
    # Sum of squares of the nine infinitesimal symmetric operators.
    # It suffices to test the identity on two generators.
    w=[mask(j) for j in combinations(r16,2)]
    rows={i:{} for i in w}
    for u,x in p.items():
        for i in w:
            if i&u==i:rows[i][u^i]=x*sign(i,u^i)
    for i in w:
        out=Counter()
        for h in g:out.update(action(action({i:1},h),h))
        for j in w:
            a=sum(x*rows[j].get(t,0) for t,x in rows[i].items())
            assert 44*(out[j]-7*(i==j))==a


def cartan(p,g):
    # Each Cartan generator is a list of signed two by two rotations.
    h=[mm(g[2*j],g[2*j+1]) for j in range(4)]
    assert all(abs(t[i][i^1])==1 for t in h for i in r16)
    weights=[tuple(t[i][i^1] for t in h) for i in r16]
    assert set(weights)==set(product((-1,1),repeat=4))
    # Coordinates in the unitary basis (e_0 +/- i e_1)/sqrt(2)
    # on each adjacent pair. Store units of 1/16 on the eighth power.
    z=Counter()
    for u,x in p.items():
        r={0:x}
        for j in range(0,16,2):
            opt=[[(0,1)],[(1,1),(2,1)],[(1,-1j),(2,1j)],[(3,2j)]][u>>j&3]
            r={m+(a<<j):y*b for m,y in r.items()for a,b in opt}
        z.update(r)
    mass={}
    for i,x in z.items():
        if x:
            assert x.imag==0 and int(x.real)%16==0
            mass[i]=(int(x.real)//16)**2
            assert all(sum(weights[j][k]for j in r16 if i>>j&1)==0 for k in range(4))
    assert Counter(mass.values())=={4:140,16:56,196:2}
    return weights,mass


def dimension(w):
    rho=(7,5,3,1)
    v=[x+y for x,y in zip(w,rho)]
    t=Q(prod(v),prod(rho))
    for i,j in combinations(range(4),2):
        t*=Q(v[i]**2-v[j]**2,rho[i]**2-rho[j]**2)
    assert t.denominator==1
    return int(t)


def blocks(weights,mass):
    rho=(7,5,3,1)
    weyl=[(tuple(r-a*s for r,a,s in zip(rho,v,t)),parity(v)*prod(t))
          for v in permutations(rho)for t in product((-1,1),repeat=4)]
    ans={}
    for k in range(9):
        ch={}
        for ids in combinations(r16,k):
            w=tuple(sum(weights[i][j] for i in ids)for j in range(4))
            if w!=tuple(sorted(map(abs,w),reverse=True)):continue
            v=ch.setdefault(w,[0]*(2+k))
            v[0]+=1
            z=mask(ids)
            for m,h in mass.items():
                b=pc(m&z)
                for l in range(b+1):v[l+1]+=h*comb(b,l)
        for w in ch:
            v=[0]*(k+2)
            for delta,sgn in weyl:
                u=tuple(sorted((abs(x+y)for x,y in zip(w,delta)),reverse=True))
                if u in ch:v=[x+sgn*y for x,y in zip(v,ch[u])]
            if not v[0]:
                assert not any(v)
                continue
            assert v[0]==1
            h=v[1:]
            assert h[0]==1848 and min(h)>=0
            ell=sum((-1)**j*t for j,t in enumerate(h))
            assert ell>=0
            den=9*k-11*comb(k,2)+(Q(h[2],44) if k>=2 else Q(0))
            assert den.denominator==1
            ans[k,w]=(dimension(w),h,ell,int(den))
        assert sum(n for (j,_),(n,*_)in ans.items() if j==k)==comb(16,k)
    assert len(ans)==46
    for (k,w),(n,h,e,t)in ans.items():
        if e:assert ans[8-k,w][2]==e
    return ans


def data():
    p=form()
    g=axes()
    assert all(not action(p,mm(u,v))for u,v in combinations(g,2))
    bad=p.copy()
    bad[255]*=-1
    assert any(action(bad,mm(u,v))for u,v in combinations(g,2))
    two_body(p,g)
    return blocks(*cartan(p,g))



def complete(b):
    allgrades=dict(b)
    allgrades.update({(16-k,w):(n,t,0,v)for (k,w),(n,t,e,v)in b.items()if k<8})
    return allgrades


def power(a,n):
    t=eye(len(a))
    while n:
        if n&1:t=mm(a,t)
        n//=2
        if n:a=mm(a,a)
    return t


def steps(data,c):
    # Use the diagonal similarity by the wedge factors. The normalized
    # matrices have common denominator 196 times denominator(c)^16.
    C=c.numerator
    D=c.denominator
    S=D*D-C*C
    def cs(k,j=0):
        return C**k*S**j*D**(16-k-2*j)
    groups=complete(data)
    for key,row in groups.items():
        k,w=key
        if (k-8,w) in groups and groups[k-8,w][2]:continue
        keys=[key]
        while groups[keys[-1]][2]:
            keys.append((keys[-1][0]+8,w))
        n=row[0]
        m=len(keys)
        A=[[0]*m for _ in keys]
        tags=[]
        for i,t in enumerate(keys):
            k=t[0]
            u=min(k,16-k)
            _,z,ell,r=groups[t]
            A[i][i]=4*(cs(k)+cs(16-k))+sum(y*cs(u+8-2*j,j)for j,y in enumerate(z))
            tags.append((k,n,r))
            if ell:
                x=2*(cs(k,4)+cs(8-k,4))
                A[i+1][i],A[i][i+1]=x,ell*x
                if m==3 and i==1:
                    A[i+1][i],A[i][i+1]=ell*x,x
        if m==3:A[0][2]=A[2][0]=4*cs(0,8)
        yield tags,A


def spectrum(data,n,c):
    u=Counter()
    for tags,m in steps(data,c):
        y=power(m,n)
        for i,(k,h,r)in enumerate(tags):
            x=y[i][i]*h*(-1)**k
            u[k,0]+=x
            u[k,1]+=r*x
    assert all(u[k,j]==u[16-k,j]for k,j in u)
    return u


def read(u,phase,wrong=False):
    x,y=phase
    assert x*x+y*y==1
    p=[(Q(1),Q(0))]
    for i in range(8):
        a,b=p[-1]
        p.append((x*a-y*b,y*a+x*b))
    F=J=H=T=0
    for i in range(9):
        z,b=p[i]
        r=1+int(i>0)
        h=r*u[i+8,0]
        F+=z*h
        J-=i*b*h
        H+=r*z*u[i+8,1]/9
        T-=z*h*i*i
    den=15*H-T-64*F
    assert F>0 and den>0
    a=42*(H+T-(0 if wrong else J*J/F))/den-3
    return a,den/(10752*F),F,J/F


def phase(y):
    return (1-y*y)/(1+y*y),2*y/(1+y*y)


def run_case(b,n,c,y):
    u=spectrum(b,n,c)
    q=phase(y)
    a,w,F,der=read(u,q)
    d=c**n
    r=1+d*d-2*q[0]*d
    m=(1-d*d)/r
    return a,w/m**2,F/(196*c.denominator**16)**n/r**8,der
def floors(x):
    return [str(x.numerator*10**12//x.denominator),str(x.numerator*10**12//x.denominator+1)]


def main():
    b=data()
    tags=list(steps(b,Q(3,5)))
    sizes=Counter(len(t)for t,_ in tags)
    assert sizes=={1:45,2:15,3:1}
    assert sum(sum(k for _,k,_ in t)for t,_ in tags)==65536
    assert run_case(b,1,Q(3,5),Q(0))[:3]==(Q(5,11),Q(11,464),Q(464,49))
    cross=run_case(b,3,Q(3,5),Q(1))
    # The direct 71435-pattern contraction, including its centering term.
    assert cross[0]==Q(163898128919650471154927283077456336450548774195284938309740067785,
                      220701081050794942680362412529543276443966090317872969700421429127)
    assert cross[1]==Q(13714860550532987276299012602008855030441,641636202790509092507379505346814048856784)
    assert cross[2]==Q(189508835670237040755051454055713624064,2351474221679313125645424464900087569)
    assert read(spectrum(b,3,Q(3,5)),phase(Q(1)),True)[0]!=cross[0]
    y=spectrum(b,3,Q(3,5))
    y[8,1]+=y[8,0]
    assert read(y,phase(Q(1)))[0]!=cross[0]
    seq=[]
    last=Q(3,2)
    for m in (4,8,16,32):
        n=m*m
        c=Q(n-1,n)
        t=Q(1091,1000*m)
        a,w,f,j=run_case(b,n,c,t)
        assert f>0 and w>0 and j and last<a<Q(1798,1000)
        last=a
        seq.append(dict(pairs=n,c=str(c),half_tangent=str(t),
                        a_times_10_12=floors(a),w_times_10_12=floors(w)))
    assert Q(17948658422,10**10)<last<Q(17948658423,10**10)
    out=dict(nonzero=702,norm_square=1848,weight_masses={4:140,16:56,196:2},
             small_degrees=[sum(k==j for k,w in b)for j in range(9)],blocks=dict(sizes),
             spectrum=[dict(k=k,highest=list(w),dimension=n,gamma=h,wedge_square=e,nine_D2=t)
                       for (k,w),(n,h,e,t)in sorted(b.items())],
             six=dict(F=str(cross[2]),w=str(cross[1]),a=str(cross[0])),rings=seq,
             rejected=['middle sign error','missing mean subtraction','wrong retained-axis trace'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/55_ring.json').write_text(json.dumps(out,indent=2)+'\n')
    print(sizes,seq[-1])


if __name__=='__main__':main()
