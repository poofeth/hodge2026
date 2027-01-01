#!/usr/bin/env python3
"""Two-axis second derivatives for four sites, using one degree-six auxiliary site."""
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


def scale(k,t):
    return k*t[0],k*t[1]


def sub(x,y):
    return x[0]-y[0],x[1]-y[1]


def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]


def minors(k):
    return ca(sub(cm(k[0],k[5]),cm(k[1],k[4])),cm(k[2],k[3]))


def border(k,v,d):
    return [scale(d,x) for x in v]+[
        ca(sub(cm(k[a],v[l]),cm(k[b],v[j])),cm(k[c],v[i]))
        for (a,b,c),(i,j,l) in zip(((0,1,3),(0,2,4),(1,2,5),(3,4,5)),
                                    combinations(range(4),3))]


def read(g,t,K,U,V,d=1):
    K,U,V=[[(int(x.real),int(x.imag)) for x in row] for row in [K,U,V]]
    J=[scale(d,sub(cm(U[i],V[j]),cm(U[j],V[i]))) for i,j in combinations(range(4),2)]
    assert minors(J)==(0,0)
    A=K+[minors(K)]
    B=J+[sub(minors([ca(x,y) for x,y in zip(K,J)]),minors(K))]
    x=border(K,U,d)
    y=border(K,V,d)
    @cache
    def jet(q):
        f,h,b=(d**(16-sum(q)-q[6]),0),(0,0),(0,0)
        for k,r,s in zip(q,A,B):
            for _ in range(k):
                b=ca(cm(b,r),cm(h,s))
                h=ca(cm(h,r),cm(f,s))
                f=cm(f,r)
        return f,h,b

    F=C=0
    D=E=(0,0)
    for (a,b),w in g.items():
        u,h,r=jet(a)
        v,l,s=jet(b)
        F+=w*dot(u,v)
        D=ca(D,scale(w,ca(cm(h,cc(v)),cm(l,cc(u)))))
        E=ca(E,scale(2*w,ca(cm(r,cc(v)),cm(s,cc(u)))))
        C+=2*w*dot(h,l)
    base=14**4*d**32
    F,C=Q(F,base),Q(C,base)
    D=scale(Q(1,base),D)
    E=scale(Q(1,base),E)
    @cache
    def sym(q):
        i,j=[i for i,n in enumerate(q[7:]) for _ in range(n)]
        a=jet(q[:7])[0]
        # Each border includes a factor d, so divide the final norm by d^4.
        return cm(a,cm(x[i],x[j])),cm(a,cm(y[i],y[j])),cm(a,ca(cm(x[i],y[j]),cm(x[j],y[i])))
    H0=drop=0
    for (a,b),v in t.items():
        r,s,u=sym(a)
        j,k,w=sym(b)
        drop+=2*v*(dot(r,j)+dot(s,k))
        H0+=v*(2*(dot(r,j)+dot(s,k))+dot(u,w))
    G=Q(H0,2*14**5*d**36)
    mu=scale(1/(16*F),D)
    H=7*G/2+C/8
    W=(16*H-2*C)/10752
    assert W==G/192 and W>0
    P=3+((C+E[0]-H)/224-F*mu[0]**2)/W
    L=3+((C-E[0]-H)/224-F*mu[1]**2)/W
    R=(E[1]/224-F*mu[0]*mu[1])/W
    assert P+L==Q(3,4)*(2*C-dot(D,D)/F)/G
    return dict(F=str(F),H=str(H),wrong_no_mixed=str(H+Q(7*(drop-H0),4*14**5*d**36)),C=str(C),D=list(map(str,D)),E=list(map(str,E)),G=str(G),
                mean=list(map(str,mu)),w=str(W/F),a=[[str(P),str(R)],[str(R),str(L)]])


def main():
    m=table()
    _,g=contract(m)
    n,t=contract(m,5)
    assert (n,len(t))==(7792,113316)
    out={}
    cases=[
        ('pair',[1,0,0,0,0,1],[1,0,0,0],[0,1,0,0],1),
        ('triple',[1-2j,1-2j,0,2j,0,0],[1,-1,0,0],[0,1,0,0],1),
        ('unitary',[0,1+1j,1+1j,1+1j,-1-1j,0],[1,1j,0,0],[0,0,1,1j],2),
        ('general',[1,1j,1-1j,1,0,-1],[1,0,1,1j],[0,1,1j,1+1j],1)]
    for name,*args in cases:
        z=read(g,t,*args)
        print(name,z["w"],z["a"][1][1],flush=True)
        out[name]=z
    assert out['pair']['a']==[['3','0'],['0','5/11']]
    assert out['unitary']['a']==[['3','0'],['0','6405/5588']]
    assert out['general']['F']=='20430544/2401' and out['general']['a'][0][1]!='0'
    z=out['triple']
    assert z['F']=='653178733/49' and z['H']=='5989917112/49'
    assert z['wrong_no_mixed']!=z['H'] and Q(z['G'])*7/2!=Q(z['H'])
    p=out['pair']
    assert Q(p['H'])!=Q(p['C'])+Q(p['E'][0])
    result=dict(patterns=n,terms=len(t),results=out,
                rejected=['no middle symmetric product','no skew contribution','uncentered P'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/50_auxiliary.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':main()
