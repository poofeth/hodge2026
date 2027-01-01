#!/usr/bin/env python3
"""Gaussian-integer response and derivative checks for connected skew inputs."""
from itertools import product
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
zero=(0,0)
one=(1,0)
imag=(0,1)


def cj(z):return (z[0],-z[1])
def neg(z):return (-z[0],-z[1])
def add(z,w):return (z[0]+w[0],z[1]+w[1])
def mul(z,w):return (z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0])
def norm(z):return z[0]**2+z[1]**2
def dagger(g):return [[cj(x)for x in row]for row in zip(*g)]
def scale(a,w):return [[mul(z,w)for z in row]for row in a]
def diag(v):return [[z if i==j else zero for j in range(len(v))]for i,z in enumerate(v)]
def sub(m,I,J):return [[m[i][j]for j in J]for i in I]


def plus(a,b):
    return [[add(x,y)for x,y in zip(u,v)]for u,v in zip(a,b)]


def dot(a,b):
    v=zero
    for x,y in zip(a,b):v=add(v,mul(x,y))
    return v


def mm(a,b,*rest):
    x=[[dot(u,v)for v in zip(*b)]for u in a]
    return mm(x,*rest) if rest else x


def det(m):
    d={0:one}
    for row in m:
        e={}
        for b,w in d.items():
            for j,c in enumerate(row):
                if c==zero or (b>>j)&1:continue
                k=b|(1<<j)
                p=mul(w,c)
                e[k]=add(e.get(k,zero),neg(p) if (b>>j).bit_count()%2 else p)
        d=e
    return d.get((1<<len(m))-1,zero)


def adj(m):
    n=len(m)
    sets=[[j for j in range(n)if j!=i]for i in range(n)]
    d=det(m)
    assert d!=zero
    a=[[mul(((-1)**(i+j),0),det(sub(m,sets[j],sets[i])))
        for j in range(n)]for i in range(n)]
    assert mm(a,m)==mm(m,a)==diag([d]*n)
    return d,a


def skew(n,edges):
    a=[[zero]*n for _ in range(n)]
    for i,j,w in edges:
        a[i][j]=w
        a[j][i]=neg(w)
    return a


def matrix(k,z):
    return [x+y for x,y in zip(diag(z),k)]+[x+y for x,y in zip(dagger(k),dagger(diag(z)))]


def coefficient(k):
    n=len(k)
    c=0
    for b in range(1<<n):
        i=[j for j in range(n)if b>>j&1]
        t=norm(det(sub(k,i,i)))
        if len(i)%2:assert t==0
        c+=t
    d=zero
    for z in product([one,imag,neg(one),neg(imag)],repeat=n):
        x=diag(z)
        m=plus(x,scale(mm(k,x,dagger(k)),neg(one)))
        w=det(m)
        for v in z:w=mul(w,cj(v))
        d=add(d,w)
    assert d==(4**n*c,0)
    return c


def quat(a):
    n=len(a)//2
    p=len(a[0])//2
    return all(a[i+n][j+p]==cj(a[i][j]) and a[i+n][j]==neg(cj(a[i][j+p]))
               for i,j in product(range(n),range(p)))


def run(k,z,mark):
    n=len(k)
    m=matrix(k,z)
    d,y=adj(m)
    assert d[0]>0 and not d[1] and quat(m) and quat(y)
    w=plus(diag(z),scale(mm(k,diag(z),dagger(k)),neg(one)))
    dd=det(w)
    for q in z:dd=mul(dd,cj(q))
    assert d==dd
    v=sub(y,range(2*n),[mark,n+mark])
    assert quat(v)
    ranks=[]
    for i in range(n):
        a=v[i],v[n+i]
        t=det(a)
        assert t==(norm(v[i][0])+norm(v[i][1]),0)
        ranks.append(2 if t!=zero else 0)
        M=diag([mul(imag,x) if j==i else zero for j,x in enumerate(z)]+
               [cj(mul(imag,x)) if j==i else zero for j,x in enumerate(z)])
        resp=scale(mm(y,M,v),neg(one))
        assert mm(m,resp)==scale(mm(M,v),neg(d))
        if t!=zero:
            for j in range(n):
                g=sub(y,[j,j+n],[i,i+n])
                a=resp[j],resp[j+n]
                assert norm(det(a))==norm(det(g))*norm(t)
    bad=[row[:]for row in m]
    bad[0][n+1]=neg(bad[0][n+1])
    assert not quat(bad)
    return dict(mass=d[0],response_ranks=ranks)


def main():
    e=[(0,1,(1,1)),(1,2,(2,-1)),(2,3,imag),(3,4,(1,2))]
    k=skew(5,e)
    h=skew(5,e[:-1])
    z=[one,imag,neg(one),neg(imag),imag]
    a=run(k,z,0)
    b=run(dagger(k),z,0)
    c=run(h,z,0)
    assert a['response_ranks']==b['response_ranks']==[2]*5
    assert c['response_ranks']==[2]*4+[0]
    # A bad choice of phases can still make an invertible generic pencil singular.
    t=skew(2,[(0,1,one)])
    assert det(matrix(t,[one,one]))==zero
    assert det(matrix(t,[one,imag]))!=zero
    f=coefficient(k)
    assert coefficient(t)==2
    out=dict(constant_coefficient=f,circle_grid=4**5,chain=a,adjoint=b,
             severed=c,rejected=['conjugation sign','inactive last site',
                                 'special singular phase on unit coupling'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/64_response.json').write_text(json.dumps(out,indent=2)+'\n')
    print(f,a,b,c)


if __name__=='__main__':
    main()
