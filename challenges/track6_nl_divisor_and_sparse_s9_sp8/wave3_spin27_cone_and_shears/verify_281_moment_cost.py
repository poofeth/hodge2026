#!/usr/bin/env python3
"""Integral four-moment encoding and row order for bundle generation."""
from math import prod,factorial
from pathlib import Path
import json


def coeff(j,i):
    a=prod(range(j,j+i))
    assert a%factorial(i)==0
    return a//factorial(i)


def moments(P):
    return tuple(sum(n*coeff(j,i)for j,n in P)for i in range(5))


def encode(P,A):
    target=moments(P)
    assert target[0]==0 and A>=1
    out=[];B=A;steps=[]
    for k in range(1,5):
        e=k*(k-1)//2
        c=target[k]-moments(out)[k]
        s,t=2**e,3**e
        h3=c*pow(t,-1,s)%s if s>1 else 0
        h2=(c-h3*t)//s
        assert s*h2+t*h3==c
        start=len(out)
        for a,h in ((2,h2),(3,h3)):
            w=1;n=abs(h)
            while n:
                n,r=divmod(n,2**k)
                for _ in range(r):
                    seq=[(-B-w*sum(a**i for i in range(k) if u>>i&1),
                          (1 if h>=0 else -1)*(-1)**u.bit_count())for u in range(2**k)]
                    assert moments(seq)[:k+1]==(0,)*k+((1 if h>=0 else -1)*a**e*w**k,)
                    out.extend(seq);B=1-seq[-1][0]
                w*=2
        steps.append([k,c,len(out)-start,B-A])
        assert moments(out)[:k+1]==target[:k+1]
    assert moments(out)==target
    return out,steps


def tests(P,A):
    out,steps=encode(P,A)
    level=5;low=5
    for i,(j,n) in enumerate(out):
        assert j<=-A and (not i or out[i-1][0]>j)
        level+=n;low=min(low,level)
        assert 4<=level<=6
    assert level==5
    mid=len(out)//2
    assert moments(out[:mid]+out[mid+1:])!=moments(P)
    j,n=out[mid]
    broken=out[:mid]+[(j-1,n)]+out[mid+1:]
    assert moments(broken)[0]==0 and moments(broken)[1]!=moments(P)[1]
    return [A,len(out),low,-out[-1][0],max(abs(j) for j,n in P)]


def sharp(p,t):
    d=2048;l=p//16
    assert p%16==0 and 2*d==16**3
    terms=[(l+t,4),(2*l+t,-1),(t,-1)]
    return terms+[(j-d,-n)for j,n in terms]+[(p,1),(p-1,-1),(-p,1),(1-p,-1)]


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(simple=[tests([(0,-1),(1,1)],1),tests([(-5,-1),(0,1)],2),tests([(4,21),(-21,4),(0,-25)],37)],
             balanced=[tests(sharp(16*2**(2*k),17*2**k),13)for k in (1,8,22,43)],
             faults=['entry','degree'])
    assert out['balanced'][-1][3]<out['balanced'][-1][4]
    p=Path(__file__).resolve().parent/'receipts/281_moment_cost.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('281 passed',out)
