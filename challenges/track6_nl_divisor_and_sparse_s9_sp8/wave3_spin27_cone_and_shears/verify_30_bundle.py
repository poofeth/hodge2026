#!/usr/bin/env python3
"""Nine rescalings, the Clifford rotation, and the inverse transform."""
from fractions import Fraction as Q
from math import prod, factorial, comb
from itertools import product
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
NODES=(5,10,11,12,13,14,15,17,18)
W=Q(33,116)


def moment(k):
    return Q(1,4**k*prod(range(13-k,13)))


def mixture():
    nodes=[W*Q(i,21)**4 for i in NODES]
    w=[]
    for i,t in enumerate(nodes):
        p=[Q(1)]
        for j,u in enumerate(nodes):
            if i!=j:
                p=[(x-u*y)/(t-u) for x,y in zip([0]+p,p+[0])]
        w.append(sum(z*moment(k) for k,z in enumerate(p)))
    assert min(w)>0 and sum(w)==1
    for j in range(9):
        assert sum(x*t**j for t,x in zip(nodes,w))==moment(j)
    bad=w[:]
    bad[0]+=bad[-1]
    bad[-1]=0
    assert sum(bad)==1 and sum(x*t for t,x in zip(nodes,bad))!=moment(1)
    return list(map(str,w))


def rotation():
    # The extraction formula for the top power of Z uses
    # Z^k h^(16-2k) / h^16. It gives the scalar, first and all
    # h-pairings of the rotated vector.
    g=[Q(1)]
    for k in range(8):
        g.append(g[-1]*Q(2*(12-k),15-2*k))
    alpha=[moment(k)/factorial(k) for k in range(9)]
    assert all(alpha[k]*4*k*(13-k)==alpha[k-1] for k in range(1,9))
    assert alpha[1]==Q(1,48)
    # Lefschetz lowering h^p Z^q by the product rule.
    # Lambda Z^q = 4 q (13-q) h Z^(q-1).
    def lower(v):
        out={}
        for (p,q),x in v.items():
            if p:
                key=(p-1,q)
                out[key]=out.get(key,0)+p*(17-p-4*q)*x
            if q:
                key=(p+1,q-1)
                out[key]=out.get(key,0)+4*q*(13-q)*x
        return out
    def apply(s,flip=False):
        v={(0,q):x for q,x in enumerate(s)}
        a={}
        for k in range(17):
            for (p,q),x in v.items():
                u=x*Q((-1)**k*2**(p+2*q),factorial(k))
                for i in range(17-p-2*q):
                    key=(p+i,q)
                    a[key]=a.get(key,0)+u*((-1)**i if flip else 1)/factorial(i)
            v=lower(v)
        return a
    def pair(a,j,i):
        return sum(x*g[q+i] for (p,q),x in a.items() if p+2*q==j)
    a=apply(alpha)
    total=0
    for j in range(17):
        for i in range(min(j,16-j)//2+1):
            expected=0 if j%2 else 256*alpha[j//2]*g[j//2+i]
            assert pair(a,j,i)==expected
            total+=1
    assert a[0,0]==256 and a[1,0]==0 and a[0,1]==Q(256,48) and a[2,0]==0
    assert apply(alpha,True)[1,0]!=0
    assert apply([Q(1,48)**k/factorial(k) for k in range(9)])[0,0]!=256
    # The scalar Möbius formula on exp(t h) checks the Gauss factorization
    # on every h power, independently of the other generators.
    for k,p in product(range(17),repeat=2):
        left=sum((-1)**(k-l)*Q(comb(k,l)*factorial(16-l)*2**l,
                               factorial(16-k)*factorial(p-l)) for l in range(min(k,p)+1))
        right=Q(factorial(k),factorial(p))*sum(
               (-1)**(k-l)*comb(16-p,k-l)*comb(p,l) for l in range(min(k,p)+1))
        assert left==right
    return dict(pairings=total,matrix_entries=17**2,mass=256,second_over_rank=str(a[0,1]/256),
                moments=list(map(lambda k:str(moment(k)),range(9))))


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def block(a,q):
    return [[(int(i==j) if i<q else -int(i==j)) for j in range(a)] for i in range(a)]


def check_slope():
    cases=[]
    # Compression of the support to a split P-space. The complement
    # contributes the negative of P to the unscaled output.
    for n in range(1,9):
        for q in range(max(0,n-4),min(n,4)+1):
            p=block(n,q)
            r=[[(0 if (i<q)==(j<q) else (i+j+1)**2) for i in range(n)] for j in range(n)]
            a=[[x-y for x,y in zip(row,col)] for row,col in zip(r,p)]
            y=[[x+2*int(i==j) for j,x in enumerate(row)] for i,row in enumerate(mm(p,a))]
            assert mm(y,list(zip(*y)))==mm(a,a)
            assert mm(a,y)==mm(list(zip(*y)),a)
            assert mm(a,a)==[[x+int(i==j) for j,x in enumerate(row)] for i,row in enumerate(mm(r,r))]
            cases.append((n,q))
    bad=[[2,3],[3,0]]
    assert mm(bad,bad)!=[[10,0],[0,10]]
    # Fourier indices: incoming shift [-a], support index 8-a, then [8].
    assert [8-a-(8-a) for a in range(9)]==[0]*9
    assert [8-2*a-(8-a) for a in range(9)]!=[0]*9
    return cases


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    out=dict(numerators=NODES,denominator=21,probabilities=mixture(),
             transform=rotation(),support_examples=check_slope(),
             controls=['one weight moved to the first node','target twist sign reversed',
                       'Gaussian substituted for the inverse gamma law',
                       'corank doubled in the shift','non-anticommuting input'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/30_bundle.json').write_text(json.dumps(out,indent=2)+'\n')
    print('30 bundle calculation passed',out['transform']['pairings'],out['transform']['mass'])


if __name__=='__main__':
    main()
