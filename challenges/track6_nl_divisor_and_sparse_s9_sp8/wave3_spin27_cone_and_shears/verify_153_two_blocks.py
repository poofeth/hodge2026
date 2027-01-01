#!/usr/bin/env python3
"""An internal gap forced by a cubic and the corank-two restriction for an ordered map."""
from itertools import product
from pathlib import Path
from fractions import Fraction as F
import json

ROOT=Path(__file__).resolve().parent


def integral(a,b,g,L):
    def ant(x):
        return -F(x**4,4)+(g+L)*F(x**3,3)-g*L*F(x*x,2)
    return ant(b)-ant(a)


def proof():
    n=outside=0
    for g,l,u,p in product(range(7),range(1,11),range(1,17),range(1,6)):
        L=l+g
        neg=integral(-p,0,g,L)
        diff=integral(g,L,g,L)-integral(0,u,g,L)
        assert neg>0 and diff>=0
        if g or L!=u:assert diff>0
        outside+=int(L>u)
        for i in range(g,L):assert integral(i,i+1,g,L)>0
        n+=1
    return dict(single_intervals=n,last_beyond_u=outside)


def actual(s):
    p=s+4;q=2*s+3;delta=2*(p+31+s)+1
    z={i:1 for i in range(1,p+1)}
    z[0]=-s
    for i in range(1,32):z[-i]=s*(-1)**(i.bit_count()+1)
    for j in range(1,q+1):
        b=delta*(15*q+j)
        if j>p:z[-(31+j-p)]=-1
        for v in range(1,16):
            sign=(-1)**v.bit_count()
            t=-b*v
            if j<=p:z[t+j]=sign;z[t]=-sign
            else:z[t]=sign;z[t-31-j+p]=-sign
    u=1-min(z);z[-u]=-1
    assert sum(z.values())==4
    assert all(sum(a*t**j for t,a in z.items())==-(-u)**j for j in range(1,5))
    rank=0;blocks=[];stack=[]
    for j in sorted(z,reverse=True):
        rank+=z[j]
        if j>=0:continue
        assert rank>=4
        stack.append((j,z[j]))
        if rank==4:blocks.append(stack);stack=[]
    assert not stack
    assert all(sum(v for i,v in B)==0 and sum(i*v for i,v in B)>0 for B in blocks)
    assert len(blocks)==16*s+32
    assert all(z[B[0][0]]>0 and z[B[-1][0]]<0 for B in blocks)
    # Strict degrees in every cross block.
    assert all(min(i for i,v in X if v>0)>max(i for i,v in Y if v<0)
               for X,Y in zip(blocks,blocks[1:]))
    pairs=[(X,Y) for X,Y in zip(blocks,blocks[1:]) if len(X)==len(Y)==2 and
           all(abs(v)==1 for i,v in X+Y) and X[0][0]<-31-s]
    X,Y=pairs[0]
    a,b,c,d=[-i for i,v in X+Y]
    assert a<b<c<d
    assert a==delta*(15*q+1) and c==delta*(15*q+2)
    assert b==c-2 and d==delta*(15*q+3)-3
    return dict(s=s,u=u,square_blocks=len(blocks),scalar_pairs=len(pairs),
                first=[a,b,c,d],forced_curve_degrees=[b-a,d-c,d-a])


def rank_binary(rows):
    piv={}
    for a in rows:
        while a:
            i=a.bit_length()-1
            if i in piv:a^=piv[i]
            else:piv[i]=a;break
    return len(piv)


def block():
    # In adapted rank-one kernels and cokernels, only one scalar connects the two.
    checks=0
    for x in product(range(2),repeat=9):
        B=[sum(x[3*i+j]<<(3+j) for j in range(3)) for i in range(3)]
        M=[1|B[0],2|B[1],B[2],8,16,0]
        assert rank_binary(M)==4+x[8]
        checks+=1
    # Overlap at equal slopes permits an invertible constant cross entry.
    assert rank_binary([2,0])==1
    return dict(binary=checks,constant_cross_corank=1)


def faults():
    # A density with the correct moments through order two but exactly one
    # positive support interval exists if the fourth power of twists is omitted.
    # Put masses at negative and positive integer bins and test all three moments.
    ex=None
    for d in range(4,30):
        for g in range(1,d):
            for L in range(g+1,d+3):
                for width in range(1,5):
                    mass=d-width-(L-g)
                    if mass<0:continue
                    # 1 on [-width,0), 1 on [g,L), and mass integer
                    # additional bins starting at a and b.
                    points=2*mass
                    first=d*d+width*width-(L*L-g*g)
                    second=d**3-width**3-(L**3-g**3)
                    for a in range(g,L):
                        for b in range(a,L):
                            if a==b:continue
                            num=(2*b+1)*mass-first
                            den=2*(b-a)
                            if num<0 or num%den:continue
                            k=num//den
                            if not 0<=k<=mass:continue
                            if k*(3*a*a+3*a+1)+(mass-k)*(3*b*b+3*b+1)!=second:continue
                            ex=(d,g,L,width,mass,k,a,b)
                            break
                        if ex:break
                    if ex:break
                if ex:break
            if ex:break
        if ex:break
    if ex:
        d,g,L,width,mass,k,a,b=ex
        bins=list(range(-width,0))+list(range(g,L))+[a]*k+[b]*(mass-k)
        err=[sum((j+1)**i-j**i for j in bins)-d**i for i in range(1,5)]
        assert err[:3]==[0,0,0] and err[3]<0
        return dict(bins=bins,u=d,residual=err)
    raise AssertionError('missing sharpness control')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    data=dict(integral=proof(),examples=[actual(s) for s in (1,3,5,17,48)],
              linear=block(),fault=faults())
    f=ROOT/'receipts/153_two_blocks.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(data,indent=2)+'\n')
    print('153 passed',data['examples'][3],data['fault'])
