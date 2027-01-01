#!/usr/bin/env python3
"""Ambient fourth-character obstruction on a moving four-torus."""
from fractions import Fraction as F
from itertools import combinations, product
from collections import defaultdict
from functools import reduce
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def tensor(w):
    a=[[1]]
    for ch in w:
        b={'I':[[1,0],[0,1]],'J':[[0,1],[-1,0]],'Z':[[1,0],[0,-1]],'X':[[0,1],[1,0]]}[ch]
        a=[[x*y for x in r for y in t] for r in a for t in b]
    return a


def mm(a,b):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]


def dot(a,b):
    return sum(x*y for r,c in zip(a,b) for x,y in zip(r,c))


def marking():
    G=list(map(tensor,['JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ']))
    I=tensor('III')
    even=[reduce(mm,s,I) for k in (0,2,4,6) for s in combinations(G,k)]
    assert len(even)==64 and all(dot(x,y)==0 for x,y in combinations(even,2))
    assert all(dot(x,x)==8 for x in even)
    for w in ['JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ']:
        a=tensor(w+'J')
        assert a==list(map(list,zip(*a))) and mm(a,a)==tensor('IIII')
    for a,b,c,d in product(range(-2,3),repeat=4):
        # U=((z,w),(-bar w,bar z)); UJ=J bar U.
        z=complex(a,b);w=complex(c,d)
        det=z*z.conjugate()+w*w.conjugate()
        assert det==a*a+b*b+c*c+d*d and ((det==0)==(not any((a,b,c,d))))
    for t in [F(1,3),F(-3,7),F(5,11)]:
        a=(1+t*t)/(1-t*t);b=2*t/(1-t*t)
        assert a*a-b*b==1 and a*a+b*b!=1
    assert len(even[:-1])<8**2
    return dict(even_basis=64,quaternion_norm_tests=625,rational_rotations=3)


def sign(w):
    if len(set(w))<len(w):return 0
    return (-1)**sum(i>j for i,j in combinations(w,2))


def exterior(terms):
    out=defaultdict(int)
    for u,v in terms:out[tuple(sorted(u))]+=sign(u)*v
    return {u:v for u,v in out.items() if v}


def square(a):
    return exterior((u+v,x*y) for u,x in a.items() for v,y in a.items())


def compress():
    # Original p indices 0,1,8,9, with q using the same four relative indices.
    E={(0,1):1,(2,3):1}
    Q={(4,5):1,(6,7):1}
    L={(i,4+(i^1)):(-1)**i for i in range(4)}
    D=exterior((pair[:l]+(4+(j^2),)+pair[l+1:],-1 if j<2 else 1)
               for pair in E for l,j in enumerate(pair))
    # All six other axes take the spatial indices 0 and 4 out of the plane.
    for w in ['XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ']:
        G=tensor(w)
        assert all(not G[i][j] for i,j in product([0,4],repeat=2))
    Z=exterior(list(square(D).items())+list(square(L).items())+
               [(u+v,-4) for u,v in product(E,Q)])
    x={u[2:]:-v for u,v in Z.items() if u[:2]==(1,3)}
    y=exterior((tuple(i^1 for i in u),(-1)**sum(u)*v) for u,v in x.items())
    assert x=={(4,6):4} and y=={(5,7):4}
    R=sum(sign(u+v)*a*b for u,a in x.items() for v,b in y.items())
    assert R==-16 and sign((1,3,0,2))==-1
    angle=square(Z)[tuple(range(8))]//2
    assert angle==96 and square(Z)[tuple(range(8))]==2*angle
    assert R+angle*F(1,6)==0 and R+angle*F(1,7)<0 and -R+angle*F(1,7)>0
    return dict(plane=[0,1,8,9],indices=[1,9],trace_pair=R,
                Z_squared_over_two=angle,wrong_sign_rejected=True)


def weighted():
    cases=[]
    for ranks,coeff in [([17],[1]),([4,13],[1,0]),([3,5,9],[2,-1,3]),([2,3,4,8],[2,3,4,8])]:
        r=sum(ranks);b=sum(coeff)
        s=sum(F(a*a,k) for a,k in zip(coeff,ranks))
        bound=F(b*b,r)
        assert s>=bound>0
        assert s-bound==sum(F((a*r-k*b)**2,k*r*r) for a,k in zip(coeff,ranks))
        assert 0-16*s<0
        cases.append(dict(ranks=ranks,coeff=coeff,needed=str(16*s),lower=str(16*bound)))
    return cases


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(marking=marking(),restriction=compress(),cases=weighted())
    p=HERE/'receipts/123_semistable.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('123 passed',out['restriction'])
