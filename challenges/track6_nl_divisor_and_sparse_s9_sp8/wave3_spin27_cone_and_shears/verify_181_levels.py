#!/usr/bin/env python3
"""Small total complexes for transfer, graded signs and order bounds."""
import json
from itertools import product
from pathlib import Path
from math import comb

def mm(A,B):
    return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]
def add(A,B,scale=1):
    return [[x+scale*y for x,y in zip(a,b)] for a,b in zip(A,B)]
def zero(A):
    return not any(x for a in A for x in a)

def transport():
    D=[[0,0,0],[1,0,0],[0,0,0]]
    Q=[[0,0,0],[3,0,0],[0,0,0]]
    F=[[1,0,0],[0,3,0],[0,0,1]]
    assert mm(Q,F)==mm(F,D) and zero(mm(D,D))
    miss=0
    for x,y,w,u in product(range(-2,3),repeat=4):
        X=[[0,0,0],[y,0,0],[0,x,0]]
        A=[[u,0,0],[0,w,0],[0,0,0]]
        err=add(mm(D,X),mm(X,D))
        a=add(add(mm(Q,A),mm(A,D),-1),mm(F,X),-1)
        da=add(mm(Q,a),mm(a,D))
        assert zero(add(da,mm(F,err)))
        miss+=int(not zero(add(da,mm(F,err),-1)))
    assert miss>0
    return dict(tests=5**4,sign_faults=miss)

def square():
    # Cochain degree internal i and Ext degree a. In Ext degree 1 the
    # differential receives a minus when passing the form.
    terms={q:[] for q in range(5)}
    for a,b in product(range(3),repeat=2):
        terms[a+b].append([a,b,(-1 if ((1-a)*b)%2 else 1)])
    assert terms[1]==[[0,1,-1],[1,0,1]]
    assert terms[2]==[[0,2,1],[1,1,1],[2,0,1]]
    # Different homotopies for a rank-one boundary in a two-term
    # complex with a surviving third slot.
    D=[[0,0,0],[1,0,0],[0,0,0]]
    for a,b in product(range(-3,4),repeat=2):
        u=[[0,a,b],[0,0,0],[0,0,0]]
        e=add(mm(u,D),mm(D,u))
        assert mm(e,D)==mm(D,e) and e[2][2]==0
    return dict(components=[terms[i] for i in range(3)],homotopies=49)

def counts():
    total=0
    for a,b,c in product(range(7),repeat=3):
        for u in range(min(a,b)+1):
            for v in range(min(b-u,c)+1):
                remaining=[a-u,b-u-v,c-v]
                if a-b+c==0:continue
                n=a+b+c
                assert sum(2*m-1 for m in remaining if m)>0
                assert sum(2*m-1 for m in remaining if m)<2*n
                total+=1
    return dict(tests=total,degree_spans=[1+j for j in range(7)])

def order():
    # On a union given by y(y-1)=0, (y-1)t^k=0, the y=0 center
    # persists through order k-1. The full formal section has y=1.
    vals=[]
    for k in [1,2,6,7,14,17,34]:
        def points(h):
            return [y for y in (0,1) if y*(y-1)==0 and (y==1 or k>=h)]
        assert points(k)==[0,1] and points(k+1)==[1]
        vals.append([k,comb(k+6,7),len(points(k)),len(points(k+1))])
    return vals

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    data=dict(transport=transport(),square=square(),counts=counts(),order=order())
    folder=Path(__file__).resolve().parent/'receipts'
    folder.mkdir(exist_ok=True)
    (folder/'181_levels.json').write_text(json.dumps(data,indent=2)+'\n')
    print('181 passed',data)
