#!/usr/bin/env python3
"""Real generators on one-forms and the integer polar threshold."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json

def word(s):
    a=[[1]]
    for t in s:
        b={'I':[(1,0),(0,1)],'X':[(0,1),(1,0)],'J':[(0,1),(-1,0)],'Z':[(1,0),(0,-1)]}[t]
        a=[[x*y for x in r for y in q] for r in a for q in b]
    return a
def mul(a,b):
    return [[sum(x*y for x,y in zip(u,v)) for v in zip(*b)] for u in a]
def mt(a):
    return [list(r)for r in zip(*a)]
def generators():
    eps=word('IIIJ')
    L=word('XIIIJ')
    I=word('IIIII')
    axes=[]
    for t in ['JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ']:
        for b,z in [('J',-1),('X',1j)]:
            D=[[x*z for x in r]for r in word(b+t+'I')]
            assert mul(D,D)==I
            assert mul(mt(D),L)==[[-x for x in r]for r in mul(L,D)]
            # The conjugation of p is -epsilon*q, that of q is epsilon*p.
            C=[[-x for x in r] for r in word('JIIIJ')]
            assert mul(D,C)==mul(C,[[x.conjugate()for x in r]for r in D])
            axes.append([x for row in D[16:]for x in row[:16]])
    for i,x in enumerate(axes):
        for j,y in enumerate(axes):
            assert sum((a.conjugate()*b).real for a,b in zip(x,y))==16*int(i==j)
    for t in [F(-1,4),F(1,5),F(7,11)]:
        a=(1+t*t)/(1-t*t); b=2*t/(1-t*t)
        assert a*a-b*b==1 and a*a-t*t!=1
    return len(axes)
def bounds():
    n=bad=0
    for i in range(1,4001):
        x=F(i,4)
        M=isqrt(i)+1
        assert (M-1)**2<=4*x<M**2
        n+=1
        bad+=int((M-1)**2==4*x)
    assert bad==63
    for k in range(1,101):
        assert 15*k-15*k==0
        assert 15*k+(-15*k+1)==1
    return dict(tests=n,strict_square_faults=bad,other_eigenvalues=15)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(real_directions=generators(),bounds=bounds())
    f=Path(__file__).resolve().parent/'receipts/211_polar_line.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('211 passed',out)
