#!/usr/bin/env python3
"""The three possible bounded differences and the third component of the large line."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def diff(R,q,w,t,j):
    return F((R+q)**j+(R-w)**j-(R+q-w)**j-(R+t)**j,factorial(j))


def cases():
    checks=0
    for R,q,w,t in product((0,1,5,71,2000),(1,5,144),(-3,0,7,22),(0,1,11)):
        d=lambda i:diff(R,q,w,t,i)
        assert d(1)==-t
        assert d(2)==q*w-R*t-F(t**2,2)
        assert d(3)==q*w*F(2*R+q-w,2)-F(t,6)*(3*R*R+3*R*t+t*t)
        assert all(diff(R,q,0,0,j)==0 for j in range(5))
        # The qH branch has M=w-r bounded when w=R+a with fixed a.
        assert all(diff(R,q,R+w,q,j)==F((-w)**j-(q-w)**j,factorial(j)) for j in range(1,5))
        checks+=1
    return checks


def diagonal():
    rows=[]
    for q,t in product(range(1,9),range(-2,14)):
        vals=[diff(q*n,q,n*t,t,3) for n in (1,2,3)]
        d=vals[2]-2*vals[1]+vals[0]
        # v=t, W=R*v/q.  The second component is bounded for every t.
        assert d==q*t*(q-t)
        assert (d==0)==(t==0 or t==q)
        assert len({diff(q*n,q,n*t,t,2) for n in (1,2,3)})==1
        rows.append(d)
    return dict(tests=len(rows),through_three=rows.count(0),only_two=len(rows)-rows.count(0))


def large_q():
    # q W= R v with q growing and W= v. For a nonzero v the
    # apparent second-degree cancellation is lost at third degree.
    for q in range(4,37):
        assert diff(q,q,1,1,2)==-F(1,2)
        assert diff(q,q,1,1,3)==q*q-q-F(1,6)>0
    # If v=0, bounded nonzero W still grows in degree three at fixed q.
    assert all(diff(200,q,1,0,3)-diff(100,q,1,0,3)==100*q for q in (1,2,10))
    return dict(growing=33,fixed=3)


def degeneracies():
    # The four degeneracy tests in the proof are on a 4-dimensional scheme.
    tests=[]
    for target,rank in ((5,3),(6,3),(7,3),(4,2)):
        codim=(4-rank)*(target-rank)
        assert codim in (2,3,4)
        tests.append(dict(target=target,rank=rank,codimension=codim))
    assert [t['codimension'] for t in tests]==[2,3,4,4]
    # The larger evaluation matrix has expected failure codimension five.
    assert (4-3)*(8-3)>4 and (4-3)*(7-3)==4
    return tests


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    data=dict(test_identities=cases(),diagonal=diagonal(),errors=large_q(),degeneracies=degeneracies())
    f=ROOT/'receipts/152_line_cases.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(data,indent=2)+'\n')
    print('152 passed',data['diagonal'])
